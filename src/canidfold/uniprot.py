"""Async httpx client for the UniProtKB REST search API."""

from __future__ import annotations

import asyncio
import logging
import re
from typing import Any

import httpx
from pydantic import BaseModel, ConfigDict, ValidationError

from canidfold.models import UniProtRecord

logger = logging.getLogger(__name__)

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_FIELDS = (
    "accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,"
    "length,sequence,sequence_version,fragment,date_sequence_modified,"
    "xref_proteomes,xref_alphafolddb"
)
_NEXT_LINK_RE = re.compile(r'<([^>]+)>;\s*rel="next"')
_RETRYABLE_STATUSES = frozenset({429, 500, 502, 503, 504})


class UniProtFetchResult(BaseModel):
    """Paginated UniProtKB search result with live release and count headers."""

    model_config = ConfigDict(extra="forbid")

    records: list[UniProtRecord]
    query: str
    uniprot_release: str | None = None
    total_results: int | None = None
    pages_fetched: int


def build_uniprot_query(
    taxon_id: int = 9608,
    proteome_id: str | None = None,
    min_len: int | None = None,
    max_len: int | None = None,
    only_missing_afdb_xref: bool = True,
    only_with_afdb_xref: bool = False,
    reviewed_only: bool = False,
    exclude_fragments: bool = False,
    uncharacterized_only: bool = False,
) -> str:
    """Build a verified UniProtKB query using ``database:alphafolddb`` (never ``xref:``)."""
    if only_missing_afdb_xref and only_with_afdb_xref:
        raise ValueError(
            "only_missing_afdb_xref and only_with_afdb_xref cannot both be True."
        )
    clauses: list[str] = [f"(taxonomy_id:{taxon_id})"]
    if only_missing_afdb_xref:
        clauses.append("NOT (database:alphafolddb)")
    elif only_with_afdb_xref:
        clauses.append("(database:alphafolddb)")
    if proteome_id:
        clauses.append(f"(proteome:{proteome_id})")
    if reviewed_only:
        clauses.append("(reviewed:true)")
    if min_len is not None or max_len is not None:
        lo = str(min_len) if min_len is not None else "*"
        hi = str(max_len) if max_len is not None else "*"
        clauses.append(f"(length:[{lo} TO {hi}])")
    if exclude_fragments:
        clauses.append("(fragment:false)")
    if uncharacterized_only:
        clauses.append("(protein_name:Uncharacterized)")
    return " AND ".join(clauses)


def parse_next_link(link_header: str | None) -> str | None:
    """Extract the ``rel="next"`` URL from an RFC 5988 ``Link`` response header."""
    if not link_header:
        return None
    match = _NEXT_LINK_RE.search(link_header)
    return match.group(1) if match else None


def _extract_protein_name(protein_desc: dict[str, Any]) -> str | None:
    rec = protein_desc.get("recommendedName")
    if isinstance(rec, dict):
        full_name = rec.get("fullName")
        if isinstance(full_name, dict) and full_name.get("value"):
            return str(full_name["value"])

    for key in ("submissionNames", "alternativeNames"):
        items = protein_desc.get(key)
        if isinstance(items, list) and items and isinstance(items[0], dict):
            full_name = items[0].get("fullName")
            if isinstance(full_name, dict) and full_name.get("value"):
                return str(full_name["value"])
    return None


def _extract_gene_name(genes: Any) -> str | None:
    if isinstance(genes, list) and genes and isinstance(genes[0], dict):
        gene_name = genes[0].get("geneName")
        if isinstance(gene_name, dict) and gene_name.get("value"):
            return str(gene_name["value"])
    return None


def _extract_cross_refs(raw: dict[str, Any]) -> tuple[list[str], bool]:
    proteome_ids: list[str] = []
    has_afdb_xref = False
    xrefs = raw.get("uniProtKBCrossReferences")
    if isinstance(xrefs, list):
        for xref in xrefs:
            if not isinstance(xref, dict):
                continue
            db = xref.get("database")
            xref_id = xref.get("id")
            if db == "Proteomes" and xref_id:
                proteome_ids.append(str(xref_id))
            elif db == "AlphaFoldDB":
                has_afdb_xref = True
    return proteome_ids, has_afdb_xref


def parse_uniprot_entry(raw: dict[str, Any]) -> UniProtRecord:
    """Parse and strictly validate a single raw UniProtKB JSON entry."""
    accession = raw.get("primaryAccession")
    entry_type = str(raw.get("entryType") or "")
    entry_type_lower = entry_type.lower()
    reviewed = "unreviewed" not in entry_type_lower and "reviewed" in entry_type_lower

    protein_desc = raw.get("proteinDescription")
    if not isinstance(protein_desc, dict):
        protein_desc = {}
    flag = str(protein_desc.get("flag") or "")
    is_fragment = flag.lower().startswith("fragment")

    organism = raw.get("organism")
    if not isinstance(organism, dict):
        organism = {}

    seq_block = raw.get("sequence")
    if not isinstance(seq_block, dict):
        seq_block = {}

    entry_audit = raw.get("entryAudit")
    if not isinstance(entry_audit, dict):
        entry_audit = {}

    sequence_version = seq_block.get("version")
    if sequence_version is None:
        sequence_version = entry_audit.get("sequenceVersion")

    proteome_ids, has_afdb_xref = _extract_cross_refs(raw)

    payload: dict[str, Any] = {
        "accession": accession,
        "uniprot_id": raw.get("uniProtkbId"),
        "reviewed": reviewed,
        "protein_name": _extract_protein_name(protein_desc),
        "gene_name": _extract_gene_name(raw.get("genes")),
        "organism_name": organism.get("scientificName"),
        "taxon_id": organism.get("taxonId"),
        "proteome_ids": proteome_ids,
        "has_uniprot_afdb_xref": has_afdb_xref,
        "is_fragment": is_fragment,
        "sequence": seq_block.get("value"),
        "sequence_length": seq_block.get("length"),
        "sequence_version": sequence_version,
        "sequence_crc64": seq_block.get("crc64"),
        "last_sequence_update_date": entry_audit.get("lastSequenceUpdateDate"),
    }

    try:
        return UniProtRecord.model_validate(payload)
    except ValidationError:
        logger.error("Validation failed for UniProtKB entry %r", accession)
        raise


def _parse_retry_after(header_value: str | None) -> float | None:
    if not header_value:
        return None
    try:
        delay = float(header_value.strip())
    except ValueError:
        return None
    return max(0.0, delay)


def _parse_total_results(header_value: str | None) -> int | None:
    if header_value is None:
        return None
    try:
        return int(header_value.strip())
    except ValueError:
        logger.warning("Unexpected X-Total-Results header value: %r", header_value)
        return None


async def _get_with_backoff(
    client: httpx.AsyncClient,
    url: str,
    params: dict[str, Any] | None,
    max_retries: int,
    base_backoff_seconds: float,
) -> httpx.Response:
    last_error: Exception | None = None
    for attempt in range(max_retries + 1):
        try:
            response = await client.get(url, params=params)
        except httpx.TransportError as exc:
            last_error = exc
            if attempt >= max_retries:
                raise
            delay = base_backoff_seconds * (2**attempt)
            logger.warning(
                "UniProt transport error on attempt %d/%d (%s); retrying in %.2fs",
                attempt + 1,
                max_retries + 1,
                exc,
                delay,
            )
            await asyncio.sleep(delay)
            continue

        if response.status_code in _RETRYABLE_STATUSES and attempt < max_retries:
            retry_after = _parse_retry_after(response.headers.get("retry-after"))
            delay = retry_after if retry_after is not None else base_backoff_seconds * (2**attempt)
            logger.warning(
                "UniProt HTTP %d on attempt %d/%d; retrying in %.2fs",
                response.status_code,
                attempt + 1,
                max_retries + 1,
                delay,
            )
            await asyncio.sleep(delay)
            continue

        response.raise_for_status()
        return response

    assert last_error is not None
    raise last_error


async def fetch_uniprot_entries(
    *,
    client: httpx.AsyncClient | None = None,
    taxon_id: int = 9608,
    proteome_id: str | None = None,
    min_len: int | None = None,
    max_len: int | None = None,
    limit: int | None = None,
    only_missing_afdb_xref: bool = True,
    only_with_afdb_xref: bool = False,
    reviewed_only: bool = False,
    exclude_fragments: bool = False,
    uncharacterized_only: bool = False,
    page_size: int = 500,
    max_retries: int = 4,
    base_backoff_seconds: float = 0.5,
) -> UniProtFetchResult:
    """Fetch and validate UniProtKB entries following full ``Link`` header pagination."""
    query = build_uniprot_query(
        taxon_id=taxon_id,
        proteome_id=proteome_id,
        min_len=min_len,
        max_len=max_len,
        only_missing_afdb_xref=only_missing_afdb_xref,
        only_with_afdb_xref=only_with_afdb_xref,
        reviewed_only=reviewed_only,
        exclude_fragments=exclude_fragments,
        uncharacterized_only=uncharacterized_only,
    )
    effective_page_size = min(page_size, limit) if limit is not None else page_size

    async def _run(active_client: httpx.AsyncClient) -> UniProtFetchResult:
        records: list[UniProtRecord] = []
        uniprot_release: str | None = None
        total_results: int | None = None
        pages_fetched = 0

        next_url: str | None = UNIPROT_SEARCH_URL
        params: dict[str, Any] | None = {
            "query": query,
            "fields": UNIPROT_FIELDS,
            "format": "json",
            "size": effective_page_size,
        }

        while next_url is not None:
            response = await _get_with_backoff(
                client=active_client,
                url=next_url,
                params=params,
                max_retries=max_retries,
                base_backoff_seconds=base_backoff_seconds,
            )
            pages_fetched += 1

            if pages_fetched == 1:
                uniprot_release = response.headers.get("x-uniprot-release")
                total_results = _parse_total_results(response.headers.get("x-total-results"))

            payload = response.json()
            raw_results = payload.get("results")
            if not isinstance(raw_results, list):
                raise ValueError(
                    f"Malformed UniProtKB payload on page {pages_fetched}: "
                    "expected 'results' list."
                )

            for raw_entry in raw_results:
                if not isinstance(raw_entry, dict):
                    raise ValueError(
                        f"Malformed UniProtKB entry on page {pages_fetched}: expected JSON object."
                    )
                records.append(parse_uniprot_entry(raw_entry))
                if limit is not None and len(records) >= limit:
                    break

            if limit is not None and len(records) >= limit:
                break

            next_url = parse_next_link(response.headers.get("link"))
            params = None

        if limit is None and total_results is not None and len(records) != total_results:
            logger.warning(
                "UniProtKB count mismatch: fetched %d records but X-Total-Results was %d.",
                len(records),
                total_results,
            )

        return UniProtFetchResult(
            records=records,
            query=query,
            uniprot_release=uniprot_release,
            total_results=total_results,
            pages_fetched=pages_fetched,
        )

    if client is not None:
        return await _run(client)

    async with httpx.AsyncClient(timeout=httpx.Timeout(30.0)) as owned_client:
        return await _run(owned_client)
