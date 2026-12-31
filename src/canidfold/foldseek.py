"""Async httpx client and parsers for Foldseek Web API structural annotation."""

from __future__ import annotations

import asyncio
import hashlib
import json
import logging
import time
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx

from canidfold.models import (
    FoldseekHit,
    ModelCifManifest,
    ModelCifTargetRecord,
    StructureAnnotation,
)

logger = logging.getLogger(__name__)

FOLDSEEK_API_BASE = "https://search.foldseek.com/api"
ALLOWED_DATABASES = (
    "afdb50",
    "afdb_swissprot",
    "pdb100",
    "bfvd_v3",
    "afdb_bfvd50",
    "mgnify_esm30",
    "cath50",
    "gmgcl_id",
    "bfmd",
    "afdb_proteome",
)
_DATABASE_ALIASES = {
    "afdb-swissprot": "afdb_swissprot",
    "afdb-proteome": "afdb_proteome",
    "BFVD": "bfvd_v3",
}
DEFAULT_DATABASES = ("pdb100", "afdb_swissprot")
ALLOWED_MODES = ("3diaa", "tmalign")
DEFAULT_MAX_CONCURRENCY = 2
_RETRYABLE_STATUSES = frozenset({429, 500, 502, 503, 504})
_STRUCTURE_SUFFIXES = frozenset({".cif", ".mmcif", ".pdb"})


def validate_databases(databases: Sequence[str]) -> list[str]:
    """Validate and deduplicate Foldseek database names while preserving order."""
    if not databases:
        raise ValueError("At least one Foldseek database must be provided.")
    deduped: list[str] = []
    seen: set[str] = set()
    invalid: list[str] = []
    for raw in databases:
        db = raw.strip()
        if not db:
            continue
        db = _DATABASE_ALIASES.get(db, db)
        if db not in ALLOWED_DATABASES:
            invalid.append(raw.strip())
            continue
        if db not in seen:
            seen.add(db)
            deduped.append(db)
    if invalid:
        allowed = ", ".join(ALLOWED_DATABASES)
        raise ValueError(
            f"Unsupported Foldseek database(s): {', '.join(invalid)}. Allowed: {allowed}"
        )
    if not deduped:
        raise ValueError("At least one non-empty Foldseek database must be provided.")
    return deduped


def validate_mode(mode: str) -> str:
    """Validate Foldseek alignment mode."""
    normalized = mode.strip().lower()
    if normalized not in ALLOWED_MODES:
        allowed = ", ".join(ALLOWED_MODES)
        raise ValueError(f"Unsupported Foldseek mode {mode!r}. Allowed: {allowed}")
    return normalized


def discover_modelcif_targets(
    inputs: Sequence[Path],
) -> list[tuple[Path, ModelCifTargetRecord | None]]:
    """Discover ModelCIF or PDB inputs from directories, manifests, or files."""
    if not inputs:
        raise ValueError("At least one input file or directory must be provided.")

    discovered: list[tuple[Path, ModelCifTargetRecord | None]] = []
    seen_paths: set[Path] = set()

    def _add(path: Path, record: ModelCifTargetRecord | None) -> None:
        resolved = path.resolve()
        if resolved not in seen_paths:
            seen_paths.add(resolved)
            discovered.append((path, record))

    for item in inputs:
        if item.is_dir():
            manifest_path = item / "modelcif_manifest.json"
            if manifest_path.is_file():
                manifest = ModelCifManifest.model_validate_json(
                    manifest_path.read_text(encoding="utf-8")
                )
                for rec in manifest.targets:
                    cif_path = item / rec.cif_filename
                    if not cif_path.is_file():
                        raise FileNotFoundError(
                            f"ModelCIF file referenced by {manifest_path} is missing: {cif_path}"
                        )
                    _add(cif_path, rec)
            else:
                files = sorted(
                    p
                    for p in item.iterdir()
                    if p.is_file() and p.suffix.lower() in {".cif", ".mmcif"}
                )
                if not files:
                    raise FileNotFoundError(
                        f"No .cif/.mmcif files or modelcif_manifest.json found in {item}"
                    )
                for path in files:
                    _add(path, None)
        elif item.is_file():
            if item.suffix.lower() not in _STRUCTURE_SUFFIXES:
                raise ValueError(
                    f"Unsupported structure file {item}; expected .cif, .mmcif, or .pdb."
                )
            _add(item, None)
        else:
            raise FileNotFoundError(f"Input path not found: {item}")

    return discovered


def _parse_retry_after(header_value: str | None) -> float | None:
    if not header_value:
        return None
    try:
        delay = float(header_value.strip())
    except ValueError:
        return None
    return max(0.0, delay)


def _optional_float(value: Any) -> float | None:
    if value is None or isinstance(value, bool):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _optional_int(value: Any) -> int | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def _clamp_unit(value: float | None) -> float | None:
    if value is None:
        return None
    return min(1.0, max(0.0, value))


def _compute_coverage(start: int | None, end: int | None, length: int | None) -> float | None:
    if start is None or end is None or length is None:
        return None
    if length <= 0 or start < 1 or end < start:
        return None
    return min((end - start + 1) / length, 1.0)


def _first_present(mapping: dict[str, Any], *keys: str) -> Any:
    for key in keys:
        if key in mapping and mapping[key] is not None:
            return mapping[key]
    return None


def _flatten_alignments(raw_alignments: Any) -> list[dict[str, Any]]:
    flattened: list[dict[str, Any]] = []
    if not isinstance(raw_alignments, list):
        return flattened
    for item in raw_alignments:
        if isinstance(item, list):
            for sub in item:
                if isinstance(sub, dict):
                    flattened.append(sub)
        elif isinstance(item, dict):
            flattened.append(item)
    return flattened


def parse_foldseek_hits(payload: Any, *, top_k: int = 10) -> list[FoldseekHit]:
    """Parse and rank Foldseek API alignments, keeping up to ``top_k`` hits per database."""
    if top_k < 1:
        raise ValueError("top_k must be >= 1.")

    groups: list[tuple[str, list[dict[str, Any]]]] = []
    if isinstance(payload, dict):
        if isinstance(payload.get("results"), list):
            for group in payload["results"]:
                if not isinstance(group, dict):
                    continue
                db_name = str(group.get("db") or "unknown").strip() or "unknown"
                groups.append((db_name, _flatten_alignments(group.get("alignments"))))
        elif isinstance(payload.get("alignments"), list):
            groups.append(("unknown", _flatten_alignments(payload["alignments"])))
    elif isinstance(payload, list):
        groups.append(("unknown", _flatten_alignments(payload)))

    parsed: list[FoldseekHit] = []
    for db_name, alignments in groups:
        for raw in alignments:
            target = str(_first_present(raw, "target", "targetId") or "").strip()
            if not target:
                continue

            evalue = _optional_float(_first_present(raw, "eval", "eValue", "evalue"))
            prob = _clamp_unit(_optional_float(_first_present(raw, "prob", "probability")))
            score = _optional_float(raw.get("score"))
            seq_identity = _optional_float(
                _first_present(raw, "seqId", "seqIdentity", "fident")
            )
            aln_length = _optional_int(
                _first_present(raw, "alnLength", "alnLen", "alnlen")
            )
            if aln_length is not None and aln_length < 0:
                aln_length = None

            q_start = _optional_int(_first_present(raw, "qStartPos", "qstart"))
            q_end = _optional_int(_first_present(raw, "qEndPos", "qend"))
            q_len = _optional_int(_first_present(raw, "qLen", "qlen"))
            q_cov = _compute_coverage(q_start, q_end, q_len)

            t_start = _optional_int(_first_present(raw, "dbStartPos", "tStartPos", "tstart"))
            t_end = _optional_int(_first_present(raw, "dbEndPos", "tEndPos", "tend"))
            t_len = _optional_int(_first_present(raw, "dbLen", "tLen", "tlen"))
            t_cov = _compute_coverage(t_start, t_end, t_len)

            aln_tmscore = _clamp_unit(_optional_float(raw.get("alntmscore")))
            lddt = _clamp_unit(_optional_float(raw.get("lddt")))
            tax_id = _optional_int(_first_present(raw, "taxId", "taxid"))
            raw_tax_name = _first_present(raw, "taxName", "taxname")
            tax_name = str(raw_tax_name).strip() if raw_tax_name else None

            passes_stat = (prob is not None and prob >= 0.9) or (
                prob is None and evalue is not None and evalue <= 1e-5
            )
            passes_qcov = q_cov is None or q_cov >= 0.5
            passes_tm = aln_tmscore is None or aln_tmscore >= 0.5
            is_high_confidence = bool(passes_stat and passes_qcov and passes_tm)

            parsed.append(
                FoldseekHit(
                    database=db_name,
                    rank=1,
                    target=target,
                    evalue=evalue,
                    prob=prob,
                    score=score,
                    seq_identity=seq_identity,
                    aln_length=aln_length,
                    q_start=q_start,
                    q_end=q_end,
                    q_len=q_len,
                    q_cov=q_cov,
                    t_start=t_start,
                    t_end=t_end,
                    t_len=t_len,
                    t_cov=t_cov,
                    aln_tmscore=aln_tmscore,
                    lddt=lddt,
                    tax_id=tax_id,
                    tax_name=tax_name,
                    is_high_confidence=is_high_confidence,
                )
            )

    by_db: dict[str, list[FoldseekHit]] = {}
    for hit in parsed:
        by_db.setdefault(hit.database, []).append(hit)

    per_db_kept: list[FoldseekHit] = []
    for db_hits in by_db.values():
        db_hits.sort(
            key=lambda h: (
                0 if h.prob is not None else 1,
                -(h.prob or 0.0),
                h.evalue if h.evalue is not None else float("inf"),
                h.target,
            )
        )
        per_db_kept.extend(db_hits[:top_k])

    per_db_kept.sort(
        key=lambda h: (
            0 if h.prob is not None else 1,
            -(h.prob or 0.0),
            h.evalue if h.evalue is not None else float("inf"),
            h.database,
            h.target,
        )
    )

    ranked: list[FoldseekHit] = []
    for idx, hit in enumerate(per_db_kept, start=1):
        ranked.append(hit.model_copy(update={"rank": idx}))
    return ranked


def _atomic_write_json(target: Path, payload: Any) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f"{target.name}.tmp")
    try:
        tmp_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        tmp_path.replace(target)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


async def _request_with_retry(
    client: httpx.AsyncClient,
    method: str,
    url: str,
    *,
    max_retries: int,
    base_backoff_seconds: float,
    **kwargs: Any,
) -> httpx.Response:
    for attempt in range(max_retries + 1):
        retry_delay: float | None = None
        try:
            response = await client.request(method, url, **kwargs)
        except httpx.TransportError as exc:
            if attempt < max_retries:
                retry_delay = base_backoff_seconds * (2**attempt)
                logger.warning(
                    "Foldseek transport error on %s %s (attempt %d/%d: %s); retrying in %.2fs",
                    method,
                    url,
                    attempt + 1,
                    max_retries + 1,
                    exc,
                    retry_delay,
                )
            else:
                raise
        else:
            if response.status_code in _RETRYABLE_STATUSES and attempt < max_retries:
                retry_after = _parse_retry_after(response.headers.get("retry-after"))
                retry_delay = (
                    retry_after
                    if retry_after is not None
                    else base_backoff_seconds * (2**attempt)
                )
                logger.warning(
                    "Foldseek HTTP %d on %s %s (attempt %d/%d); retrying in %.2fs",
                    response.status_code,
                    method,
                    url,
                    attempt + 1,
                    max_retries + 1,
                    retry_delay,
                )
            else:
                return response

        if retry_delay is not None:
            await asyncio.sleep(retry_delay)

    raise RuntimeError(f"Retries exhausted for {method} {url}")


async def query_foldseek_structure(
    client: httpx.AsyncClient,
    cif_path: Path,
    semaphore: asyncio.Semaphore,
    *,
    record: ModelCifTargetRecord | None = None,
    databases: Sequence[str] = DEFAULT_DATABASES,
    mode: str = "3diaa",
    top_k: int = 10,
    api_base: str = FOLDSEEK_API_BASE,
    poll_interval_seconds: float = 3.0,
    timeout_seconds: float = 300.0,
    max_retries: int = 4,
    base_backoff_seconds: float = 1.0,
    raw_dir: Path | None = None,
) -> StructureAnnotation:
    """Submit a structure to Foldseek Web API, poll until completion, and parse top hits."""
    validated_dbs = validate_databases(databases)
    validated_mode = validate_mode(mode)
    if top_k < 1:
        raise ValueError("top_k must be >= 1.")

    cif_bytes = cif_path.read_bytes()
    cif_sha256 = record.cif_sha256 if record is not None else hashlib.sha256(cif_bytes).hexdigest()
    target = record.target if record is not None else cif_path.stem
    accession = record.provenance.accession if record is not None else cif_path.stem
    mean_plddt = record.plddt.mean_plddt if record is not None else None
    low_plddt_warning = bool(mean_plddt is not None and mean_plddt < 70.0)
    queried_at = datetime.now(UTC)

    base_kwargs: dict[str, Any] = {
        "target": target,
        "accession": accession,
        "organism_name": record.provenance.organism_name if record is not None else None,
        "taxon_id": record.provenance.taxon_id if record is not None else None,
        "gene_name": record.provenance.gene_name if record is not None else None,
        "protein_name": record.provenance.protein_name if record is not None else None,
        "reviewed": record.provenance.reviewed if record is not None else None,
        "sequence_version": record.provenance.sequence_version if record is not None else None,
        "sequence_crc64": record.provenance.sequence_crc64 if record is not None else None,
        "cif_filename": record.cif_filename if record is not None else cif_path.name,
        "cif_sha256": cif_sha256,
        "mean_plddt": mean_plddt,
        "low_plddt_warning": low_plddt_warning,
        "backend": "foldseek_api",
        "mode": validated_mode,
        "databases": validated_dbs,
        "queried_at": queried_at,
    }

    ticket_id: str | None = None
    base_url = api_base.rstrip("/")

    async with semaphore:
        try:
            files = {
                "q": (cif_path.name, cif_bytes, "application/octet-stream"),
            }
            data = {
                "mode": validated_mode,
                "database[]": validated_dbs,
            }
            submit_resp = await _request_with_retry(
                client,
                "POST",
                f"{base_url}/ticket",
                max_retries=max_retries,
                base_backoff_seconds=base_backoff_seconds,
                data=data,
                files=files,
                headers={"Accept": "application/json"},
            )
            if submit_resp.status_code != 200:
                return StructureAnnotation(
                    **base_kwargs,
                    hit_count=0,
                    error=f"TicketSubmitHTTP {submit_resp.status_code}: {submit_resp.text[:200]}",
                )

            submit_payload = submit_resp.json()
            raw_ticket = submit_payload.get("id") if isinstance(submit_payload, dict) else None
            if not raw_ticket:
                return StructureAnnotation(
                    **base_kwargs,
                    hit_count=0,
                    error="MissingTicketId",
                )
            ticket_id = str(raw_ticket)

            deadline = time.monotonic() + timeout_seconds
            while True:
                status_resp = await _request_with_retry(
                    client,
                    "GET",
                    f"{base_url}/ticket/{ticket_id}",
                    max_retries=max_retries,
                    base_backoff_seconds=base_backoff_seconds,
                    headers={"Accept": "application/json"},
                )
                if status_resp.status_code != 200:
                    return StructureAnnotation(
                        **base_kwargs,
                        ticket_id=ticket_id,
                        hit_count=0,
                        error=f"TicketPollHTTP {status_resp.status_code}",
                    )
                status_payload = status_resp.json()
                status = (
                    str(status_payload.get("status", "")).upper()
                    if isinstance(status_payload, dict)
                    else ""
                )
                if status == "COMPLETE":
                    break
                if status in {"ERROR", "UNKNOWN"}:
                    return StructureAnnotation(
                        **base_kwargs,
                        ticket_id=ticket_id,
                        hit_count=0,
                        error=f"FoldseekJobStatus:{status}",
                    )
                if time.monotonic() >= deadline:
                    return StructureAnnotation(
                        **base_kwargs,
                        ticket_id=ticket_id,
                        hit_count=0,
                        error=f"FoldseekPollTimeoutAfter {timeout_seconds:.1f}s",
                    )
                await asyncio.sleep(poll_interval_seconds)

            result_resp = await _request_with_retry(
                client,
                "GET",
                f"{base_url}/result/{ticket_id}/0",
                max_retries=max_retries,
                base_backoff_seconds=base_backoff_seconds,
                headers={"Accept": "application/json"},
            )
            if result_resp.status_code != 200:
                return StructureAnnotation(
                    **base_kwargs,
                    ticket_id=ticket_id,
                    hit_count=0,
                    error=f"ResultFetchHTTP {result_resp.status_code}",
                )

            result_payload = result_resp.json()
            if raw_dir is not None:
                _atomic_write_json(raw_dir / f"{target}_foldseek.json", result_payload)

            hits = parse_foldseek_hits(result_payload, top_k=top_k)
            top = hits[0] if hits else None
            return StructureAnnotation(
                **base_kwargs,
                ticket_id=ticket_id,
                hit_count=len(hits),
                top_hit_database=top.database if top else None,
                top_hit_target=top.target if top else None,
                top_hit_prob=top.prob if top else None,
                top_hit_evalue=top.evalue if top else None,
                top_hit_q_cov=top.q_cov if top else None,
                top_hit_aln_tmscore=top.aln_tmscore if top else None,
                hits=hits,
            )
        except (httpx.TransportError, ValueError, RuntimeError) as exc:
            logger.error("Foldseek annotation failed for %s: %s", target, exc)
            return StructureAnnotation(
                **base_kwargs,
                ticket_id=ticket_id,
                hit_count=0,
                error=f"{type(exc).__name__}: {exc}",
            )


async def annotate_structures(
    targets: Sequence[tuple[Path, ModelCifTargetRecord | None]],
    *,
    client: httpx.AsyncClient | None = None,
    databases: Sequence[str] = DEFAULT_DATABASES,
    mode: str = "3diaa",
    top_k: int = 10,
    max_concurrency: int = DEFAULT_MAX_CONCURRENCY,
    api_base: str = FOLDSEEK_API_BASE,
    poll_interval_seconds: float = 3.0,
    timeout_seconds: float = 300.0,
    max_retries: int = 4,
    base_backoff_seconds: float = 1.0,
    raw_dir: Path | None = None,
) -> list[StructureAnnotation]:
    """Annotate a sequence of ModelCIF/PDB structures via Foldseek with bounded concurrency."""
    if max_concurrency < 1:
        raise ValueError("max_concurrency must be >= 1.")
    validated_dbs = validate_databases(databases)
    validated_mode = validate_mode(mode)
    semaphore = asyncio.Semaphore(max_concurrency)

    async def _run(active_client: httpx.AsyncClient) -> list[StructureAnnotation]:
        tasks = [
            query_foldseek_structure(
                client=active_client,
                cif_path=cif_path,
                semaphore=semaphore,
                record=rec,
                databases=validated_dbs,
                mode=validated_mode,
                top_k=top_k,
                api_base=api_base,
                poll_interval_seconds=poll_interval_seconds,
                timeout_seconds=timeout_seconds,
                max_retries=max_retries,
                base_backoff_seconds=base_backoff_seconds,
                raw_dir=raw_dir,
            )
            for cif_path, rec in targets
        ]
        return list(await asyncio.gather(*tasks))

    if client is not None:
        return await _run(client)

    async with httpx.AsyncClient(timeout=httpx.Timeout(120.0)) as owned_client:
        return await _run(owned_client)
