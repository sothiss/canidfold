"""Async httpx client for AlphaFold DB v6 sequence-drift verification."""

from __future__ import annotations

import asyncio
import logging
from collections.abc import Sequence
from typing import Any

import httpx

from canidfold.models import AfdbCheckResult, UniProtRecord

logger = logging.getLogger(__name__)

AFDB_PREDICTION_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
DEFAULT_MAX_CONCURRENCY = 10
_RETRYABLE_STATUSES = frozenset({429, 500, 502, 503, 504})


def _parse_retry_after(header_value: str | None) -> float | None:
    if not header_value:
        return None
    try:
        delay = float(header_value.strip())
    except ValueError:
        return None
    return max(0.0, delay)


def _extract_primary_afdb_record(payload: Any) -> dict[str, Any] | None:
    if isinstance(payload, list):
        if not payload:
            return None
        first = payload[0]
        return first if isinstance(first, dict) else None
    if isinstance(payload, dict):
        return payload
    return None


def _parse_optional_int(value: Any) -> int | None:
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    if isinstance(value, str):
        try:
            return int(value.strip())
        except ValueError:
            return None
    return None


async def check_afdb_entry(
    client: httpx.AsyncClient,
    accession: str,
    uniprot_sequence: str,
    semaphore: asyncio.Semaphore,
    *,
    max_retries: int = 4,
    base_backoff_seconds: float = 0.5,
) -> AfdbCheckResult:
    """Verify whether ``accession`` exists in AFDB v6 and matches ``uniprot_sequence``."""
    url = AFDB_PREDICTION_URL.format(accession=accession)
    target_seq = uniprot_sequence.strip().upper()

    for attempt in range(max_retries + 1):
        retry_delay: float | None = None
        async with semaphore:
            try:
                response = await client.get(url)
            except httpx.TransportError as exc:
                if attempt < max_retries:
                    retry_delay = base_backoff_seconds * (2**attempt)
                    logger.warning(
                        "AFDB transport error for %s (attempt %d/%d: %s); retrying in %.2fs",
                        accession,
                        attempt + 1,
                        max_retries + 1,
                        exc,
                        retry_delay,
                    )
                else:
                    logger.error(
                        "AFDB transport error for %s after %d attempts: %s",
                        accession,
                        max_retries + 1,
                        exc,
                    )
                    return AfdbCheckResult(
                        accession=accession,
                        http_status=None,
                        exists_in_afdb=False,
                        sequence_matches=None,
                        error=f"TransportError: {exc}",
                    )
            else:
                status = response.status_code

                if status in _RETRYABLE_STATUSES and attempt < max_retries:
                    retry_after = _parse_retry_after(response.headers.get("retry-after"))
                    retry_delay = (
                        retry_after
                        if retry_after is not None
                        else base_backoff_seconds * (2**attempt)
                    )
                    logger.warning(
                        "AFDB HTTP %d for %s (attempt %d/%d); retrying in %.2fs",
                        status,
                        accession,
                        attempt + 1,
                        max_retries + 1,
                        retry_delay,
                    )
                elif status == 404:
                    return AfdbCheckResult(
                        accession=accession,
                        http_status=404,
                        exists_in_afdb=False,
                        sequence_matches=None,
                    )
                elif status == 200:
                    try:
                        payload = response.json()
                    except ValueError as exc:
                        logger.error("Invalid JSON from AFDB for %s: %s", accession, exc)
                        return AfdbCheckResult(
                            accession=accession,
                            http_status=200,
                            exists_in_afdb=False,
                            sequence_matches=None,
                            error=f"InvalidJSON: {exc}",
                        )

                    record = _extract_primary_afdb_record(payload)
                    if record is None:
                        logger.error(
                            "AFDB HTTP 200 returned empty or malformed payload for %s",
                            accession,
                        )
                        return AfdbCheckResult(
                            accession=accession,
                            http_status=200,
                            exists_in_afdb=False,
                            sequence_matches=None,
                            error="EmptyOrMalformedAfdbPayload",
                        )

                    raw_afdb_seq = record.get("sequence") or record.get("uniprotSequence") or ""
                    afdb_seq = str(raw_afdb_seq).strip().upper()
                    matches = bool(afdb_seq) and afdb_seq == target_seq
                    afdb_model_id = record.get("entryId")
                    afdb_version = _parse_optional_int(record.get("latestVersion"))
                    afdb_seq_len = len(afdb_seq) if afdb_seq else None

                    return AfdbCheckResult(
                        accession=accession,
                        http_status=200,
                        exists_in_afdb=True,
                        sequence_matches=matches,
                        afdb_model_id=str(afdb_model_id) if afdb_model_id is not None else None,
                        afdb_latest_version=afdb_version,
                        afdb_sequence_length=afdb_seq_len,
                        error=None if afdb_seq else "MissingAfdbSequenceField",
                    )
                else:
                    message = f"HTTP {status}"
                    logger.error("AFDB check failed for %s: %s", accession, message)
                    return AfdbCheckResult(
                        accession=accession,
                        http_status=status,
                        exists_in_afdb=False,
                        sequence_matches=None,
                        error=message,
                    )

        if retry_delay is not None:
            await asyncio.sleep(retry_delay)

    return AfdbCheckResult(
        accession=accession,
        http_status=None,
        exists_in_afdb=False,
        sequence_matches=None,
        error="RetriesExhausted",
    )


async def check_afdb_batch(
    records: Sequence[UniProtRecord],
    *,
    client: httpx.AsyncClient | None = None,
    max_concurrency: int = DEFAULT_MAX_CONCURRENCY,
    max_retries: int = 4,
    base_backoff_seconds: float = 0.5,
) -> dict[str, AfdbCheckResult]:
    """Check a batch of UniProtKB records against AFDB v6 with bounded concurrency."""
    if max_concurrency < 1:
        raise ValueError("max_concurrency must be >= 1.")

    semaphore = asyncio.Semaphore(max_concurrency)

    async def _run(active_client: httpx.AsyncClient) -> dict[str, AfdbCheckResult]:
        tasks = [
            check_afdb_entry(
                client=active_client,
                accession=rec.accession,
                uniprot_sequence=rec.sequence,
                semaphore=semaphore,
                max_retries=max_retries,
                base_backoff_seconds=base_backoff_seconds,
            )
            for rec in records
        ]
        results = await asyncio.gather(*tasks)
        return {res.accession: res for res in results}

    if client is not None:
        return await _run(client)

    async with httpx.AsyncClient(timeout=httpx.Timeout(30.0)) as owned_client:
        return await _run(owned_client)
