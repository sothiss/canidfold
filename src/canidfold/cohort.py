"""Deterministic Phase 2 pilot cohort QA, deduplication, and stratified selection."""

from __future__ import annotations

import hashlib
import re
from collections import defaultdict
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path

from canidfold.modelcif_packager import load_audit_manifest_map
from canidfold.models import (
    CanidProteinAudit,
    CohortEntry,
    CohortManifest,
    CohortSelectionCriteria,
    GapReason,
    ModelCifManifest,
)
from canidfold.triage import classify_protein

DEFAULT_TOOL_VERSION = "0.2.0"
OPEN_DATA_LICENSE = "CC-BY-4.0"

CANONICAL_LENGTH_BUCKETS: tuple[str, ...] = (
    "200-399",
    "400-599",
    "600-850",
    "16-199",
    ">850",
)

_UNCHARACTERIZED_RE = re.compile(
    r"(uncharacterized|hypothetical|unnamed|predicted\s+protein)",
    re.IGNORECASE,
)
_LOC_GENE_RE = re.compile(r"^LOC\d+$", re.IGNORECASE)


class CohortSelectionError(ValueError):
    """Raised when pilot cohort selection encounters invalid inputs or conflicts."""


def _atomic_write_text(target: Path, content: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f"{target.name}.tmp")
    try:
        tmp_path.write_text(content, encoding="utf-8")
        tmp_path.replace(target)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _wrap_sequence(sequence: str, width: int = 80) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def _format_fasta_header(record: CanidProteinAudit) -> str:
    return f"{record.accession}|{record.taxon_id}|{record.sequence_version}|{record.sequence_crc64}"


def _format_fasta_entry(record: CanidProteinAudit) -> str:
    return f">{_format_fasta_header(record)}\n{_wrap_sequence(record.sequence)}"


def assign_length_bucket(length: int) -> str:
    """Assign a sequence length to its canonical stratification bucket."""
    if length < 200:
        return "16-199"
    if length <= 399:
        return "200-399"
    if length <= 599:
        return "400-599"
    if length <= 850:
        return "600-850"
    return ">850"


def is_uncharacterized_name(name: str | None) -> bool:
    """Return True if a protein name is missing or matches uncharacterized/placeholder text."""
    if not name or not name.strip():
        return True
    return bool(_UNCHARACTERIZED_RE.search(name))


def is_loc_gene(gene: str | None) -> bool:
    """Return True if a gene symbol is a locus placeholder such as ``LOC119879418``."""
    if not gene or not gene.strip():
        return False
    return bool(_LOC_GENE_RE.match(gene.strip()))


def load_excluded_from_modelcif(paths: Sequence[Path]) -> list[str]:
    """Load target accessions from one or more validated ``modelcif_manifest.json`` files."""
    excluded: set[str] = set()
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(f"ModelCIF manifest not found: {path}")
        manifest = ModelCifManifest.model_validate_json(path.read_text(encoding="utf-8"))
        for target in manifest.targets:
            excluded.add(target.target)
    return sorted(excluded)


def _dedupe_rank_key(
    record: CanidProteinAudit,
    *,
    prefer_longer: bool,
) -> tuple[int, int, int, int, str]:
    is_drift = 0 if record.gap_reason == GapReason.SEQUENCE_DRIFT_STALE_AFDB else 1
    is_reviewed = 0 if record.reviewed else 1
    is_loc = 1 if is_loc_gene(record.gene_name) else 0
    len_key = -record.sequence_length if prefer_longer else record.sequence_length
    return (is_drift, is_reviewed, is_loc, len_key, record.accession)


def _priority_key(record: CanidProteinAudit) -> tuple[int, int, int, str]:
    is_drift = 0 if record.gap_reason == GapReason.SEQUENCE_DRIFT_STALE_AFDB else 1
    is_reviewed = 0 if record.reviewed else 1
    return (is_drift, is_reviewed, record.sequence_length, record.accession)


def _round_robin_lists(
    queues: list[list[CanidProteinAudit]],
    limit: int,
) -> list[CanidProteinAudit]:
    picked: list[CanidProteinAudit] = []
    indices = [0] * len(queues)
    while len(picked) < limit:
        progressed = False
        for i, queue in enumerate(queues):
            if indices[i] < len(queue):
                picked.append(queue[indices[i]])
                indices[i] += 1
                progressed = True
                if len(picked) >= limit:
                    break
        if not progressed:
            break
    return picked


def _select_stratified(
    candidates: list[CanidProteinAudit],
    *,
    target_count: int,
    balance_by_organism: bool,
    stratify_by_length: bool,
) -> list[CanidProteinAudit]:
    if not candidates or target_count <= 0:
        return []

    if balance_by_organism and stratify_by_length:
        by_taxon_bucket: dict[int, dict[str, list[CanidProteinAudit]]] = defaultdict(
            lambda: defaultdict(list)
        )
        for rec in candidates:
            by_taxon_bucket[rec.taxon_id][assign_length_bucket(rec.sequence_length)].append(rec)

        taxon_queues: list[list[CanidProteinAudit]] = []
        for taxon_id in sorted(by_taxon_bucket):
            bucket_map = by_taxon_bucket[taxon_id]
            ordered_buckets = [
                sorted(bucket_map[b], key=_priority_key)
                for b in CANONICAL_LENGTH_BUCKETS
                if b in bucket_map
            ]
            # Flatten each organism's buckets in round-robin order so every organism
            # contributes across length strata evenly.
            taxon_queues.append(_round_robin_lists(ordered_buckets, limit=len(candidates)))

        return _round_robin_lists(taxon_queues, limit=target_count)

    if balance_by_organism:
        by_taxon: dict[int, list[CanidProteinAudit]] = defaultdict(list)
        for rec in candidates:
            by_taxon[rec.taxon_id].append(rec)
        queues = [sorted(by_taxon[t], key=_priority_key) for t in sorted(by_taxon)]
        return _round_robin_lists(queues, limit=target_count)

    if stratify_by_length:
        by_bucket: dict[str, list[CanidProteinAudit]] = defaultdict(list)
        for rec in candidates:
            by_bucket[assign_length_bucket(rec.sequence_length)].append(rec)
        queues = [
            sorted(by_bucket[b], key=_priority_key)
            for b in CANONICAL_LENGTH_BUCKETS
            if b in by_bucket
        ]
        return _round_robin_lists(queues, limit=target_count)

    return sorted(candidates, key=_priority_key)[:target_count]


def select_pilot_cohort(
    *,
    manifest_paths: Sequence[Path],
    criteria: CohortSelectionCriteria,
    out_fasta: Path | None = None,
    out_cohort: Path | None = None,
    created_at: datetime | None = None,
) -> tuple[CohortManifest, list[CanidProteinAudit]]:
    """Load audit manifests and deterministically curate a pilot folding cohort."""
    if not manifest_paths:
        raise CohortSelectionError("At least one input manifest is required.")

    merged: dict[str, tuple[CanidProteinAudit, str]] = {}
    input_names: list[str] = []
    total_loaded_raw = 0

    for path in manifest_paths:
        records_map, _ = load_audit_manifest_map(path)
        source_name = path.name
        input_names.append(source_name)
        total_loaded_raw += len(records_map)
        for acc, rec in records_map.items():
            if acc in merged:
                existing, existing_src = merged[acc]
                if (
                    existing.sequence != rec.sequence
                    or existing.sequence_crc64 != rec.sequence_crc64
                ):
                    raise CohortSelectionError(
                        f"Conflicting sequence/CRC64 for {acc} between "
                        f"{existing_src} and {source_name}."
                    )
                if rec.audited_at > existing.audited_at:
                    merged[acc] = (rec, source_name)
            else:
                merged[acc] = (rec, source_name)

    funnel: dict[str, int] = {
        "total_loaded_raw": total_loaded_raw,
        "total_loaded": len(merged),
    }

    # Re-evaluate triage rules so pre-fix manifests obey current AGENTS.md boundaries.
    reclassified: dict[str, tuple[CanidProteinAudit, str]] = {}
    for acc, (rec, source_name) in merged.items():
        gap_reason, compute_tier, non_std = classify_protein(
            sequence=rec.sequence,
            is_fragment=rec.is_fragment,
            afdb_http_status=rec.afdb_http_status,
            afdb_sequence_matches=rec.afdb_sequence_matches,
            reviewed=rec.reviewed,
        )
        updated = rec.model_copy(
            update={
                "gap_reason": gap_reason,
                "compute_tier": compute_tier,
                "non_standard_residues": non_std,
            }
        )
        if updated.compute_tier == criteria.tier:
            reclassified[acc] = (updated, source_name)

    funnel["after_reclassify_tier"] = len(reclassified)

    length_filtered = {
        acc: pair
        for acc, pair in reclassified.items()
        if criteria.min_len <= pair[0].sequence_length <= criteria.max_len
    }
    funnel["after_length_bounds"] = len(length_filtered)

    excluded_set = {acc.strip() for acc in criteria.excluded_accessions if acc.strip()}
    not_excluded = {
        acc: pair for acc, pair in length_filtered.items() if acc not in excluded_set
    }
    funnel["after_exclude_accessions"] = len(not_excluded)

    qa_passed: dict[str, tuple[CanidProteinAudit, str]] = {}
    for acc, (rec, source_name) in not_excluded.items():
        if criteria.require_gene_name and not (rec.gene_name and rec.gene_name.strip()):
            continue
        if criteria.exclude_uncharacterized and is_uncharacterized_name(rec.protein_name):
            continue
        if criteria.uncharacterized_only and not is_uncharacterized_name(rec.protein_name):
            continue
        if criteria.exclude_loc_genes and is_loc_gene(rec.gene_name):
            continue
        qa_passed[acc] = (rec, source_name)
    funnel["after_annotation_qa"] = len(qa_passed)

    # Deduplicate exact sequence CRC64.
    by_crc64: dict[str, tuple[CanidProteinAudit, str]] = {}
    for pair in qa_passed.values():
        rec = pair[0]
        crc = rec.sequence_crc64
        if crc not in by_crc64 or _dedupe_rank_key(
            rec, prefer_longer=False
        ) < _dedupe_rank_key(by_crc64[crc][0], prefer_longer=False):
            by_crc64[crc] = pair
    funnel["after_dedupe_crc64"] = len(by_crc64)

    # Deduplicate isoforms sharing (taxon_id, gene_name.upper()).
    if criteria.dedupe_genes:
        by_gene: dict[tuple[int, str], tuple[CanidProteinAudit, str]] = {}
        no_gene: list[tuple[CanidProteinAudit, str]] = []
        for pair in by_crc64.values():
            rec = pair[0]
            gene = rec.gene_name.strip().upper() if rec.gene_name else ""
            if not gene:
                no_gene.append(pair)
                continue
            key = (rec.taxon_id, gene)
            if key not in by_gene or _dedupe_rank_key(
                rec, prefer_longer=True
            ) < _dedupe_rank_key(by_gene[key][0], prefer_longer=True):
                by_gene[key] = pair
        pool_pairs = list(by_gene.values()) + no_gene
    else:
        pool_pairs = list(by_crc64.values())
    funnel["after_dedupe_genes"] = len(pool_pairs)

    source_by_acc = {pair[0].accession: pair[1] for pair in pool_pairs}
    pool_records = [pair[0] for pair in pool_pairs]

    selected_records = _select_stratified(
        pool_records,
        target_count=criteria.target_count,
        balance_by_organism=criteria.balance_by_organism,
        stratify_by_length=criteria.stratify_by_length,
    )
    selected_records.sort(key=lambda r: (r.sequence_length, r.accession))
    funnel["selected_count"] = len(selected_records)

    fasta_filename: str | None = None
    fasta_sha256: str | None = None
    if out_fasta is not None:
        fasta_text = "\n".join(_format_fasta_entry(rec) for rec in selected_records)
        if fasta_text:
            fasta_text += "\n"
        _atomic_write_text(out_fasta, fasta_text)
        fasta_filename = out_fasta.name
        fasta_sha256 = hashlib.sha256(out_fasta.read_bytes()).hexdigest()

    entries = [
        CohortEntry(
            accession=rec.accession,
            uniprot_id=rec.uniprot_id,
            gene_name=rec.gene_name,
            protein_name=rec.protein_name,
            organism_name=rec.organism_name,
            taxon_id=rec.taxon_id,
            proteome_ids=list(rec.proteome_ids),
            reviewed=rec.reviewed,
            sequence_length=rec.sequence_length,
            sequence_version=rec.sequence_version,
            sequence_crc64=rec.sequence_crc64,
            last_sequence_update_date=rec.last_sequence_update_date,
            gap_reason=rec.gap_reason,
            compute_tier=rec.compute_tier,
            length_bucket=assign_length_bucket(rec.sequence_length),
            fasta_header=_format_fasta_header(rec),
            source_manifest=source_by_acc[rec.accession],
        )
        for rec in selected_records
    ]

    normalized_criteria = criteria.model_copy(
        update={"excluded_accessions": sorted(excluded_set)}
    )
    manifest = CohortManifest(
        created_at=(created_at or datetime.now(UTC)).astimezone(UTC),
        tool_version=DEFAULT_TOOL_VERSION,
        license=OPEN_DATA_LICENSE,
        criteria=normalized_criteria,
        input_manifests=input_names,
        funnel=funnel,
        selected_count=len(entries),
        fasta_filename=fasta_filename,
        fasta_sha256=fasta_sha256,
        entries=entries,
    )

    if out_cohort is not None:
        _atomic_write_text(out_cohort, manifest.model_dump_json(indent=2) + "\n")

    return manifest, selected_records
