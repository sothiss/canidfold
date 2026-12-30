"""Pure deterministic triage classifier for Canidae protein sequences."""

from __future__ import annotations

from datetime import UTC, datetime

from canidfold.models import (
    AfdbCheckResult,
    CanidProteinAudit,
    ComputeTier,
    GapReason,
    UniProtRecord,
)

STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AMINO_ACIDS = frozenset("XBZJ")
SELENOCYSTEINE = frozenset("U")

AFDB_MIN_LEN = 16
LOCAL_RTX_3060_MAX_LEN = 850
LOCAL_RTX_3060_CAUTION_MAX_LEN = 1000
TREMBL_AFDB_MAX_LEN = 1280
CLOUD_BURST_MAX_LEN = 2700


def find_non_standard_residues(sequence: str) -> list[str]:
    """Return sorted unique residue characters outside the 20 standard amino acids."""
    normalized = sequence.strip().upper()
    return sorted(set(normalized) - STANDARD_AMINO_ACIDS)


def classify_protein(
    sequence: str,
    is_fragment: bool,
    afdb_http_status: int | None,
    afdb_sequence_matches: bool | None,
    reviewed: bool = True,
) -> tuple[GapReason, ComputeTier, list[str]]:
    """Deterministically assign ``(gap_reason, compute_tier, non_standard_residues)``.

    Implements the hardware boundaries and quarantine rules defined in ``AGENTS.md``.
    """
    normalized = sequence.strip().upper()
    seq_len = len(normalized)
    non_standard = find_non_standard_residues(normalized)
    non_standard_set = frozenset(non_standard)

    if afdb_http_status == 200 and afdb_sequence_matches is True:
        return GapReason.ALREADY_MODELED, ComputeTier.NONE_ALREADY_MODELED, non_standard

    if afdb_http_status == 200 and afdb_sequence_matches is False:
        gap_reason = GapReason.SEQUENCE_DRIFT_STALE_AFDB
    elif afdb_http_status != 404:
        return GapReason.AFDB_API_ERROR, ComputeTier.QUARANTINE_DO_NOT_FOLD, non_standard
    elif is_fragment:
        gap_reason = GapReason.FRAGMENT
    elif non_standard_set & AMBIGUOUS_AMINO_ACIDS:
        gap_reason = GapReason.AMBIGUOUS_RESIDUES
    elif seq_len < AFDB_MIN_LEN:
        gap_reason = GapReason.BELOW_AFDB_MIN_LENGTH
    elif non_standard_set == SELENOCYSTEINE:
        gap_reason = GapReason.SELENOPROTEIN
    elif non_standard_set:
        gap_reason = GapReason.NON_STANDARD_RESIDUES
    elif seq_len > CLOUD_BURST_MAX_LEN:
        gap_reason = GapReason.EXCEEDS_AFDB_LENGTH
    elif not reviewed and seq_len > TREMBL_AFDB_MAX_LEN:
        gap_reason = GapReason.EXCEEDS_TREMBL_AFDB_LENGTH
    else:
        gap_reason = GapReason.MISSING_IN_AFDB

    if is_fragment or seq_len < AFDB_MIN_LEN or (non_standard_set & AMBIGUOUS_AMINO_ACIDS):
        tier = ComputeTier.QUARANTINE_DO_NOT_FOLD
    elif non_standard_set == SELENOCYSTEINE:
        tier = ComputeTier.SPECIAL_SELENOPROTEIN
    elif non_standard_set:
        tier = ComputeTier.QUARANTINE_DO_NOT_FOLD
    elif seq_len <= LOCAL_RTX_3060_MAX_LEN:
        tier = ComputeTier.LOCAL_RTX_3060
    elif seq_len <= LOCAL_RTX_3060_CAUTION_MAX_LEN:
        tier = ComputeTier.LOCAL_RTX_3060_CAUTION
    elif seq_len <= CLOUD_BURST_MAX_LEN:
        tier = ComputeTier.CLOUD_BURST
    else:
        tier = ComputeTier.DOMAIN_SPLIT_REQUIRED

    return gap_reason, tier, non_standard


def build_protein_audit(
    record: UniProtRecord,
    afdb_result: AfdbCheckResult,
    audited_at: datetime | None = None,
) -> CanidProteinAudit:
    """Combine a validated UniProt entry and AFDB check into a ``CanidProteinAudit``."""
    gap_reason, compute_tier, non_standard = classify_protein(
        sequence=record.sequence,
        is_fragment=record.is_fragment,
        afdb_http_status=afdb_result.http_status,
        afdb_sequence_matches=afdb_result.sequence_matches,
        reviewed=record.reviewed,
    )
    timestamp = audited_at if audited_at is not None else datetime.now(UTC)

    return CanidProteinAudit(
        accession=record.accession,
        uniprot_id=record.uniprot_id,
        reviewed=record.reviewed,
        protein_name=record.protein_name,
        gene_name=record.gene_name,
        organism_name=record.organism_name,
        taxon_id=record.taxon_id,
        proteome_ids=list(record.proteome_ids),
        has_uniprot_afdb_xref=record.has_uniprot_afdb_xref,
        is_fragment=record.is_fragment,
        sequence=record.sequence,
        sequence_length=record.sequence_length,
        sequence_version=record.sequence_version,
        sequence_crc64=record.sequence_crc64,
        last_sequence_update_date=record.last_sequence_update_date,
        afdb_http_status=afdb_result.http_status,
        afdb_exists=afdb_result.exists_in_afdb,
        afdb_sequence_matches=afdb_result.sequence_matches,
        afdb_model_id=afdb_result.afdb_model_id,
        afdb_latest_version=afdb_result.afdb_latest_version,
        afdb_sequence_length=afdb_result.afdb_sequence_length,
        afdb_error=afdb_result.error,
        non_standard_residues=non_standard,
        gap_reason=gap_reason,
        compute_tier=compute_tier,
        audited_at=timestamp,
    )
