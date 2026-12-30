"""Strict Pydantic v2 data models for canidfold gap audits and provenance."""

from __future__ import annotations

from datetime import UTC, date, datetime
from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


class GapReason(StrEnum):
    """Reason why a UniProtKB Canidae entry is missing or stale in AlphaFold DB."""

    ALREADY_MODELED = "already_modeled"
    MISSING_IN_AFDB = "missing_in_afdb"
    SEQUENCE_DRIFT_STALE_AFDB = "sequence_drift_stale_afdb"
    FRAGMENT = "fragment"
    AMBIGUOUS_RESIDUES = "ambiguous_residues"
    SELENOPROTEIN = "selenoprotein"
    NON_STANDARD_RESIDUES = "non_standard_residues"
    BELOW_AFDB_MIN_LENGTH = "below_afdb_min_length"
    EXCEEDS_TREMBL_AFDB_LENGTH = "exceeds_trembl_afdb_length"
    EXCEEDS_AFDB_LENGTH = "exceeds_afdb_length"
    AFDB_API_ERROR = "afdb_api_error"


class ComputeTier(StrEnum):
    """Deterministic downstream folding tier assigned to each audited entry."""

    NONE_ALREADY_MODELED = "none_already_modeled"
    QUARANTINE_DO_NOT_FOLD = "quarantine_do_not_fold"
    SPECIAL_SELENOPROTEIN = "special_selenoprotein"
    LOCAL_RTX_3060 = "local_rtx_3060"
    LOCAL_RTX_3060_CAUTION = "local_rtx_3060_caution"
    CLOUD_BURST = "cloud_burst"
    DOMAIN_SPLIT_REQUIRED = "domain_split_required"


class UniProtRecord(BaseModel):
    """Validated UniProtKB entry with required ModelArchive/3D-Beacons provenance."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    uniprot_id: str | None = None
    reviewed: bool
    protein_name: str | None = None
    gene_name: str | None = None
    organism_name: str = Field(min_length=1)
    taxon_id: int = Field(ge=1)
    proteome_ids: list[str] = Field(default_factory=list)
    has_uniprot_afdb_xref: bool = False
    is_fragment: bool = False
    sequence: str = Field(min_length=1)
    sequence_length: int = Field(ge=1)
    sequence_version: int = Field(ge=1)
    sequence_crc64: str = Field(min_length=1)
    last_sequence_update_date: date

    @field_validator("sequence")
    @classmethod
    def _normalize_sequence(cls, value: str) -> str:
        normalized = value.strip().upper()
        if not normalized:
            raise ValueError("Sequence must not be empty after stripping whitespace.")
        return normalized

    @model_validator(mode="after")
    def _check_sequence_length(self) -> UniProtRecord:
        if len(self.sequence) != self.sequence_length:
            raise ValueError(
                f"Sequence length mismatch for {self.accession}: "
                f"len(sequence)={len(self.sequence)} != sequence_length={self.sequence_length}"
            )
        return self


class AfdbCheckResult(BaseModel):
    """Result of querying AlphaFold DB v6 for a single UniProt accession."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    http_status: int | None = None
    exists_in_afdb: bool
    sequence_matches: bool | None = None
    afdb_model_id: str | None = None
    afdb_latest_version: int | None = None
    afdb_sequence_length: int | None = None
    error: str | None = None


class CanidProteinAudit(BaseModel):
    """Complete audited record combining UniProt provenance, AFDB v6 check, and triage."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    uniprot_id: str | None = None
    reviewed: bool
    protein_name: str | None = None
    gene_name: str | None = None
    organism_name: str = Field(min_length=1)
    taxon_id: int = Field(ge=1)
    proteome_ids: list[str] = Field(default_factory=list)
    has_uniprot_afdb_xref: bool = False
    is_fragment: bool = False
    sequence: str = Field(min_length=1)
    sequence_length: int = Field(ge=1)
    sequence_version: int = Field(ge=1)
    sequence_crc64: str = Field(min_length=1)
    last_sequence_update_date: date

    afdb_http_status: int | None = None
    afdb_exists: bool
    afdb_sequence_matches: bool | None = None
    afdb_model_id: str | None = None
    afdb_latest_version: int | None = None
    afdb_sequence_length: int | None = None
    afdb_error: str | None = None

    non_standard_residues: list[str] = Field(default_factory=list)
    gap_reason: GapReason
    compute_tier: ComputeTier
    audited_at: datetime

    @field_validator("sequence")
    @classmethod
    def _normalize_sequence(cls, value: str) -> str:
        normalized = value.strip().upper()
        if not normalized:
            raise ValueError("Sequence must not be empty after stripping whitespace.")
        return normalized

    @field_validator("audited_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)

    @model_validator(mode="after")
    def _check_sequence_length(self) -> CanidProteinAudit:
        if len(self.sequence) != self.sequence_length:
            raise ValueError(
                f"Sequence length mismatch for {self.accession}: "
                f"len(sequence)={len(self.sequence)} != sequence_length={self.sequence_length}"
            )
        return self


class AuditRunMetadata(BaseModel):
    """Run-level provenance metadata written alongside every audit manifest."""

    model_config = ConfigDict(extra="forbid")

    audited_at: datetime
    uniprot_release: str | None = None
    uniprot_total_results: int | None = Field(default=None, ge=0)
    exported_count: int = Field(ge=0)
    validation_error_count: int = Field(default=0, ge=0)
    query: str = Field(min_length=1)
    taxon_id: int = Field(ge=1)
    proteome_id: str | None = None
    min_length: int | None = Field(default=None, ge=1)
    max_length: int | None = Field(default=None, ge=1)
    exclude_fragments: bool = False
    limit: int | None = Field(default=None, ge=1)
    tool_version: str = "0.1.0"
    license: str = "CC-BY-4.0"

    @field_validator("audited_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)
