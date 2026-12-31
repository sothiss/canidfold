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
    tool_version: str = "0.2.0"
    license: str = "CC-BY-4.0"

    @field_validator("audited_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)


class FastaProvenance(BaseModel):
    """Validated provenance metadata parsed from a FASTA record header and sequence."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    header: str = Field(min_length=1)
    taxon_id: int | None = Field(default=None, ge=1)
    sequence_version: int | None = Field(default=None, ge=1)
    sequence_crc64: str | None = None
    sequence: str = Field(min_length=1)
    sequence_length: int = Field(ge=1)

    @field_validator("sequence")
    @classmethod
    def _normalize_sequence(cls, value: str) -> str:
        normalized = value.strip().upper()
        if not normalized:
            raise ValueError("Sequence must not be empty after stripping whitespace.")
        return normalized

    @model_validator(mode="after")
    def _check_sequence_length(self) -> FastaProvenance:
        if len(self.sequence) != self.sequence_length:
            raise ValueError(
                f"Sequence length mismatch for {self.accession}: "
                f"len(sequence)={len(self.sequence)} != sequence_length={self.sequence_length}"
            )
        return self


class PlddtSummary(BaseModel):
    """Summary pLDDT confidence metrics and optional pTM for a rank-1 model."""

    model_config = ConfigDict(extra="forbid")

    residue_count: int = Field(ge=1)
    mean_plddt: float = Field(ge=0.0, le=100.0)
    pct_ge_90: float = Field(ge=0.0, le=100.0)
    pct_ge_70: float = Field(ge=0.0, le=100.0)
    pct_lt_50: float = Field(ge=0.0, le=100.0)
    ptm: float | None = Field(default=None, ge=0.0, le=1.0)


class UniProtTargetProvenance(BaseModel):
    """Merged UniProtKB and FASTA provenance attached to a packaged ModelCIF target."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    uniprot_id: str | None = None
    reviewed: bool | None = None
    protein_name: str | None = None
    gene_name: str | None = None
    organism_name: str | None = None
    taxon_id: int | None = Field(default=None, ge=1)
    proteome_ids: list[str] = Field(default_factory=list)
    sequence_version: int | None = Field(default=None, ge=1)
    sequence_crc64: str | None = None
    last_sequence_update_date: date | None = None
    uniprot_release: str | None = None
    gap_reason: GapReason | None = None
    compute_tier: ComputeTier | None = None
    fasta_header: str | None = None
    provenance_sources: list[str] = Field(default_factory=list)


class ModelCifTargetRecord(BaseModel):
    """Validated per-target entry recorded inside ``modelcif_manifest.json``."""

    model_config = ConfigDict(extra="forbid")

    target: str = Field(min_length=1)
    entry_id: str = Field(min_length=1)
    cif_filename: str = Field(min_length=1)
    cif_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    cif_bytes: int = Field(ge=1)
    source_pdb_filename: str = Field(min_length=1)
    source_pdb_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    source_scores_filename: str = Field(min_length=1)
    source_scores_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    is_relaxed: bool
    atom_count: int = Field(ge=1)
    model_preset: str = Field(min_length=1)
    model_index: int | None = Field(default=None, ge=1)
    seed: int | None = Field(default=None, ge=0)
    plddt: PlddtSummary
    provenance: UniProtTargetProvenance
    qa_flags: list[str] = Field(default_factory=list)
    validated: bool = True


class ModelCifManifest(BaseModel):
    """Top-level manifest emitted alongside validated ModelCIF files."""

    model_config = ConfigDict(extra="forbid")

    schema_version: str = "1.0.0"
    packaged_at: datetime
    tool_version: str = "0.2.0"
    license: str = "CC-BY-4.0"
    software_name: str = "LocalColabFold"
    software_version: str = Field(min_length=1)
    software_commit: str | None = None
    model_preset: str | None = None
    run_dir_name: str = Field(min_length=1)
    target_count: int = Field(ge=1)
    checksums: dict[str, str]
    targets: list[ModelCifTargetRecord]

    @field_validator("packaged_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)

    @model_validator(mode="after")
    def _validate_targets_and_checksums(self) -> ModelCifManifest:
        if len(self.targets) != self.target_count:
            raise ValueError(
                f"target_count ({self.target_count}) does not match "
                f"len(targets) ({len(self.targets)})."
            )
        expected: dict[str, str] = {}
        for rec in self.targets:
            if rec.cif_filename in expected:
                raise ValueError(f"Duplicate cif_filename in manifest: {rec.cif_filename}")
            expected[rec.cif_filename] = rec.cif_sha256
        if self.checksums != expected:
            raise ValueError("Manifest checksums mapping does not match targets 1:1.")
        return self


class CohortSelectionCriteria(BaseModel):
    """Deterministic QA and stratification rules used to select a pilot folding cohort."""

    model_config = ConfigDict(extra="forbid")

    target_count: int = Field(ge=1)
    tier: ComputeTier = ComputeTier.LOCAL_RTX_3060
    min_len: int = Field(default=200, ge=16)
    max_len: int = Field(default=850, ge=16)
    dedupe_genes: bool = True
    require_gene_name: bool = True
    exclude_uncharacterized: bool = True
    uncharacterized_only: bool = False
    exclude_loc_genes: bool = True
    balance_by_organism: bool = True
    stratify_by_length: bool = True
    excluded_accessions: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _validate_criteria(self) -> CohortSelectionCriteria:
        if self.min_len > self.max_len:
            raise ValueError(
                f"min_len ({self.min_len}) must be <= max_len ({self.max_len})."
            )
        if self.tier == ComputeTier.QUARANTINE_DO_NOT_FOLD:
            raise ValueError("Refusing to select cohort from quarantine_do_not_fold tier.")
        if self.uncharacterized_only and self.exclude_uncharacterized:
            raise ValueError(
                "uncharacterized_only and exclude_uncharacterized cannot both be True."
            )
        return self


class CohortEntry(BaseModel):
    """Selected pilot cohort entry with pinned UniProt provenance and length stratum."""

    model_config = ConfigDict(extra="forbid")

    accession: str = Field(min_length=1)
    uniprot_id: str | None = None
    gene_name: str | None = None
    protein_name: str | None = None
    organism_name: str = Field(min_length=1)
    taxon_id: int = Field(ge=1)
    proteome_ids: list[str] = Field(default_factory=list)
    reviewed: bool
    sequence_length: int = Field(ge=16)
    sequence_version: int = Field(ge=1)
    sequence_crc64: str = Field(min_length=1)
    last_sequence_update_date: date
    gap_reason: GapReason
    compute_tier: ComputeTier
    length_bucket: str = Field(min_length=1)
    fasta_header: str = Field(min_length=1)
    source_manifest: str = Field(min_length=1)


class CohortManifest(BaseModel):
    """Deterministic cohort selection manifest recording filter funnel and FASTA checksum."""

    model_config = ConfigDict(extra="forbid")

    schema_version: str = "1.0.0"
    created_at: datetime
    tool_version: str = "0.2.0"
    license: str = "CC-BY-4.0"
    criteria: CohortSelectionCriteria
    input_manifests: list[str]
    funnel: dict[str, int]
    selected_count: int = Field(ge=0)
    fasta_filename: str | None = None
    fasta_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    entries: list[CohortEntry]

    @field_validator("created_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)

    @model_validator(mode="after")
    def _check_selected_count(self) -> CohortManifest:
        if len(self.entries) != self.selected_count:
            raise ValueError(
                f"selected_count ({self.selected_count}) does not match "
                f"len(entries) ({len(self.entries)})."
            )
        return self


class FoldseekHit(BaseModel):
    """Validated structural homolog hit returned by Foldseek."""

    model_config = ConfigDict(extra="forbid")

    database: str = Field(min_length=1)
    rank: int = Field(ge=1)
    target: str = Field(min_length=1)
    evalue: float | None = None
    prob: float | None = Field(default=None, ge=0.0, le=1.0)
    score: float | None = None
    seq_identity: float | None = None
    aln_length: int | None = Field(default=None, ge=0)
    q_start: int | None = Field(default=None, ge=0)
    q_end: int | None = Field(default=None, ge=0)
    q_len: int | None = Field(default=None, ge=0)
    q_cov: float | None = Field(default=None, ge=0.0, le=1.0)
    t_start: int | None = Field(default=None, ge=0)
    t_end: int | None = Field(default=None, ge=0)
    t_len: int | None = Field(default=None, ge=0)
    t_cov: float | None = Field(default=None, ge=0.0, le=1.0)
    aln_tmscore: float | None = Field(default=None, ge=0.0, le=1.0)
    lddt: float | None = Field(default=None, ge=0.0, le=1.0)
    tax_id: int | None = None
    tax_name: str | None = None
    is_high_confidence: bool = False


class StructureAnnotation(BaseModel):
    """Per-structure Foldseek structural-to-functional annotation record."""

    model_config = ConfigDict(extra="forbid")

    target: str = Field(min_length=1)
    accession: str = Field(min_length=1)
    organism_name: str | None = None
    taxon_id: int | None = Field(default=None, ge=1)
    gene_name: str | None = None
    protein_name: str | None = None
    reviewed: bool | None = None
    sequence_version: int | None = Field(default=None, ge=1)
    sequence_crc64: str | None = None
    cif_filename: str = Field(min_length=1)
    cif_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    mean_plddt: float | None = Field(default=None, ge=0.0, le=100.0)
    low_plddt_warning: bool = False
    backend: str = "foldseek_api"
    mode: str = "3diaa"
    databases: list[str]
    ticket_id: str | None = None
    queried_at: datetime
    hit_count: int = Field(ge=0)
    top_hit_database: str | None = None
    top_hit_target: str | None = None
    top_hit_prob: float | None = None
    top_hit_evalue: float | None = None
    top_hit_q_cov: float | None = None
    top_hit_aln_tmscore: float | None = None
    hits: list[FoldseekHit] = Field(default_factory=list)
    error: str | None = None

    @field_validator("queried_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)


class AnnotationRunMetadata(BaseModel):
    """Run-level provenance metadata written alongside Foldseek annotation bundles."""

    model_config = ConfigDict(extra="forbid")

    schema_version: str = "1.0.0"
    annotated_at: datetime
    backend: str = "foldseek_api"
    mode: str = "3diaa"
    databases: list[str]
    top_k: int = Field(ge=1)
    input_count: int = Field(ge=0)
    annotated_count: int = Field(ge=0)
    error_count: int = Field(default=0, ge=0)
    tool_version: str = "0.2.0"
    license: str = "CC-BY-4.0"

    @field_validator("annotated_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)
