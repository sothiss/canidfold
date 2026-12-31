"""Shared offline staging and validation pipeline for Kaggle and Hugging Face datasets."""

from __future__ import annotations

import hashlib
import re
import shutil
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from canidfold.models import (
    AnnotationRunMetadata,
    AuditRunMetadata,
    CohortManifest,
    ModelCifManifest,
)

DEFAULT_TOOL_VERSION = "0.2.0"
OPEN_DATA_LICENSE = "CC-BY-4.0"
DEFAULT_REPO_URL = "https://github.com/sothiss/canidfold"

DEFAULT_KAGGLE_TITLE = "CanidFold: Canidae Structural Gap & ModelCIF"
DEFAULT_KAGGLE_SUBTITLE = (
    "Open-weight AlphaFold2 ModelCIF structures and UniProt/AFDB v6 gap audits"
)
DEFAULT_KAGGLE_SLUG = "canidfold-canidae-structures"
DEFAULT_KAGGLE_KEYWORDS: tuple[str, ...] = (
    "biology",
    "genetics",
    "bioinformatics",
    "protein-folding",
    "structural-biology",
)

DEFAULT_HF_REPO_NAME = "canidfold"
DEFAULT_HF_PRETTY_NAME = "CanidFold: Canidae Structural Gap Audits & ModelCIF Structures"
DEFAULT_HF_TAGS: tuple[str, ...] = (
    "biology",
    "bioinformatics",
    "structural-biology",
    "protein-folding",
    "modelcif",
    "uniprot",
    "canidae",
)

REQUIRED_ROOT_FILES: tuple[str, ...] = ("LICENSE", "DATA_LICENSE", "CITATION.cff")
MODELCIF_MANIFEST_FILENAME = "modelcif_manifest.json"
DATASET_METADATA_FILENAME = "dataset-metadata.json"
HF_CARD_FILENAME = "README.md"
BUNDLE_MANIFEST_FILENAME = "bundle_manifest.json"

_KAGGLE_OWNER_RE = re.compile(r"^[a-z0-9][a-z0-9-]*$")
_KAGGLE_SLUG_RE = re.compile(r"^[a-z0-9][a-z0-9-]{5,49}$")
_KAGGLE_ID_RE = re.compile(r"^[a-z0-9-]+/[a-z0-9-]{6,50}$")

_HF_PART_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_HF_REPO_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*/[A-Za-z0-9][A-Za-z0-9._-]*$")

_DRIFT_CONFIG_RE = re.compile(r"^canidfold_drift_taxon\d+_(UP\d+)_", re.IGNORECASE)
_AUDIT_CONFIG_RE = re.compile(r"^canidfold_taxon\d+_(UP\d+)_", re.IGNORECASE)
_TAXON_ONLY_AUDIT_RE = re.compile(r"^canidfold_(drift_)?taxon(\d+)_\d{8}T", re.IGNORECASE)
_ORCID_RE = re.compile(r'orcid:\s*["\']?(https://orcid\.org/\d{4}-\d{4}-\d{4}-\d{3}[\dX])["\']?')

HYGIENE_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("windows_user_path", re.compile(r"C:\\Users", re.IGNORECASE)),
    ("wsl_windows_user_path", re.compile(r"/mnt/c/Users", re.IGNORECASE)),
    ("wsl_unc_path", re.compile(r"\\\\wsl\.localhost", re.IGNORECASE)),
    ("linux_home_path", re.compile(r"/home/[A-Za-z0-9._-]+")),
    ("cpuz_marker", re.compile(r"CPU-Z", re.IGNORECASE)),
    ("sn_marker", re.compile(r"\bS/N\b", re.IGNORECASE)),
    (
        "uuid",
        re.compile(
            r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b",
            re.IGNORECASE,
        ),
    ),
)
_TEXT_SCAN_SUFFIXES = frozenset({".json", ".fasta", ".cff", ".md"})


class DatasetExportError(ValueError):
    """Raised when dataset bundle staging or validation fails."""


class KaggleLicense(BaseModel):
    """License entry conforming to Kaggle ``dataset-metadata.json`` schema."""

    model_config = ConfigDict(extra="forbid")

    name: str = OPEN_DATA_LICENSE


class KaggleDatasetMetadata(BaseModel):
    """Validated Kaggle ``dataset-metadata.json`` payload."""

    model_config = ConfigDict(extra="forbid")

    title: str = Field(min_length=6, max_length=50)
    id: str = Field(pattern=_KAGGLE_ID_RE.pattern)
    subtitle: str = Field(min_length=20, max_length=80)
    description: str = Field(min_length=1)
    licenses: list[KaggleLicense] = Field(min_length=1)
    keywords: list[str] = Field(default_factory=list)


class HfDatasetConfig(BaseModel):
    """Named Parquet configuration exposed in Hugging Face Dataset Card YAML."""

    model_config = ConfigDict(extra="forbid")

    config_name: str = Field(min_length=1)
    data_files: list[str] = Field(min_length=1)


class HfDatasetCardMetadata(BaseModel):
    """Validated Hugging Face Dataset Card metadata."""

    model_config = ConfigDict(extra="forbid")

    repo_id: str = Field(pattern=_HF_REPO_ID_RE.pattern)
    pretty_name: str = Field(min_length=3)
    license: str = "cc-by-4.0"
    tags: list[str] = Field(default_factory=list)
    configs: list[HfDatasetConfig] = Field(default_factory=list)


class DatasetBundleFile(BaseModel):
    """Single staged file recorded inside ``bundle_manifest.json``."""

    model_config = ConfigDict(extra="forbid")

    path: str = Field(min_length=1)
    bytes: int = Field(ge=0)
    sha256: str = Field(pattern=r"^[0-9a-f]{64}$")


class DatasetBundleManifest(BaseModel):
    """Deterministic manifest indexing every file inside an export bundle."""

    model_config = ConfigDict(extra="forbid")

    schema_version: str = "1.0.0"
    platform: Literal["kaggle", "huggingface"]
    created_at: datetime
    tool_version: str = DEFAULT_TOOL_VERSION
    license: str = OPEN_DATA_LICENSE
    dataset_id: str = Field(min_length=3)
    uniprot_releases: list[str] = Field(default_factory=list)
    modelcif_batches: list[str] = Field(default_factory=list)
    modelcif_target_count: int = Field(ge=0)
    parquet_count: int = Field(ge=0)
    annotation_parquet_count: int = Field(default=0, ge=0)
    fasta_count: int = Field(ge=0)
    file_count: int = Field(ge=0)
    total_bytes: int = Field(ge=0)
    files: list[DatasetBundleFile]

    @field_validator("created_at")
    @classmethod
    def _ensure_utc(cls, value: datetime) -> datetime:
        if value.tzinfo is None:
            return value.replace(tzinfo=UTC)
        return value.astimezone(UTC)

    @model_validator(mode="after")
    def _check_totals(self) -> DatasetBundleManifest:
        if len(self.files) != self.file_count:
            raise ValueError(
                f"file_count ({self.file_count}) does not match len(files) ({len(self.files)})."
            )
        computed_bytes = sum(item.bytes for item in self.files)
        if computed_bytes != self.total_bytes:
            raise ValueError(
                f"total_bytes ({self.total_bytes}) does not match sum of file sizes "
                f"({computed_bytes})."
            )
        return self


@dataclass(frozen=True)
class CollectedDatasetInputs:
    """Validated source files ready to be staged into a platform export bundle."""

    root_files: list[Path]
    manifest_files: list[Path]
    parquet_files: list[Path]
    annotation_files: list[Path]
    annotation_parquet_files: list[Path]
    fasta_files: list[Path]
    validated_batches: list[tuple[str, Path, list[Path]]]
    uniprot_releases: list[str]
    modelcif_target_count: int
    orcid_url: str | None


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _extract_orcid(citation_path: Path) -> str | None:
    text = citation_path.read_text(encoding="utf-8")
    match = _ORCID_RE.search(text)
    return match.group(1) if match else None


def _check_hygiene(staging_dir: Path) -> None:
    violations: list[str] = []
    for path in sorted(staging_dir.rglob("*")):
        if not path.is_file():
            continue
        is_root_doc = path.name in REQUIRED_ROOT_FILES
        if not is_root_doc and path.suffix.lower() not in _TEXT_SCAN_SUFFIXES:
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        rel = path.relative_to(staging_dir).as_posix()
        for line_no, line in enumerate(text.splitlines(), start=1):
            for rule, pattern in HYGIENE_PATTERNS:
                if pattern.search(line):
                    violations.append(f"{rel}:{line_no} matched {rule}")
    if violations:
        raise DatasetExportError(
            "Hygiene scan failed on staged dataset bundle:\n- " + "\n- ".join(violations)
        )


def _replace_directory(staging_dir: Path, out_dir: Path) -> None:
    if not out_dir.exists():
        staging_dir.replace(out_dir)
        return

    backup_dir = out_dir.with_name(f"{out_dir.name}.backup")
    if backup_dir.exists():
        shutil.rmtree(backup_dir)
    out_dir.replace(backup_dir)
    try:
        staging_dir.replace(out_dir)
    except BaseException:
        if backup_dir.exists() and not out_dir.exists():
            backup_dir.replace(out_dir)
        raise
    else:
        shutil.rmtree(backup_dir)


def _collect_and_validate_inputs(
    *,
    repo_root: Path,
    manifests_dir: Path,
    modelcif_dir: Path,
    fasta_dir: Path,
    annotations_dir: Path | None = None,
    batches: Sequence[str] | None,
    include_jsonl: bool,
) -> CollectedDatasetInputs:
    root_files: list[Path] = []
    for name in REQUIRED_ROOT_FILES:
        path = repo_root / name
        if not path.is_file():
            raise FileNotFoundError(f"Required repository notice file not found: {path}")
        root_files.append(path)
    orcid_url = _extract_orcid(repo_root / "CITATION.cff")

    manifest_files: list[Path] = []
    parquet_files: list[Path] = []
    uniprot_releases: set[str] = set()
    cohort_manifests: list[CohortManifest] = []
    if manifests_dir.is_dir():
        for entry in sorted(manifests_dir.iterdir()):
            if not entry.is_file() or entry.name.endswith(".tmp"):
                continue
            if entry.suffix.lower() == ".parquet":
                manifest_files.append(entry)
                parquet_files.append(entry)
            elif entry.name.endswith(".meta.json"):
                meta = AuditRunMetadata.model_validate_json(entry.read_text(encoding="utf-8"))
                if meta.uniprot_release:
                    uniprot_releases.add(meta.uniprot_release)
                manifest_files.append(entry)
            elif entry.name.endswith(".cohort.json"):
                cohort = CohortManifest.model_validate_json(entry.read_text(encoding="utf-8"))
                cohort_manifests.append(cohort)
                manifest_files.append(entry)
            elif include_jsonl and entry.suffix.lower() == ".jsonl":
                manifest_files.append(entry)

    annotation_files: list[Path] = []
    annotation_parquet_files: list[Path] = []
    if annotations_dir is not None and annotations_dir.is_dir():
        for entry in sorted(annotations_dir.iterdir()):
            if not entry.is_file() or entry.name.endswith(".tmp"):
                continue
            if entry.suffix.lower() == ".parquet":
                annotation_files.append(entry)
                annotation_parquet_files.append(entry)
            elif entry.name.endswith(".meta.json"):
                ann_meta = AnnotationRunMetadata.model_validate_json(
                    entry.read_text(encoding="utf-8")
                )
                if ann_meta.license != OPEN_DATA_LICENSE:
                    raise DatasetExportError(
                        f"ADR-001 violation in {entry.name}: expected license "
                        f"{OPEN_DATA_LICENSE}, got {ann_meta.license!r}."
                    )
                annotation_files.append(entry)
            elif include_jsonl and entry.suffix.lower() == ".jsonl":
                annotation_files.append(entry)

    fasta_files: list[Path] = []
    fasta_by_name: dict[str, Path] = {}
    if fasta_dir.is_dir():
        for entry in sorted(fasta_dir.iterdir()):
            if entry.is_file() and entry.suffix.lower() == ".fasta":
                fasta_files.append(entry)
                fasta_by_name[entry.name] = entry

    for cohort in cohort_manifests:
        if cohort.fasta_filename and cohort.fasta_sha256:
            match_path = fasta_by_name.get(cohort.fasta_filename)
            if match_path is not None:
                actual_sha = _sha256_file(match_path)
                if actual_sha != cohort.fasta_sha256:
                    raise DatasetExportError(
                        f"FASTA checksum mismatch for {cohort.fasta_filename}: "
                        f"expected {cohort.fasta_sha256}, got {actual_sha}."
                    )

    validated_batches: list[tuple[str, Path, list[Path]]] = []
    modelcif_target_count = 0
    requested_batches = [b.strip() for b in batches if b.strip()] if batches else None

    if requested_batches is not None:
        if not modelcif_dir.is_dir():
            raise FileNotFoundError(f"ModelCIF directory not found: {modelcif_dir}")
        batch_dirs = [modelcif_dir / name for name in requested_batches]
    elif modelcif_dir.is_dir():
        batch_dirs = sorted(
            d
            for d in modelcif_dir.iterdir()
            if d.is_dir() and (d / MODELCIF_MANIFEST_FILENAME).is_file()
        )
    else:
        batch_dirs = []

    for batch_dir in batch_dirs:
        if not batch_dir.is_dir():
            raise FileNotFoundError(f"Requested ModelCIF batch directory not found: {batch_dir}")
        mcif_manifest_path = batch_dir / MODELCIF_MANIFEST_FILENAME
        if not mcif_manifest_path.is_file():
            raise FileNotFoundError(
                f"Missing {MODELCIF_MANIFEST_FILENAME} in ModelCIF batch {batch_dir}."
            )
        mcif_manifest = ModelCifManifest.model_validate_json(
            mcif_manifest_path.read_text(encoding="utf-8")
        )
        if mcif_manifest.license != OPEN_DATA_LICENSE:
            raise DatasetExportError(
                f"ADR-001 violation in {batch_dir.name}: expected license {OPEN_DATA_LICENSE}, "
                f"got {mcif_manifest.license!r}."
            )
        cif_paths: list[Path] = []
        for target in mcif_manifest.targets:
            cif_path = batch_dir / target.cif_filename
            if not cif_path.is_file():
                raise DatasetExportError(
                    f"Missing ModelCIF file {target.cif_filename} in batch {batch_dir.name}."
                )
            disk_sha = _sha256_file(cif_path)
            if disk_sha != target.cif_sha256:
                raise DatasetExportError(
                    f"SHA-256 mismatch for {batch_dir.name}/{target.cif_filename}: "
                    f"manifest={target.cif_sha256}, disk={disk_sha}."
                )
            cif_paths.append(cif_path)
        validated_batches.append((batch_dir.name, mcif_manifest_path, cif_paths))
        modelcif_target_count += mcif_manifest.target_count

    if not manifest_files and not annotation_files and not validated_batches and not fasta_files:
        raise DatasetExportError(
            "No manifests, annotations, FASTA files, or ModelCIF batches found to export."
        )

    return CollectedDatasetInputs(
        root_files=root_files,
        manifest_files=manifest_files,
        parquet_files=parquet_files,
        annotation_files=annotation_files,
        annotation_parquet_files=annotation_parquet_files,
        fasta_files=fasta_files,
        validated_batches=validated_batches,
        uniprot_releases=sorted(uniprot_releases),
        modelcif_target_count=modelcif_target_count,
        orcid_url=orcid_url,
    )


def _guard_out_dir(out_dir: Path, *, force: bool, sentinel_files: Sequence[str]) -> None:
    if out_dir.exists() and any(out_dir.iterdir()):
        has_sentinel = all((out_dir / name).is_file() for name in sentinel_files)
        if not force and not has_sentinel:
            expected = " and ".join(sentinel_files)
            raise DatasetExportError(
                f"Output directory {out_dir} is non-empty and does not contain {expected}. "
                "Pass --force to overwrite."
            )


def _stage_and_finalize_bundle(
    *,
    platform: Literal["kaggle", "huggingface"],
    dataset_id: str,
    out_dir: Path,
    inputs: CollectedDatasetInputs,
    platform_files: dict[str, str],
    created_at: datetime | None,
) -> DatasetBundleManifest:
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = out_dir.with_name(f"{out_dir.name}.staging")
    if staging_dir.exists():
        shutil.rmtree(staging_dir)

    try:
        staging_dir.mkdir(parents=True, exist_ok=True)
        for src in inputs.root_files:
            shutil.copy2(src, staging_dir / src.name)

        if inputs.manifest_files:
            dst_manifests = staging_dir / "manifests"
            dst_manifests.mkdir(parents=True, exist_ok=True)
            for src in inputs.manifest_files:
                shutil.copy2(src, dst_manifests / src.name)

        if inputs.annotation_files:
            dst_annotations = staging_dir / "annotations"
            dst_annotations.mkdir(parents=True, exist_ok=True)
            for src in inputs.annotation_files:
                shutil.copy2(src, dst_annotations / src.name)

        if inputs.fasta_files:
            dst_fasta = staging_dir / "fasta"
            dst_fasta.mkdir(parents=True, exist_ok=True)
            for src in inputs.fasta_files:
                shutil.copy2(src, dst_fasta / src.name)

        for batch_name, mcif_manifest_path, cif_paths in inputs.validated_batches:
            dst_batch = staging_dir / "modelcif" / batch_name
            dst_batch.mkdir(parents=True, exist_ok=True)
            shutil.copy2(mcif_manifest_path, dst_batch / mcif_manifest_path.name)
            for cif_path in cif_paths:
                shutil.copy2(cif_path, dst_batch / cif_path.name)

        for rel_name, content in platform_files.items():
            target = staging_dir / rel_name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(content, encoding="utf-8")

        _check_hygiene(staging_dir)

        bundle_files: list[DatasetBundleFile] = []
        for path in sorted(staging_dir.rglob("*")):
            if not path.is_file():
                continue
            rel_posix = path.relative_to(staging_dir).as_posix()
            bundle_files.append(
                DatasetBundleFile(
                    path=rel_posix,
                    bytes=path.stat().st_size,
                    sha256=_sha256_file(path),
                )
            )

        bundle_manifest = DatasetBundleManifest(
            platform=platform,
            created_at=(created_at or datetime.now(UTC)).astimezone(UTC),
            tool_version=DEFAULT_TOOL_VERSION,
            license=OPEN_DATA_LICENSE,
            dataset_id=dataset_id,
            uniprot_releases=inputs.uniprot_releases,
            modelcif_batches=[name for name, _, _ in inputs.validated_batches],
            modelcif_target_count=inputs.modelcif_target_count,
            parquet_count=len(inputs.parquet_files),
            annotation_parquet_count=len(inputs.annotation_parquet_files),
            fasta_count=len(inputs.fasta_files),
            file_count=len(bundle_files),
            total_bytes=sum(item.bytes for item in bundle_files),
            files=bundle_files,
        )
        (staging_dir / BUNDLE_MANIFEST_FILENAME).write_text(
            bundle_manifest.model_dump_json(indent=2) + "\n",
            encoding="utf-8",
        )

        _replace_directory(staging_dir, out_dir)
    except BaseException:
        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)
        raise

    return bundle_manifest


def _normalize_kaggle_owner_and_slug(owner: str, slug: str) -> tuple[str, str]:
    norm_owner = owner.strip().lower()
    norm_slug = slug.strip().lower()
    if not norm_owner or not _KAGGLE_OWNER_RE.match(norm_owner):
        raise DatasetExportError(
            f"Invalid Kaggle owner {owner!r}; expected lowercase letters, digits, or hyphens."
        )
    if not _KAGGLE_SLUG_RE.match(norm_slug):
        raise DatasetExportError(
            f"Invalid Kaggle dataset slug {slug!r}; expected 6-50 lowercase letters, "
            "digits, or hyphens."
        )
    return norm_owner, norm_slug


def _normalize_hf_repo_id(owner: str, repo_name: str) -> str:
    clean_owner = owner.strip()
    clean_repo = repo_name.strip()
    if not _HF_PART_RE.match(clean_owner):
        raise DatasetExportError(
            f"Invalid Hugging Face owner {owner!r}; expected alphanumeric, '.', '_', or '-'."
        )
    if not _HF_PART_RE.match(clean_repo):
        raise DatasetExportError(
            f"Invalid Hugging Face repo name {repo_name!r}; expected alphanumeric, '.', '_', "
            "or '-'."
        )
    return f"{clean_owner}/{clean_repo}"


def _derive_hf_config_name(parquet_name: str) -> str:
    if match := _DRIFT_CONFIG_RE.match(parquet_name):
        return f"{match.group(1).lower()}_drift"
    if match := _AUDIT_CONFIG_RE.match(parquet_name):
        return f"{match.group(1).lower()}_audit"
    if match := _TAXON_ONLY_AUDIT_RE.match(parquet_name):
        kind = "drift" if match.group(1) else "audit"
        return f"taxon{match.group(2)}_{kind}"
    stem = Path(parquet_name).stem.lower()
    sanitized = re.sub(r"[^a-z0-9_]+", "_", stem).strip("_")
    return sanitized or "default"


def _build_hf_configs(
    parquet_files: Sequence[Path],
    annotation_parquet_files: Sequence[Path] = (),
) -> list[HfDatasetConfig]:
    manifest_grouped: dict[str, list[str]] = defaultdict(list)
    for path in sorted(parquet_files, key=lambda p: p.name):
        cfg_name = _derive_hf_config_name(path.name)
        manifest_grouped[cfg_name].append(f"manifests/{path.name}")

    ann_grouped: dict[str, list[str]] = defaultdict(list)
    for path in sorted(annotation_parquet_files, key=lambda p: p.name):
        cfg_name = f"annotations_{_derive_hf_config_name(path.name)}"
        ann_grouped[cfg_name].append(f"annotations/{path.name}")

    configs = [
        HfDatasetConfig(config_name=name, data_files=sorted(paths))
        for name, paths in sorted(manifest_grouped.items())
    ]
    configs.extend(
        HfDatasetConfig(config_name=name, data_files=sorted(paths))
        for name, paths in sorted(ann_grouped.items())
    )
    return configs


def _build_kaggle_description(inputs: CollectedDatasetInputs) -> str:
    releases_str = ", ".join(inputs.uniprot_releases) if inputs.uniprot_releases else "n/a"
    batches = [name for name, _, _ in inputs.validated_batches]
    batches_str = ", ".join(batches) if batches else "none"
    lines = [
        "Deterministic UniProtKB vs. AlphaFold DB v6 structural gap audits "
        "(Parquet + metadata) and validated open-weight ModelCIF (.cif + SHA-256 "
        "manifests) for Canidae (NCBI taxid 9608).",
        "",
        f"- Code & pipeline: {DEFAULT_REPO_URL} (MIT)",
        "- Dataset & structures license: CC BY 4.0 (open-weight models only; "
        "no AF3/AlphaFold Server outputs)",
    ]
    if inputs.orcid_url:
        lines.append(f"- Author ORCID: {inputs.orcid_url}")
    lines.extend(
        [
            f"- UniProt baseline release(s): {releases_str}",
            f"- Staged Parquet manifests: {len(inputs.parquet_files)} | "
            f"Annotation Parquets: {len(inputs.annotation_parquet_files)} | "
            f"FASTA files: {len(inputs.fasta_files)}",
            f"- Staged ModelCIF batches: {batches_str} "
            f"({inputs.modelcif_target_count} structures)",
        ]
    )
    return "\n".join(lines)


def _render_hf_dataset_card(
    card_meta: HfDatasetCardMetadata,
    inputs: CollectedDatasetInputs,
) -> str:
    releases_str = ", ".join(inputs.uniprot_releases) if inputs.uniprot_releases else "n/a"
    batches = [name for name, _, _ in inputs.validated_batches]
    batches_str = ", ".join(batches) if batches else "none"

    yaml_lines: list[str] = [
        "---",
        f"license: {card_meta.license}",
        f'pretty_name: "{card_meta.pretty_name}"',
        "tags:",
    ]
    for tag in card_meta.tags:
        yaml_lines.append(f"  - {tag}")
    if card_meta.configs:
        yaml_lines.append("configs:")
        for cfg in card_meta.configs:
            yaml_lines.append(f"  - config_name: {cfg.config_name}")
            yaml_lines.append("    data_files:")
            yaml_lines.append("      - split: train")
            if len(cfg.data_files) == 1:
                yaml_lines.append(f'        path: "{cfg.data_files[0]}"')
            else:
                yaml_lines.append("        path:")
                for rel_path in cfg.data_files:
                    yaml_lines.append(f'          - "{rel_path}"')
    yaml_lines.append("---")

    body_lines: list[str] = [
        "",
        f"# {card_meta.pretty_name}",
        "",
        "Deterministic UniProtKB vs. AlphaFold DB v6 structural gap audits (Parquet + "
        "provenance metadata) and validated open-weight ModelCIF (`.cif` + SHA-256 "
        "manifests) for the Canidae family (`NCBI taxonomy_id:9608`).",
        "",
        "## Dataset Summary",
        "",
        f"- **Repository:** {DEFAULT_REPO_URL} (`MIT` code license)",
        "- **Data & Structures License:** `CC-BY-4.0` (open-weight models only; "
        "no AlphaFold Server / AF3 outputs)",
    ]
    if inputs.orcid_url:
        body_lines.append(f"- **Author ORCID:** {inputs.orcid_url}")
    body_lines.extend(
        [
            f"- **UniProt Baseline Release(s):** `{releases_str}`",
            f"- **Parquet Manifests:** `{len(inputs.parquet_files)}` "
            f"(`{len(card_meta.configs)}` named config(s))",
            f"- **Annotation Parquets:** `{len(inputs.annotation_parquet_files)}`",
            f"- **FASTA Files:** `{len(inputs.fasta_files)}`",
            f"- **ModelCIF Batches:** `{batches_str}` "
            f"(`{inputs.modelcif_target_count}` structures)",
            "",
        ]
    )

    if card_meta.configs:
        example_cfg = card_meta.configs[0].config_name
        body_lines.extend(
            [
                "## Quick Start",
                "",
                "```python",
                "from datasets import load_dataset",
                "",
                f'ds = load_dataset("{card_meta.repo_id}", "{example_cfg}")',
                "print(ds)",
                "```",
                "",
                "## Available Parquet Configs",
                "",
                "| Config Name | Files |",
                "|---|---|",
            ]
        )
        for cfg in card_meta.configs:
            files_list = ", ".join(f"`{p}`" for p in cfg.data_files)
            body_lines.append(f"| `{cfg.config_name}` | {files_list} |")
        body_lines.append("")

    body_lines.extend(
        [
            "## Provenance & Integrity",
            "",
            f"Every staged file and SHA-256 checksum is indexed in `{BUNDLE_MANIFEST_FILENAME}`.",
            "All ModelCIF structures include UniProt accession, taxonomy ID, sequence version, "
            "CRC64 checksum, and LocalColabFold software provenance.",
            "",
            "## Citation",
            "",
            f"See `CITATION.cff` in this dataset repository or {DEFAULT_REPO_URL}.",
        ]
    )
    return "\n".join(yaml_lines + body_lines) + "\n"


def export_kaggle_bundle(
    *,
    owner: str,
    slug: str = DEFAULT_KAGGLE_SLUG,
    out_dir: Path = Path("dist/kaggle-export"),
    repo_root: Path = Path("."),
    manifests_dir: Path = Path("data/manifests"),
    modelcif_dir: Path = Path("data/modelcif"),
    fasta_dir: Path = Path("data/fasta"),
    annotations_dir: Path | None = None,
    batches: Sequence[str] | None = None,
    title: str = DEFAULT_KAGGLE_TITLE,
    subtitle: str = DEFAULT_KAGGLE_SUBTITLE,
    include_jsonl: bool = False,
    force: bool = False,
    created_at: datetime | None = None,
) -> tuple[KaggleDatasetMetadata, DatasetBundleManifest]:
    """Assemble and validate a sanitized, checksummed Kaggle dataset export bundle."""
    norm_owner, norm_slug = _normalize_kaggle_owner_and_slug(owner, slug)
    dataset_id = f"{norm_owner}/{norm_slug}"
    _guard_out_dir(out_dir, force=force, sentinel_files=(DATASET_METADATA_FILENAME,))

    resolved_annotations_dir = (
        annotations_dir if annotations_dir is not None else repo_root / "data" / "annotations"
    )
    inputs = _collect_and_validate_inputs(
        repo_root=repo_root,
        manifests_dir=manifests_dir,
        modelcif_dir=modelcif_dir,
        fasta_dir=fasta_dir,
        annotations_dir=resolved_annotations_dir,
        batches=batches,
        include_jsonl=include_jsonl,
    )
    metadata = KaggleDatasetMetadata(
        title=title,
        id=dataset_id,
        subtitle=subtitle,
        description=_build_kaggle_description(inputs),
        licenses=[KaggleLicense(name=OPEN_DATA_LICENSE)],
        keywords=list(DEFAULT_KAGGLE_KEYWORDS),
    )
    bundle = _stage_and_finalize_bundle(
        platform="kaggle",
        dataset_id=dataset_id,
        out_dir=out_dir,
        inputs=inputs,
        platform_files={
            DATASET_METADATA_FILENAME: metadata.model_dump_json(indent=2) + "\n",
        },
        created_at=created_at,
    )
    return metadata, bundle


def export_hf_bundle(
    *,
    owner: str,
    repo_name: str = DEFAULT_HF_REPO_NAME,
    out_dir: Path = Path("dist/hf-export"),
    repo_root: Path = Path("."),
    manifests_dir: Path = Path("data/manifests"),
    modelcif_dir: Path = Path("data/modelcif"),
    fasta_dir: Path = Path("data/fasta"),
    annotations_dir: Path | None = None,
    batches: Sequence[str] | None = None,
    pretty_name: str = DEFAULT_HF_PRETTY_NAME,
    include_jsonl: bool = False,
    force: bool = False,
    created_at: datetime | None = None,
) -> tuple[HfDatasetCardMetadata, DatasetBundleManifest]:
    """Assemble and validate a sanitized, checksummed Hugging Face dataset bundle."""
    repo_id = _normalize_hf_repo_id(owner, repo_name)
    _guard_out_dir(
        out_dir,
        force=force,
        sentinel_files=(HF_CARD_FILENAME, BUNDLE_MANIFEST_FILENAME),
    )

    resolved_annotations_dir = (
        annotations_dir if annotations_dir is not None else repo_root / "data" / "annotations"
    )
    inputs = _collect_and_validate_inputs(
        repo_root=repo_root,
        manifests_dir=manifests_dir,
        modelcif_dir=modelcif_dir,
        fasta_dir=fasta_dir,
        annotations_dir=resolved_annotations_dir,
        batches=batches,
        include_jsonl=include_jsonl,
    )
    card_meta = HfDatasetCardMetadata(
        repo_id=repo_id,
        pretty_name=pretty_name,
        license="cc-by-4.0",
        tags=list(DEFAULT_HF_TAGS),
        configs=_build_hf_configs(inputs.parquet_files, inputs.annotation_parquet_files),
    )
    readme_text = _render_hf_dataset_card(card_meta, inputs)
    bundle = _stage_and_finalize_bundle(
        platform="huggingface",
        dataset_id=repo_id,
        out_dir=out_dir,
        inputs=inputs,
        platform_files={HF_CARD_FILENAME: readme_text},
        created_at=created_at,
    )
    return card_meta, bundle
