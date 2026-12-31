"""Phase 4 ModelCIF packaging, provenance embedding, and validation."""

from __future__ import annotations

import hashlib
import json
import logging
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pyarrow.parquet as pq

from canidfold.models import (
    AuditRunMetadata,
    CanidProteinAudit,
    FastaProvenance,
    ModelCifManifest,
    ModelCifTargetRecord,
    PlddtSummary,
    UniProtTargetProvenance,
)

logger = logging.getLogger(__name__)

MANIFEST_METADATA_KEY = b"canidfold_metadata"
MODELCIF_MANIFEST_FILENAME = "modelcif_manifest.json"
DEFAULT_SOFTWARE_NAME = "LocalColabFold"
DEFAULT_SOFTWARE_VERSION = "unknown"
DEFAULT_TOOL_VERSION = "0.2.0"
OPEN_DATA_LICENSE = "CC-BY-4.0"

DISALLOWED_CLOSED_MODEL_RE = re.compile(
    r"(alphafold[\s_-]?3|af3\b|alphafold[\s_-]?server)",
    re.IGNORECASE,
)

RELAXED_PDB_RE = re.compile(r"^(.+)_relaxed_rank_001_(.+)\.pdb$")
UNRELAXED_PDB_RE = re.compile(r"^(.+)_unrelaxed_rank_001_(.+)\.pdb$")
SCORES_JSON_RE = re.compile(r"^(.+)_scores_rank_001_(.+)\.json$")
OTHER_RANK_RE = re.compile(
    r"^(.+)_(?:relaxed|unrelaxed|scores)_rank_(?!001)\d{3}_.+\.(?:pdb|json)$"
)
MODEL_SUFFIX_RE = re.compile(r"^(?P<preset>.+?)_model_(?P<model>\d+)(?:_seed_(?P<seed>\d+))?$")
LOG_VERSION_RE = re.compile(
    r"Running\s+colabfold\s+([^\s(]+)(?:\s*\(([0-9a-fA-F]{7,40})\))?",
    re.IGNORECASE,
)

_UNQUOTED_SAFE_RE = re.compile(r"^[A-Za-z0-9._:/+\-=,%|<>()\[\]]+$")

AA3_TO_AA1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "SEC": "U",
    "PYL": "O",
    "ASX": "B",
    "GLX": "Z",
    "XLE": "J",
    "UNK": "X",
}

CHEM_COMP_NAMES: dict[str, str] = {
    "ALA": "ALANINE",
    "ARG": "ARGININE",
    "ASN": "ASPARAGINE",
    "ASP": "ASPARTIC ACID",
    "CYS": "CYSTEINE",
    "GLN": "GLUTAMINE",
    "GLU": "GLUTAMIC ACID",
    "GLY": "GLYCINE",
    "HIS": "HISTIDINE",
    "ILE": "ISOLEUCINE",
    "LEU": "LEUCINE",
    "LYS": "LYSINE",
    "MET": "METHIONINE",
    "PHE": "PHENYLALANINE",
    "PRO": "PROLINE",
    "SER": "SERINE",
    "THR": "THREONINE",
    "TRP": "TRYPTOPHAN",
    "TYR": "TYROSINE",
    "VAL": "VALINE",
    "SEC": "SELENOCYSTEINE",
    "PYL": "PYRROLYSINE",
    "ASX": "ASPARTIC ACID OR ASPARAGINE",
    "GLX": "GLUTAMIC ACID OR GLUTAMINE",
    "XLE": "LEUCINE OR ISOLEUCINE",
    "UNK": "UNKNOWN",
}

REQUIRED_MODELCIF_CATEGORIES: tuple[str, ...] = (
    "_entry",
    "_audit_conform",
    "_struct",
    "_pdbx_data_usage",
    "_entity",
    "_entity_poly",
    "_entity_poly_seq",
    "_struct_asym",
    "_chem_comp",
    "_software",
    "_ma_data",
    "_ma_data_group",
    "_ma_target_entity",
    "_ma_target_entity_instance",
    "_ma_target_ref_db_details",
    "_ma_software_group",
    "_ma_software_parameter",
    "_ma_protocol_step",
    "_ma_model_list",
    "_ma_qa_metric",
    "_ma_qa_metric_global",
    "_ma_qa_metric_local",
    "_atom_type",
    "_atom_site",
)

_CIF_INAPPLICABLE = object()


class ModelCifPackagingError(ValueError):
    """Raised when ModelCIF packaging or validation fails."""


@dataclass(frozen=True)
class PdbAtom:
    """Parsed ATOM record from a rank-1 PDB structure."""

    serial: int
    atom_name: str
    alt_loc: str
    comp_id: str
    chain_id: str
    auth_seq_id: int
    ins_code: str
    label_seq_id: int
    x: float
    y: float
    z: float
    occupancy: float
    b_factor: float
    element: str


@dataclass(frozen=True)
class PdbResidue:
    """Deduplicated residue record derived from PDB CA atoms."""

    chain_id: str
    label_seq_id: int
    auth_seq_id: int
    ins_code: str
    comp_id: str
    one_letter: str
    plddt: float


@dataclass(frozen=True)
class ParsedPdbStructure:
    """Parsed single-model PDB coordinates, residue sequence, and pLDDT stats."""

    atoms: list[PdbAtom]
    residues: list[PdbResidue]
    chains: list[str]
    chain_sequences: dict[str, str]
    combined_sequence: str
    plddt_mean: float
    pct_ge_90: float
    pct_ge_70: float
    pct_lt_50: float


@dataclass(frozen=True)
class CifLoop:
    """Parsed STAR/mmCIF loop table."""

    columns: list[str]
    rows: list[list[str]]

    def as_dicts(self) -> list[dict[str, str]]:
        return [dict(zip(self.columns, row, strict=True)) for row in self.rows]


@dataclass(frozen=True)
class ParsedCifBlock:
    """Parsed single-block mmCIF/ModelCIF document."""

    block_id: str
    items: dict[str, str]
    loops: dict[str, CifLoop]

    @property
    def categories(self) -> set[str]:
        cats: set[str] = set()
        for tag in self.items:
            cats.add(tag.split(".", 1)[0])
        cats.update(self.loops.keys())
        return cats


def _atomic_write_text(target: Path, content: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f"{target.name}.tmp")
    try:
        tmp_path.write_text(content, encoding="utf-8")
        tmp_path.replace(target)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sanitize_identifier(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")


def _assert_open_weight_provenance(label: str, value: str | None) -> None:
    if value and DISALLOWED_CLOSED_MODEL_RE.search(value):
        raise ModelCifPackagingError(
            f"ADR-001 violation: disallowed non-open/non-commercial {label} {value!r}. "
            "Only open-weight models (e.g., ColabFold/AlphaFold 2, Boltz-2, OpenFold3) "
            "are permitted."
        )


def parse_provenance_fasta(fasta_path: Path) -> dict[str, FastaProvenance]:
    """Parse FASTA records with optional ``acc|taxon|seq_ver|crc64`` provenance headers."""
    if not fasta_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    entries: dict[str, FastaProvenance] = {}
    current_header: str | None = None
    seq_parts: list[str] = []

    def _flush() -> None:
        nonlocal current_header, seq_parts
        if current_header is None:
            return
        sequence = "".join(seq_parts).strip().upper()
        if not sequence:
            raise ModelCifPackagingError(
                f"FASTA entry {current_header!r} in {fasta_path} has an empty sequence."
            )

        taxon_id: int | None = None
        seq_ver: int | None = None
        crc64: str | None = None
        if "|" in current_header:
            parts = current_header.split("|")
            if len(parts) != 4:
                raise ModelCifPackagingError(
                    f"Malformed FASTA provenance header {current_header!r} in {fasta_path}; "
                    "expected 'acc|taxon|seq_ver|crc64'."
                )
            acc, raw_taxon, raw_ver, raw_crc = (p.strip() for p in parts)
            if not acc or not raw_crc:
                raise ModelCifPackagingError(
                    f"Malformed FASTA provenance header {current_header!r} in {fasta_path}; "
                    "accession and crc64 must be non-empty."
                )
            try:
                taxon_id = int(raw_taxon)
                seq_ver = int(raw_ver)
            except ValueError as exc:
                raise ModelCifPackagingError(
                    f"Malformed FASTA provenance header {current_header!r} in {fasta_path}; "
                    "taxon_id and sequence_version must be integers."
                ) from exc
            if taxon_id < 1 or seq_ver < 1:
                raise ModelCifPackagingError(
                    f"Malformed FASTA provenance header {current_header!r} in {fasta_path}; "
                    "taxon_id and sequence_version must be >= 1."
                )
            accession = acc
            crc64 = raw_crc
        else:
            accession = current_header.split()[0].strip()
            if not accession:
                raise ModelCifPackagingError(
                    f"Empty accession in FASTA header {current_header!r} ({fasta_path})."
                )

        if accession in entries:
            raise ModelCifPackagingError(
                f"Duplicate accession {accession!r} in FASTA file {fasta_path}."
            )

        entries[accession] = FastaProvenance(
            accession=accession,
            header=current_header,
            taxon_id=taxon_id,
            sequence_version=seq_ver,
            sequence_crc64=crc64,
            sequence=sequence,
            sequence_length=len(sequence),
        )
        current_header = None
        seq_parts = []

    for line_no, raw_line in enumerate(
        fasta_path.read_text(encoding="utf-8").splitlines(),
        start=1,
    ):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            current_header = line[1:].strip()
            if not current_header:
                raise ModelCifPackagingError(
                    f"Empty FASTA header at line {line_no} in {fasta_path}."
                )
        else:
            if current_header is None:
                raise ModelCifPackagingError(
                    f"Unexpected sequence data before first FASTA header at line {line_no} "
                    f"in {fasta_path}."
                )
            seq_parts.append(line)

    _flush()
    if not entries:
        raise ModelCifPackagingError(f"FASTA file {fasta_path} contains no entries.")
    return entries


def _load_sibling_metadata(manifest_path: Path) -> AuditRunMetadata | None:
    meta_path = manifest_path.with_suffix(".meta.json")
    if meta_path.is_file():
        return AuditRunMetadata.model_validate_json(meta_path.read_text(encoding="utf-8"))
    return None


def load_audit_manifest_map(
    manifest_path: Path,
) -> tuple[dict[str, CanidProteinAudit], AuditRunMetadata | None]:
    """Load and validate a ``.jsonl`` or ``.parquet`` audit manifest keyed by accession."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Manifest file not found: {manifest_path}")

    suffix = manifest_path.suffix.lower()
    records: list[CanidProteinAudit] = []
    metadata: AuditRunMetadata | None = None

    if suffix == ".jsonl":
        text = manifest_path.read_text(encoding="utf-8")
        for line_no, line in enumerate(text.splitlines(), start=1):
            stripped = line.strip()
            if not stripped:
                continue
            try:
                records.append(CanidProteinAudit.model_validate_json(stripped))
            except Exception:
                logger.error("Invalid record at %s line %d", manifest_path, line_no)
                raise
        metadata = _load_sibling_metadata(manifest_path)
    elif suffix == ".parquet":
        table = pq.read_table(manifest_path)
        schema_meta = table.schema.metadata or {}
        if MANIFEST_METADATA_KEY in schema_meta:
            raw_meta = schema_meta[MANIFEST_METADATA_KEY].decode("utf-8")
            metadata = AuditRunMetadata.model_validate(json.loads(raw_meta))
        else:
            metadata = _load_sibling_metadata(manifest_path)

        for idx, row in enumerate(table.to_pylist()):
            try:
                records.append(CanidProteinAudit.model_validate(row))
            except Exception:
                logger.error("Invalid Parquet row %d in %s", idx, manifest_path)
                raise
    else:
        raise ModelCifPackagingError(
            f"Unsupported manifest format {manifest_path.suffix!r}; expected .jsonl or .parquet."
        )

    by_accession: dict[str, CanidProteinAudit] = {}
    for rec in records:
        if rec.accession in by_accession:
            raise ModelCifPackagingError(
                f"Duplicate accession {rec.accession!r} in manifest {manifest_path}."
            )
        by_accession[rec.accession] = rec

    return by_accession, metadata


def detect_colabfold_run_metadata(run_dir: Path) -> tuple[str | None, str | None, str | None]:
    """Extract ``(version, commit, model_type)`` from ``config.json`` and ``log.txt``."""
    version: str | None = None
    commit: str | None = None
    model_type: str | None = None

    config_path = run_dir / "config.json"
    if config_path.is_file():
        try:
            config_data = json.loads(config_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ModelCifPackagingError(
                f"Failed to parse ColabFold config.json at {config_path}: {exc}"
            ) from exc
        if not isinstance(config_data, dict):
            raise ModelCifPackagingError(
                f"Invalid config.json at {config_path}: expected JSON object."
            )
        raw_version = config_data.get("version")
        if isinstance(raw_version, str) and raw_version.strip():
            version = raw_version.strip()
        raw_commit = config_data.get("commit")
        if isinstance(raw_commit, str) and raw_commit.strip():
            commit = raw_commit.strip()
        raw_model_type = config_data.get("model_type")
        if isinstance(raw_model_type, str):
            stripped_model = raw_model_type.strip()
            if stripped_model and stripped_model.lower() != "auto":
                model_type = stripped_model

    log_path = run_dir / "log.txt"
    if (version is None or commit is None) and log_path.is_file():
        log_text = log_path.read_text(encoding="utf-8")
        if match := LOG_VERSION_RE.search(log_text):
            if version is None and match.group(1):
                version = match.group(1).strip()
            if commit is None and match.group(2):
                commit = match.group(2).strip()

    return version, commit, model_type


def _infer_element(atom_name: str, comp_id: str, raw_element: str) -> str:
    cleaned = raw_element.strip().upper()
    if cleaned:
        return cleaned
    stripped = atom_name.strip().lstrip("0123456789").upper()
    if stripped == "SE" and comp_id.upper() in {"MSE", "SEC"}:
        return "SE"
    if stripped:
        return stripped[0]
    return "C"


def _compute_plddt_stats(plddts: list[float]) -> tuple[float, float, float, float]:
    count = len(plddts)
    mean_plddt = round(sum(plddts) / count, 2)
    pct_ge_90 = round(100.0 * sum(1 for v in plddts if v >= 90.0) / count, 1)
    pct_ge_70 = round(100.0 * sum(1 for v in plddts if v >= 70.0) / count, 1)
    pct_lt_50 = round(100.0 * sum(1 for v in plddts if v < 50.0) / count, 1)
    return mean_plddt, pct_ge_90, pct_ge_70, pct_lt_50


def parse_pdb_structure(pdb_path: Path) -> ParsedPdbStructure:
    """Parse a single-model rank-1 PDB file and compute pLDDT summary statistics."""
    try:
        lines = pdb_path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise ModelCifPackagingError(f"Failed reading PDB {pdb_path.name}: {exc}") from exc

    raw_atoms: list[
        tuple[int, str, str, str, str, int, str, float, float, float, float, float, str]
    ] = []
    seen_ca: set[tuple[str, int, str]] = set()
    residues: list[PdbResidue] = []
    residue_seq_map: dict[tuple[str, int, str], int] = {}
    chain_counters: dict[str, int] = {}
    chains: list[str] = []
    in_model = False

    for line_no, line in enumerate(lines, start=1):
        if line.startswith("MODEL"):
            in_model = True
            continue
        if line.startswith("ENDMDL") and in_model:
            break
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 66:
            raise ModelCifPackagingError(
                f"Malformed ATOM record at line {line_no} in {pdb_path.name}: "
                f"expected >= 66 chars, got {len(line)}."
            )
        try:
            serial = int(line[6:11].strip())
            atom_name = line[12:16].strip()
            alt_loc = line[16].strip()
            comp_id = line[17:20].strip().upper()
            chain_id = line[21].strip() or "A"
            auth_seq_id = int(line[22:26].strip())
            ins_code = line[26].strip()
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            occupancy = float(line[54:60].strip())
            b_factor = float(line[60:66].strip())
        except ValueError as exc:
            raise ModelCifPackagingError(
                f"Malformed numeric field in ATOM record at line {line_no} in {pdb_path.name}: "
                f"{exc}"
            ) from exc

        if not all(math.isfinite(val) for val in (x, y, z, occupancy, b_factor)):
            raise ModelCifPackagingError(
                f"Non-finite coordinate/occupancy/B-factor at line {line_no} in {pdb_path.name}."
            )
        if not atom_name or not comp_id:
            raise ModelCifPackagingError(
                f"Missing atom or residue name at line {line_no} in {pdb_path.name}."
            )

        raw_element = line[76:78] if len(line) >= 78 else ""
        element = _infer_element(atom_name, comp_id, raw_element)
        raw_atoms.append(
            (
                serial,
                atom_name,
                alt_loc,
                comp_id,
                chain_id,
                auth_seq_id,
                ins_code,
                x,
                y,
                z,
                occupancy,
                b_factor,
                element,
            )
        )

        res_key = (chain_id, auth_seq_id, ins_code)
        if atom_name == "CA" and alt_loc in {"", "A"} and res_key not in seen_ca:
            if not (0.0 <= b_factor <= 100.0):
                raise ModelCifPackagingError(
                    f"CA B-factor pLDDT out of range [0, 100] at line {line_no} "
                    f"in {pdb_path.name}: {b_factor}"
                )
            seen_ca.add(res_key)
            if chain_id not in chain_counters:
                chain_counters[chain_id] = 0
                chains.append(chain_id)
            chain_counters[chain_id] += 1
            label_seq_id = chain_counters[chain_id]
            residue_seq_map[res_key] = label_seq_id
            residues.append(
                PdbResidue(
                    chain_id=chain_id,
                    label_seq_id=label_seq_id,
                    auth_seq_id=auth_seq_id,
                    ins_code=ins_code,
                    comp_id=comp_id,
                    one_letter=AA3_TO_AA1.get(comp_id, "X"),
                    plddt=b_factor,
                )
            )

    if not raw_atoms:
        raise ModelCifPackagingError(f"No ATOM records found in {pdb_path.name}.")
    if not residues:
        raise ModelCifPackagingError(f"No ATOM CA records found in {pdb_path.name}.")

    atoms: list[PdbAtom] = []
    for (
        serial,
        atom_name,
        alt_loc,
        comp_id,
        chain_id,
        auth_seq_id,
        ins_code,
        x,
        y,
        z,
        occupancy,
        b_factor,
        element,
    ) in raw_atoms:
        res_key = (chain_id, auth_seq_id, ins_code)
        if res_key not in residue_seq_map:
            raise ModelCifPackagingError(
                f"ATOM {atom_name} for residue {chain_id}:{auth_seq_id}{ins_code} in "
                f"{pdb_path.name} has no matching CA atom."
            )
        atoms.append(
            PdbAtom(
                serial=serial,
                atom_name=atom_name,
                alt_loc=alt_loc,
                comp_id=comp_id,
                chain_id=chain_id,
                auth_seq_id=auth_seq_id,
                ins_code=ins_code,
                label_seq_id=residue_seq_map[res_key],
                x=x,
                y=y,
                z=z,
                occupancy=occupancy,
                b_factor=b_factor,
                element=element,
            )
        )

    chain_sequences: dict[str, str] = {
        chain: "".join(r.one_letter for r in residues if r.chain_id == chain) for chain in chains
    }
    combined_sequence = "".join(chain_sequences[c] for c in chains)
    plddt_mean, pct_ge_90, pct_ge_70, pct_lt_50 = _compute_plddt_stats(
        [r.plddt for r in residues]
    )
    return ParsedPdbStructure(
        atoms=atoms,
        residues=residues,
        chains=chains,
        chain_sequences=chain_sequences,
        combined_sequence=combined_sequence,
        plddt_mean=plddt_mean,
        pct_ge_90=pct_ge_90,
        pct_ge_70=pct_ge_70,
        pct_lt_50=pct_lt_50,
    )


def parse_scores_json(scores_path: Path, expected_residue_count: int) -> float | None:
    """Validate a rank-1 ColabFold score JSON and return rounded pTM if present."""
    try:
        data = json.loads(scores_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ModelCifPackagingError(
            f"Failed parsing score JSON {scores_path.name}: {exc}"
        ) from exc

    if not isinstance(data, dict):
        raise ModelCifPackagingError(
            f"Invalid score JSON {scores_path.name}: expected JSON object."
        )

    if "plddt" in data and data["plddt"] is not None:
        raw_plddts = data["plddt"]
        if not isinstance(raw_plddts, list):
            raise ModelCifPackagingError(
                f"Invalid 'plddt' field in {scores_path.name}: expected list of numbers."
            )
        if len(raw_plddts) != expected_residue_count:
            raise ModelCifPackagingError(
                f"Score JSON pLDDT length mismatch in {scores_path.name}: "
                f"got {len(raw_plddts)}, expected {expected_residue_count} from PDB CA atoms."
            )
        for idx, value in enumerate(raw_plddts):
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(float(value))
                or not (0.0 <= float(value) <= 100.0)
            ):
                raise ModelCifPackagingError(
                    f"Invalid pLDDT value at index {idx} in {scores_path.name}: {value!r}"
                )

    raw_ptm = data.get("ptm")
    if raw_ptm is None:
        return None
    if (
        isinstance(raw_ptm, bool)
        or not isinstance(raw_ptm, (int, float))
        or not math.isfinite(float(raw_ptm))
    ):
        raise ModelCifPackagingError(
            f"Invalid 'ptm' value in {scores_path.name}: {raw_ptm!r}"
        )
    ptm_val = float(raw_ptm)
    if not (0.0 <= ptm_val <= 1.0):
        raise ModelCifPackagingError(
            f"Score JSON 'ptm' out of range [0, 1] in {scores_path.name}: {ptm_val}"
        )
    return round(ptm_val, 4)


def _parse_model_suffix(suffix: str) -> tuple[str, int | None, int | None]:
    if match := MODEL_SUFFIX_RE.match(suffix):
        preset = match.group("preset").strip()
        model_index = int(match.group("model"))
        seed = int(match.group("seed")) if match.group("seed") is not None else None
        return preset, model_index, seed
    return suffix.strip(), None, None


def _format_cif_value(value: Any) -> str:
    if value is None:
        return "?"
    if value is _CIF_INAPPLICABLE:
        return "."
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ModelCifPackagingError(f"Cannot format non-finite float for mmCIF: {value!r}")
        return f"{value:.4f}".rstrip("0").rstrip(".") if "." in f"{value:.4f}" else str(value)
    text = str(value)
    if text == "":
        return "''"
    if "\n" in text or ("'" in text and '"' in text):
        return f"\n;{text}\n;"
    if _UNQUOTED_SAFE_RE.match(text) and text not in {"?", "."}:
        return text
    if "'" not in text:
        return f"'{text}'"
    return f'"{text}"'


def _append_loop(lines: list[str], columns: list[str], rows: list[list[Any]]) -> None:
    lines.append("loop_")
    for col in columns:
        lines.append(col)
    for row in rows:
        if len(row) != len(columns):
            raise ModelCifPackagingError(
                f"Internal mmCIF loop error: row length {len(row)} != {len(columns)}"
            )
        formatted = [_format_cif_value(v) for v in row]
        if any(tok.startswith("\n;") for tok in formatted):
            for tok in formatted:
                if tok.startswith("\n;"):
                    lines.append(tok.lstrip("\n"))
                else:
                    lines.append(tok)
        else:
            lines.append(" ".join(formatted))
    lines.append("#")


def _append_pair(lines: list[str], tag: str, value: Any) -> None:
    formatted = _format_cif_value(value)
    if formatted.startswith("\n;"):
        lines.append(f"{tag}{formatted}")
    else:
        lines.append(f"{tag} {formatted}")


def render_modelcif(
    *,
    entry_id: str,
    structure: ParsedPdbStructure,
    provenance: UniProtTargetProvenance,
    plddt: PlddtSummary,
    software_name: str,
    software_version: str,
    software_commit: str | None,
    model_preset: str,
    is_relaxed: bool,
    source_pdb_filename: str,
    source_pdb_sha256: str,
    source_scores_filename: str,
    source_scores_sha256: str,
    packaged_at: datetime,
    tool_version: str = DEFAULT_TOOL_VERSION,
) -> str:
    """Render a self-contained, provenance-rich ModelCIF document for one target."""
    lines: list[str] = [f"data_{entry_id}", "#"]
    _append_pair(lines, "_entry.id", entry_id)
    lines.append("#")

    _append_loop(
        lines,
        [
            "_audit_conform.dict_name",
            "_audit_conform.dict_version",
            "_audit_conform.dict_location",
        ],
        [
            [
                "mmcif_pdbx.dic",
                "5.392",
                "https://raw.githubusercontent.com/ihmwg/ModelCIF/master/dist/mmcif_pdbx_v50.dic",
            ],
            [
                "mmcif_ma.dic",
                "1.4.8",
                "https://raw.githubusercontent.com/ihmwg/ModelCIF/master/dist/mmcif_ma.dic",
            ],
        ],
    )

    title = (
        provenance.protein_name
        or f"Predicted structure of {provenance.accession} ({model_preset})"
    )
    _append_pair(lines, "_struct.entry_id", entry_id)
    _append_pair(lines, "_struct.title", title)
    lines.append("#")

    _append_pair(lines, "_pdbx_data_usage.id", 1)
    _append_pair(lines, "_pdbx_data_usage.type", "license")
    _append_pair(lines, "_pdbx_data_usage.details", OPEN_DATA_LICENSE)
    _append_pair(
        lines,
        "_pdbx_data_usage.url",
        "https://creativecommons.org/licenses/by/4.0/",
    )
    lines.append("#")

    _append_pair(lines, "_entity.id", 1)
    _append_pair(lines, "_entity.type", "polymer")
    _append_pair(lines, "_entity.src_method", "man")
    _append_pair(lines, "_entity.pdbx_description", title)
    lines.append("#")

    if provenance.organism_name or provenance.taxon_id is not None:
        _append_pair(lines, "_entity_src_nat.entity_id", 1)
        _append_pair(lines, "_entity_src_nat.pdbx_src_id", 1)
        _append_pair(lines, "_entity_src_nat.pdbx_organism_scientific", provenance.organism_name)
        _append_pair(lines, "_entity_src_nat.pdbx_ncbi_taxonomy_id", provenance.taxon_id)
        lines.append("#")

    primary_chain = structure.chains[0]
    strand_ids = ",".join(structure.chains)
    _append_pair(lines, "_entity_poly.entity_id", 1)
    _append_pair(lines, "_entity_poly.type", "polypeptide(L)")
    _append_pair(lines, "_entity_poly.nstd_linkage", "no")
    _append_pair(lines, "_entity_poly.nstd_monomer", "no")
    _append_pair(lines, "_entity_poly.pdbx_seq_one_letter_code", structure.combined_sequence)
    _append_pair(lines, "_entity_poly.pdbx_seq_one_letter_code_can", structure.combined_sequence)
    _append_pair(lines, "_entity_poly.pdbx_strand_id", strand_ids)
    lines.append("#")

    poly_seq_rows: list[list[Any]] = []
    seen_comp_ids: set[str] = set()
    for residue in structure.residues:
        poly_seq_rows.append([1, residue.label_seq_id, residue.comp_id, "n"])
        seen_comp_ids.add(residue.comp_id)
    _append_loop(
        lines,
        [
            "_entity_poly_seq.entity_id",
            "_entity_poly_seq.num",
            "_entity_poly_seq.mon_id",
            "_entity_poly_seq.hetero",
        ],
        poly_seq_rows,
    )

    _append_loop(
        lines,
        ["_struct_asym.id", "_struct_asym.entity_id", "_struct_asym.details"],
        [[chain, 1, f"Predicted chain {chain}"] for chain in structure.chains],
    )

    chem_rows = [
        [comp_id, "L-peptide linking", CHEM_COMP_NAMES.get(comp_id, comp_id)]
        for comp_id in sorted(seen_comp_ids)
    ]
    _append_loop(
        lines,
        ["_chem_comp.id", "_chem_comp.type", "_chem_comp.name"],
        chem_rows,
    )

    sw_desc = f"{model_preset} open-weight structure prediction"
    if software_commit:
        sw_desc = f"{sw_desc} (commit {software_commit})"
    _append_loop(
        lines,
        [
            "_software.pdbx_ordinal",
            "_software.name",
            "_software.version",
            "_software.classification",
            "_software.description",
        ],
        [
            [1, software_name, software_version, "model building", sw_desc],
            [
                2,
                "canidfold",
                tool_version,
                "data preparation",
                "Open-science ModelCIF packaging and provenance validation",
            ],
        ],
    )

    _append_loop(
        lines,
        ["_ma_data.id", "_ma_data.name", "_ma_data.content_type"],
        [[1, f"{provenance.accession} rank-1 model", "model coordinates"]],
    )
    _append_loop(
        lines,
        ["_ma_data_group.ordinal_id", "_ma_data_group.group_id", "_ma_data_group.data_id"],
        [[1, 1, 1]],
    )
    _append_loop(
        lines,
        ["_ma_target_entity.entity_id", "_ma_target_entity.data_id", "_ma_target_entity.origin"],
        [[1, 1, "reference database"]],
    )
    _append_loop(
        lines,
        [
            "_ma_target_entity_instance.asym_id",
            "_ma_target_entity_instance.entity_id",
            "_ma_target_entity_instance.details",
        ],
        [[chain, 1, f"Target instance {chain}"] for chain in structure.chains],
    )

    _append_pair(lines, "_ma_target_ref_db_details.target_entity_id", 1)
    _append_pair(lines, "_ma_target_ref_db_details.db_name", "UNP")
    _append_pair(lines, "_ma_target_ref_db_details.db_accession", provenance.accession)
    _append_pair(
        lines,
        "_ma_target_ref_db_details.db_code",
        provenance.uniprot_id or provenance.accession,
    )
    _append_pair(lines, "_ma_target_ref_db_details.is_primary", "YES")
    _append_pair(lines, "_ma_target_ref_db_details.seq_db_align_begin", 1)
    _append_pair(lines, "_ma_target_ref_db_details.seq_db_align_end", plddt.residue_count)
    _append_pair(lines, "_ma_target_ref_db_details.ncbi_taxonomy_id", provenance.taxon_id)
    _append_pair(lines, "_ma_target_ref_db_details.organism_scientific", provenance.organism_name)
    _append_pair(lines, "_ma_target_ref_db_details.gene_name", provenance.gene_name)
    _append_pair(
        lines,
        "_ma_target_ref_db_details.seq_db_sequence_version_date",
        provenance.last_sequence_update_date.isoformat()
        if provenance.last_sequence_update_date is not None
        else None,
    )
    _append_pair(
        lines,
        "_ma_target_ref_db_details.seq_db_sequence_checksum",
        provenance.sequence_crc64,
    )
    lines.append("#")

    _append_loop(
        lines,
        [
            "_ma_software_group.ordinal_id",
            "_ma_software_group.group_id",
            "_ma_software_group.software_id",
        ],
        [[1, 1, 1], [2, 1, 2]],
    )

    sw_params: list[tuple[str, str, str | int]] = [
        ("localcolabfold_version", "string", software_version),
        ("localcolabfold_commit", "string", software_commit or "unknown"),
        ("model_preset", "string", model_preset),
        ("rank", "integer", 1),
        ("is_relaxed", "string", "true" if is_relaxed else "false"),
        ("source_pdb_filename", "string", source_pdb_filename),
        ("source_pdb_sha256", "string", source_pdb_sha256),
        ("source_scores_filename", "string", source_scores_filename),
        ("source_scores_sha256", "string", source_scores_sha256),
        ("license", "string", OPEN_DATA_LICENSE),
    ]
    if provenance.sequence_version is not None:
        sw_params.append(("uniprot_sequence_version", "integer", provenance.sequence_version))
    if provenance.uniprot_release is not None:
        sw_params.append(("uniprot_release", "string", provenance.uniprot_release))
    if provenance.sequence_crc64 is not None:
        sw_params.append(("uniprot_crc64", "string", provenance.sequence_crc64))
    if provenance.taxon_id is not None:
        sw_params.append(("uniprot_taxon_id", "integer", provenance.taxon_id))
    if provenance.last_sequence_update_date is not None:
        sw_params.append(
            (
                "uniprot_last_sequence_update_date",
                "string",
                provenance.last_sequence_update_date.isoformat(),
            )
        )
    if provenance.gap_reason is not None:
        sw_params.append(("gap_reason", "string", provenance.gap_reason.value))
    if provenance.compute_tier is not None:
        sw_params.append(("compute_tier", "string", provenance.compute_tier.value))

    _append_loop(
        lines,
        [
            "_ma_software_parameter.parameter_id",
            "_ma_software_parameter.group_id",
            "_ma_software_parameter.data_type",
            "_ma_software_parameter.name",
            "_ma_software_parameter.value",
        ],
        [
            [idx, 1, dtype, name, str(val)]
            for idx, (name, dtype, val) in enumerate(sw_params, start=1)
        ],
    )

    _append_loop(
        lines,
        [
            "_ma_protocol_step.ordinal_id",
            "_ma_protocol_step.protocol_id",
            "_ma_protocol_step.step_id",
            "_ma_protocol_step.method_type",
            "_ma_protocol_step.step_name",
            "_ma_protocol_step.software_group_id",
            "_ma_protocol_step.input_data_group_id",
            "_ma_protocol_step.output_data_group_id",
        ],
        [[1, 1, 1, "modeling", "ab initio modeling", 1, 1, 1]],
    )

    _append_pair(lines, "_ma_model_list.ordinal_id", 1)
    _append_pair(lines, "_ma_model_list.model_id", 1)
    _append_pair(lines, "_ma_model_list.model_group_id", 1)
    _append_pair(lines, "_ma_model_list.model_name", f"{provenance.accession} rank 1")
    _append_pair(
        lines,
        "_ma_model_list.model_group_name",
        f"{provenance.accession} ({model_preset})",
    )
    _append_pair(lines, "_ma_model_list.data_id", 1)
    _append_pair(lines, "_ma_model_list.model_type", "Ab initio model")
    lines.append("#")

    metric_defs: list[list[Any]] = [
        [1, "pLDDT", "local", "pLDDT", "predicted local distance difference test"],
        [2, "pLDDT", "global", "pLDDT", "mean per-residue pLDDT"],
        [3, "pLDDT_pct_ge_90", "global", "other", "percent residues with pLDDT >= 90"],
        [4, "pLDDT_pct_ge_70", "global", "other", "percent residues with pLDDT >= 70"],
        [5, "pLDDT_pct_lt_50", "global", "other", "percent residues with pLDDT < 50"],
    ]
    global_rows: list[list[Any]] = [
        [1, 1, 2, f"{plddt.mean_plddt:.2f}"],
        [2, 1, 3, f"{plddt.pct_ge_90:.1f}"],
        [3, 1, 4, f"{plddt.pct_ge_70:.1f}"],
        [4, 1, 5, f"{plddt.pct_lt_50:.1f}"],
    ]
    if plddt.ptm is not None:
        metric_defs.append([6, "pTM", "global", "other", "predicted TM-score"])
        global_rows.append([5, 1, 6, f"{plddt.ptm:.4f}"])

    _append_loop(
        lines,
        [
            "_ma_qa_metric.id",
            "_ma_qa_metric.name",
            "_ma_qa_metric.mode",
            "_ma_qa_metric.type",
            "_ma_qa_metric.description",
        ],
        metric_defs,
    )
    _append_loop(
        lines,
        [
            "_ma_qa_metric_global.ordinal_id",
            "_ma_qa_metric_global.model_id",
            "_ma_qa_metric_global.metric_id",
            "_ma_qa_metric_global.metric_value",
        ],
        global_rows,
    )

    local_rows = [
        [
            idx,
            1,
            1,
            res.chain_id,
            res.comp_id,
            res.label_seq_id,
            f"{res.plddt:.2f}",
        ]
        for idx, res in enumerate(structure.residues, start=1)
    ]
    _append_loop(
        lines,
        [
            "_ma_qa_metric_local.ordinal_id",
            "_ma_qa_metric_local.model_id",
            "_ma_qa_metric_local.metric_id",
            "_ma_qa_metric_local.label_asym_id",
            "_ma_qa_metric_local.label_comp_id",
            "_ma_qa_metric_local.label_seq_id",
            "_ma_qa_metric_local.metric_value",
        ],
        local_rows,
    )

    atom_types = sorted({atom.element for atom in structure.atoms})
    _append_loop(
        lines,
        ["_atom_type.symbol"],
        [[elem] for elem in atom_types],
    )

    atom_rows = [
        [
            "ATOM",
            atom.serial,
            atom.element,
            atom.atom_name,
            atom.alt_loc or _CIF_INAPPLICABLE,
            atom.comp_id,
            atom.chain_id,
            1,
            atom.label_seq_id,
            atom.ins_code or None,
            f"{atom.x:.3f}",
            f"{atom.y:.3f}",
            f"{atom.z:.3f}",
            f"{atom.occupancy:.2f}",
            f"{atom.b_factor:.2f}",
            atom.auth_seq_id,
            atom.comp_id,
            atom.chain_id,
            atom.atom_name,
            1,
        ]
        for atom in structure.atoms
    ]
    _append_loop(
        lines,
        [
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_entity_id",
            "_atom_site.label_seq_id",
            "_atom_site.pdbx_PDB_ins_code",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.B_iso_or_equiv",
            "_atom_site.auth_seq_id",
            "_atom_site.auth_comp_id",
            "_atom_site.auth_asym_id",
            "_atom_site.auth_atom_id",
            "_atom_site.pdbx_PDB_model_num",
        ],
        atom_rows,
    )

    _ = (primary_chain, packaged_at)
    return "\n".join(lines) + "\n"


def _tokenize_cif(text: str) -> list[str]:
    """Tokenize STAR/mmCIF text supporting comments, quotes, and multiline ``;`` blocks."""
    tokens: list[str] = []
    n = len(text)
    i = 0
    while i < n:
        ch = text[i]
        if ch.isspace():
            i += 1
            continue
        if ch == "#":
            newline = text.find("\n", i)
            i = n if newline == -1 else newline + 1
            continue
        if ch == ";" and (i == 0 or text[i - 1] == "\n"):
            i += 1
            end = text.find("\n;", i)
            if end == -1:
                raise ModelCifPackagingError("Unterminated multiline ';' block in mmCIF text.")
            tokens.append(text[i:end])
            i = end + 2
            continue
        if ch in {"'", '"'}:
            quote = ch
            start = i + 1
            i = start
            while i < n:
                if text[i] == quote and (i + 1 == n or text[i + 1].isspace()):
                    tokens.append(text[start:i])
                    i += 1
                    break
                i += 1
            else:
                raise ModelCifPackagingError(f"Unterminated {quote} quoted string in mmCIF text.")
            continue
        start = i
        while i < n and not text[i].isspace():
            i += 1
        tokens.append(text[start:i])
    return tokens


def parse_cif_block(cif_text: str) -> ParsedCifBlock:
    """Parse a single-block mmCIF/ModelCIF string and enforce STAR syntax rules."""
    tokens = _tokenize_cif(cif_text)
    if not tokens or not tokens[0].startswith("data_"):
        raise ModelCifPackagingError("Invalid mmCIF: document must start with a 'data_' block.")
    block_id = tokens[0][5:]
    if not block_id:
        raise ModelCifPackagingError("Invalid mmCIF: empty 'data_' block identifier.")

    items: dict[str, str] = {}
    loops: dict[str, CifLoop] = {}
    i = 1
    n = len(tokens)
    while i < n:
        tok = tokens[i]
        if tok.lower() == "loop_":
            i += 1
            columns: list[str] = []
            while i < n and tokens[i].startswith("_"):
                columns.append(tokens[i])
                i += 1
            if not columns:
                raise ModelCifPackagingError("Invalid mmCIF: 'loop_' with no column headers.")
            values: list[str] = []
            while i < n and not tokens[i].startswith("_") and tokens[i].lower() != "loop_":
                if tokens[i].startswith("data_"):
                    raise ModelCifPackagingError(
                        "Invalid mmCIF: unexpected second 'data_' block."
                    )
                values.append(tokens[i])
                i += 1
            if not values:
                raise ModelCifPackagingError(
                    f"Invalid mmCIF: empty 'loop_' for {columns[0].split('.', 1)[0]}."
                )
            if len(values) % len(columns) != 0:
                raise ModelCifPackagingError(
                    f"Invalid mmCIF: ragged 'loop_' for {columns[0].split('.', 1)[0]} "
                    f"({len(values)} values for {len(columns)} columns)."
                )
            cat = columns[0].split(".", 1)[0]
            rows = [values[j : j + len(columns)] for j in range(0, len(values), len(columns))]
            loops[cat] = CifLoop(columns=columns, rows=rows)
        elif tok.startswith("_"):
            if i + 1 >= n:
                raise ModelCifPackagingError(f"Invalid mmCIF: missing value for tag {tok}.")
            items[tok] = tokens[i + 1]
            i += 2
        else:
            raise ModelCifPackagingError(f"Invalid mmCIF: unexpected token {tok!r}.")

    return ParsedCifBlock(block_id=block_id, items=items, loops=loops)


def validate_modelcif(
    cif_text: str,
    *,
    expected_accession: str,
    expected_atom_count: int,
    expected_residue_count: int,
    expected_plddt: PlddtSummary,
    expected_taxon_id: int | None = None,
    expected_crc64: str | None = None,
) -> ParsedCifBlock:
    """Parse and strictly validate a rendered ModelCIF document against provenance."""
    block = parse_cif_block(cif_text)
    missing_cats = [cat for cat in REQUIRED_MODELCIF_CATEGORIES if cat not in block.categories]
    if missing_cats:
        raise ModelCifPackagingError(
            f"ModelCIF missing required categories for {expected_accession}: "
            + ", ".join(missing_cats)
        )

    audit_rows = block.loops["_audit_conform"].as_dicts()
    dict_names = {row.get("_audit_conform.dict_name") for row in audit_rows}
    if "mmcif_ma.dic" not in dict_names:
        raise ModelCifPackagingError(
            f"ModelCIF for {expected_accession} missing 'mmcif_ma.dic' in _audit_conform."
        )

    if block.items.get("_pdbx_data_usage.details") != OPEN_DATA_LICENSE:
        raise ModelCifPackagingError(
            f"ModelCIF for {expected_accession} missing {OPEN_DATA_LICENSE} in _pdbx_data_usage."
        )

    atom_rows = block.loops["_atom_site"].as_dicts()
    if len(atom_rows) != expected_atom_count:
        raise ModelCifPackagingError(
            f"ModelCIF _atom_site row count mismatch for {expected_accession}: "
            f"got {len(atom_rows)}, expected {expected_atom_count}."
        )
    numeric_cols = (
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
    )
    for row_idx, row in enumerate(atom_rows, start=1):
        for col in numeric_cols:
            try:
                val = float(row[col])
            except (KeyError, ValueError) as exc:
                raise ModelCifPackagingError(
                    f"ModelCIF invalid numeric {col} at _atom_site row {row_idx} "
                    f"for {expected_accession}."
                ) from exc
            if not math.isfinite(val):
                raise ModelCifPackagingError(
                    f"ModelCIF non-finite {col} at _atom_site row {row_idx} "
                    f"for {expected_accession}."
                )

    local_rows = block.loops["_ma_qa_metric_local"].as_dicts()
    if len(local_rows) != expected_residue_count:
        raise ModelCifPackagingError(
            f"ModelCIF _ma_qa_metric_local row count mismatch for {expected_accession}: "
            f"got {len(local_rows)}, expected {expected_residue_count}."
        )

    metric_names = {
        row["_ma_qa_metric.id"]: row["_ma_qa_metric.name"]
        for row in block.loops["_ma_qa_metric"].as_dicts()
    }
    global_values: dict[str, float] = {}
    for row in block.loops["_ma_qa_metric_global"].as_dicts():
        name = metric_names.get(row["_ma_qa_metric_global.metric_id"])
        if name is not None:
            global_values[name] = float(row["_ma_qa_metric_global.metric_value"])

    expected_globals = {
        "pLDDT": expected_plddt.mean_plddt,
        "pLDDT_pct_ge_90": expected_plddt.pct_ge_90,
        "pLDDT_pct_ge_70": expected_plddt.pct_ge_70,
        "pLDDT_pct_lt_50": expected_plddt.pct_lt_50,
    }
    if expected_plddt.ptm is not None:
        expected_globals["pTM"] = expected_plddt.ptm

    for key, exp_val in expected_globals.items():
        if key not in global_values:
            raise ModelCifPackagingError(
                f"ModelCIF missing global QA metric {key!r} for {expected_accession}."
            )
        if not math.isclose(global_values[key], exp_val, abs_tol=1e-3):
            raise ModelCifPackagingError(
                f"ModelCIF global QA metric {key!r} mismatch for {expected_accession}: "
                f"got {global_values[key]}, expected {exp_val}."
            )

    if block.items.get("_ma_target_ref_db_details.db_accession") != expected_accession:
        raise ModelCifPackagingError(
            f"ModelCIF _ma_target_ref_db_details.db_accession mismatch for {expected_accession}."
        )
    if expected_taxon_id is not None:
        got_taxon = block.items.get("_ma_target_ref_db_details.ncbi_taxonomy_id")
        if got_taxon != str(expected_taxon_id):
            raise ModelCifPackagingError(
                f"ModelCIF taxon_id mismatch for {expected_accession}: "
                f"got {got_taxon!r}, expected {expected_taxon_id!r}."
            )
    if expected_crc64 is not None:
        got_crc = block.items.get("_ma_target_ref_db_details.seq_db_sequence_checksum")
        if got_crc != expected_crc64:
            raise ModelCifPackagingError(
                f"ModelCIF sequence_crc64 mismatch for {expected_accession}: "
                f"got {got_crc!r}, expected {expected_crc64!r}."
            )

    return block


def _discover_run_files(
    run_dir: Path,
) -> tuple[
    dict[str, list[Path]],
    dict[str, list[Path]],
    dict[str, list[Path]],
    set[str],
]:
    relaxed: dict[str, list[Path]] = {}
    unrelaxed: dict[str, list[Path]] = {}
    scores: dict[str, list[Path]] = {}
    other_rank_targets: set[str] = set()

    for entry in sorted(run_dir.iterdir()):
        if not entry.is_file():
            continue
        name = entry.name
        if match := RELAXED_PDB_RE.match(name):
            relaxed.setdefault(match.group(1), []).append(entry)
        elif match := UNRELAXED_PDB_RE.match(name):
            unrelaxed.setdefault(match.group(1), []).append(entry)
        elif match := SCORES_JSON_RE.match(name):
            scores.setdefault(match.group(1), []).append(entry)
        elif match := OTHER_RANK_RE.match(name):
            other_rank_targets.add(match.group(1))

    return relaxed, unrelaxed, scores, other_rank_targets


def _merge_provenance(
    *,
    target: str,
    fasta_rec: FastaProvenance | None,
    manifest_rec: CanidProteinAudit | None,
    manifest_meta: AuditRunMetadata | None,
    uniprot_release_override: str | None,
    pdb_sequence: str,
) -> tuple[UniProtTargetProvenance, list[str]]:
    errors: list[str] = []
    sources: list[str] = []

    if fasta_rec is not None:
        sources.append("fasta")
    if manifest_rec is not None:
        sources.append("manifest")

    if fasta_rec is not None and manifest_rec is not None:
        if fasta_rec.taxon_id is not None and fasta_rec.taxon_id != manifest_rec.taxon_id:
            errors.append(
                f"{target}: taxon_id mismatch between FASTA ({fasta_rec.taxon_id}) "
                f"and manifest ({manifest_rec.taxon_id})"
            )
        if (
            fasta_rec.sequence_version is not None
            and fasta_rec.sequence_version != manifest_rec.sequence_version
        ):
            errors.append(
                f"{target}: sequence_version mismatch between FASTA "
                f"({fasta_rec.sequence_version}) and manifest ({manifest_rec.sequence_version})"
            )
        if (
            fasta_rec.sequence_crc64 is not None
            and fasta_rec.sequence_crc64 != manifest_rec.sequence_crc64
        ):
            errors.append(
                f"{target}: sequence_crc64 mismatch between FASTA "
                f"({fasta_rec.sequence_crc64}) and manifest ({manifest_rec.sequence_crc64})"
            )
        if fasta_rec.sequence != manifest_rec.sequence:
            errors.append(
                f"{target}: sequence mismatch between FASTA (len={fasta_rec.sequence_length}) "
                f"and manifest (len={manifest_rec.sequence_length})"
            )

    if fasta_rec is not None and pdb_sequence != fasta_rec.sequence:
        errors.append(
            f"{target}: PDB sequence (len={len(pdb_sequence)}) does not match FASTA sequence "
            f"(len={fasta_rec.sequence_length})"
        )
    if manifest_rec is not None and pdb_sequence != manifest_rec.sequence:
        errors.append(
            f"{target}: PDB sequence (len={len(pdb_sequence)}) does not match manifest sequence "
            f"(len={manifest_rec.sequence_length})"
        )

    uniprot_release = uniprot_release_override or (
        manifest_meta.uniprot_release if manifest_meta is not None else None
    )

    provenance = UniProtTargetProvenance(
        accession=target,
        uniprot_id=manifest_rec.uniprot_id if manifest_rec else None,
        reviewed=manifest_rec.reviewed if manifest_rec else None,
        protein_name=manifest_rec.protein_name if manifest_rec else None,
        gene_name=manifest_rec.gene_name if manifest_rec else None,
        organism_name=manifest_rec.organism_name if manifest_rec else None,
        taxon_id=(
            manifest_rec.taxon_id
            if manifest_rec is not None
            else (fasta_rec.taxon_id if fasta_rec is not None else None)
        ),
        proteome_ids=list(manifest_rec.proteome_ids) if manifest_rec else [],
        sequence_version=(
            manifest_rec.sequence_version
            if manifest_rec is not None
            else (fasta_rec.sequence_version if fasta_rec is not None else None)
        ),
        sequence_crc64=(
            manifest_rec.sequence_crc64
            if manifest_rec is not None
            else (fasta_rec.sequence_crc64 if fasta_rec is not None else None)
        ),
        last_sequence_update_date=(
            manifest_rec.last_sequence_update_date if manifest_rec is not None else None
        ),
        uniprot_release=uniprot_release,
        gap_reason=manifest_rec.gap_reason if manifest_rec is not None else None,
        compute_tier=manifest_rec.compute_tier if manifest_rec is not None else None,
        fasta_header=fasta_rec.header if fasta_rec is not None else None,
        provenance_sources=sources,
    )
    return provenance, errors


def _canonicalize_stem(
    stem: str,
    sanitized_header_to_acc: dict[str, str],
) -> str:
    return sanitized_header_to_acc.get(stem, stem)


def package_run_to_modelcif(
    *,
    run_dir: Path,
    out_dir: Path,
    manifest_path: Path | Sequence[Path] | None = None,
    fasta_path: Path | None = None,
    software_version: str | None = None,
    software_commit: str | None = None,
    model_preset: str | None = None,
    uniprot_release: str | None = None,
    packaged_at: datetime | None = None,
) -> tuple[ModelCifManifest, Path]:
    """Package a LocalColabFold run directory into validated ModelCIF files and manifest."""
    if not run_dir.is_dir():
        raise FileNotFoundError(f"Run directory not found: {run_dir}")

    fasta_map: dict[str, FastaProvenance] = {}
    sanitized_header_to_acc: dict[str, str] = {}
    if fasta_path is not None:
        fasta_map = parse_provenance_fasta(fasta_path)
        for acc, rec in fasta_map.items():
            sanitized = _sanitize_identifier(rec.header)
            if sanitized:
                sanitized_header_to_acc[sanitized] = acc
            sanitized_header_to_acc[_sanitize_identifier(acc)] = acc

    manifest_map: dict[str, CanidProteinAudit] = {}
    manifest_meta: AuditRunMetadata | None = None
    if manifest_path is not None:
        manifest_paths = (
            [manifest_path] if isinstance(manifest_path, Path) else list(manifest_path)
        )
        for mpath in manifest_paths:
            loaded_map, loaded_meta = load_audit_manifest_map(mpath)
            if manifest_meta is None and loaded_meta is not None:
                manifest_meta = loaded_meta
            for acc, rec in loaded_map.items():
                if acc in manifest_map:
                    existing = manifest_map[acc]
                    if (
                        existing.sequence != rec.sequence
                        or existing.sequence_crc64 != rec.sequence_crc64
                    ):
                        raise ModelCifPackagingError(
                            f"Conflicting sequence/CRC64 for {acc} across manifests."
                        )
                    if rec.audited_at > existing.audited_at:
                        manifest_map[acc] = rec
                else:
                    manifest_map[acc] = rec

    cfg_version, cfg_commit, cfg_model_type = detect_colabfold_run_metadata(run_dir)
    resolved_version = software_version or cfg_version or DEFAULT_SOFTWARE_VERSION
    resolved_commit = software_commit or cfg_commit

    _assert_open_weight_provenance("software_version", resolved_version)
    _assert_open_weight_provenance("config.json model_type", cfg_model_type)
    _assert_open_weight_provenance("model_preset", model_preset)

    raw_relaxed, raw_unrelaxed, raw_scores, raw_other = _discover_run_files(run_dir)

    relaxed: dict[str, list[Path]] = {}
    for stem, paths in raw_relaxed.items():
        key = _canonicalize_stem(stem, sanitized_header_to_acc)
        relaxed.setdefault(key, []).extend(paths)

    unrelaxed: dict[str, list[Path]] = {}
    for stem, paths in raw_unrelaxed.items():
        key = _canonicalize_stem(stem, sanitized_header_to_acc)
        unrelaxed.setdefault(key, []).extend(paths)

    scores: dict[str, list[Path]] = {}
    for stem, paths in raw_scores.items():
        key = _canonicalize_stem(stem, sanitized_header_to_acc)
        scores.setdefault(key, []).extend(paths)

    other_targets = {
        _canonicalize_stem(stem, sanitized_header_to_acc) for stem in raw_other
    }

    target_set = (
        set(relaxed) | set(unrelaxed) | set(scores) | other_targets | set(fasta_map)
    )
    if not target_set:
        raise ModelCifPackagingError(f"No rank-1 PDB or score files found in {run_dir}.")

    timestamp = (packaged_at or datetime.now(UTC)).astimezone(UTC)
    errors: list[str] = []
    staged: list[tuple[str, str, ModelCifTargetRecord]] = []
    observed_presets: set[str] = set()

    for target in sorted(target_set):
        rel_list = relaxed.get(target, [])
        unrel_list = unrelaxed.get(target, [])
        score_list = scores.get(target, [])

        if len(rel_list) > 1:
            errors.append(
                f"{target}: multiple relaxed rank-1 PDB files found: "
                + ", ".join(p.name for p in rel_list)
            )
            continue
        if len(unrel_list) > 1:
            errors.append(
                f"{target}: multiple unrelaxed rank-1 PDB files found: "
                + ", ".join(p.name for p in unrel_list)
            )
            continue
        if len(score_list) > 1:
            errors.append(
                f"{target}: multiple rank-1 score JSON files found: "
                + ", ".join(p.name for p in score_list)
            )
            continue

        if rel_list:
            pdb_path = rel_list[0]
            is_relaxed = True
            pdb_match = RELAXED_PDB_RE.match(pdb_path.name)
            pdb_suffix = pdb_match.group(2) if pdb_match else ""
        elif unrel_list:
            pdb_path = unrel_list[0]
            is_relaxed = False
            pdb_match = UNRELAXED_PDB_RE.match(pdb_path.name)
            pdb_suffix = pdb_match.group(2) if pdb_match else ""
        else:
            errors.append(f"{target}: missing rank-1 PDB file")
            pdb_path = None
            is_relaxed = False
            pdb_suffix = ""

        if not score_list:
            errors.append(f"{target}: missing *_scores_rank_001_*.json file")
            score_path = None
        else:
            score_path = score_list[0]

        if pdb_path is None or score_path is None:
            continue

        parsed_preset, model_index, seed = _parse_model_suffix(pdb_suffix)
        target_preset = model_preset or parsed_preset or cfg_model_type or "unknown"
        try:
            _assert_open_weight_provenance(f"model_preset for {target}", parsed_preset)
            _assert_open_weight_provenance(f"model_preset for {target}", target_preset)
        except ModelCifPackagingError as exc:
            errors.append(str(exc))
            continue

        try:
            structure = parse_pdb_structure(pdb_path)
            ptm = parse_scores_json(score_path, expected_residue_count=len(structure.residues))
        except ModelCifPackagingError as exc:
            errors.append(f"{target}: {exc}")
            continue

        provenance, prov_errors = _merge_provenance(
            target=target,
            fasta_rec=fasta_map.get(target),
            manifest_rec=manifest_map.get(target),
            manifest_meta=manifest_meta,
            uniprot_release_override=uniprot_release,
            pdb_sequence=structure.combined_sequence,
        )
        if prov_errors:
            errors.extend(prov_errors)
            continue

        plddt = PlddtSummary(
            residue_count=len(structure.residues),
            mean_plddt=structure.plddt_mean,
            pct_ge_90=structure.pct_ge_90,
            pct_ge_70=structure.pct_ge_70,
            pct_lt_50=structure.pct_lt_50,
            ptm=ptm,
        )

        qa_flags: list[str] = []
        if not is_relaxed:
            qa_flags.append("unrelaxed_only")
        if plddt.mean_plddt < 70.0:
            qa_flags.append("low_mean_plddt")
        if plddt.pct_lt_50 > 30.0:
            qa_flags.append("high_disorder")

        entry_id = f"CANIDFOLD_{_sanitize_identifier(target).upper()}"
        cif_filename = f"{_sanitize_identifier(target)}.cif"
        source_pdb_sha256 = _sha256_file(pdb_path)
        source_scores_sha256 = _sha256_file(score_path)

        try:
            cif_text = render_modelcif(
                entry_id=entry_id,
                structure=structure,
                provenance=provenance,
                plddt=plddt,
                software_name=DEFAULT_SOFTWARE_NAME,
                software_version=resolved_version,
                software_commit=resolved_commit,
                model_preset=target_preset,
                is_relaxed=is_relaxed,
                source_pdb_filename=pdb_path.name,
                source_pdb_sha256=source_pdb_sha256,
                source_scores_filename=score_path.name,
                source_scores_sha256=source_scores_sha256,
                packaged_at=timestamp,
            )
            validate_modelcif(
                cif_text,
                expected_accession=target,
                expected_atom_count=len(structure.atoms),
                expected_residue_count=plddt.residue_count,
                expected_plddt=plddt,
                expected_taxon_id=provenance.taxon_id,
                expected_crc64=provenance.sequence_crc64,
            )
        except ModelCifPackagingError as exc:
            errors.append(f"{target}: {exc}")
            continue

        cif_bytes_data = cif_text.encode("utf-8")
        cif_sha256 = hashlib.sha256(cif_bytes_data).hexdigest()
        observed_presets.add(target_preset)
        staged.append(
            (
                cif_filename,
                cif_text,
                ModelCifTargetRecord(
                    target=target,
                    entry_id=entry_id,
                    cif_filename=cif_filename,
                    cif_sha256=cif_sha256,
                    cif_bytes=len(cif_bytes_data),
                    source_pdb_filename=pdb_path.name,
                    source_pdb_sha256=source_pdb_sha256,
                    source_scores_filename=score_path.name,
                    source_scores_sha256=source_scores_sha256,
                    is_relaxed=is_relaxed,
                    atom_count=len(structure.atoms),
                    model_preset=target_preset,
                    model_index=model_index,
                    seed=seed,
                    plddt=plddt,
                    provenance=provenance,
                    qa_flags=qa_flags,
                    validated=True,
                ),
            )
        )

    if errors:
        raise ModelCifPackagingError(
            f"ModelCIF packaging failed with {len(errors)} error(s):\n- "
            + "\n- ".join(errors)
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    target_records: list[ModelCifTargetRecord] = []
    checksums: dict[str, str] = {}
    for cif_filename, cif_text, record in staged:
        cif_path = out_dir / cif_filename
        _atomic_write_text(cif_path, cif_text)
        disk_sha256 = _sha256_file(cif_path)
        disk_bytes = cif_path.stat().st_size
        finalized = record.model_copy(
            update={"cif_sha256": disk_sha256, "cif_bytes": disk_bytes}
        )
        target_records.append(finalized)
        checksums[cif_filename] = disk_sha256

    manifest_preset: str | None
    if model_preset:
        manifest_preset = model_preset
    elif len(observed_presets) == 1:
        manifest_preset = next(iter(observed_presets))
    else:
        manifest_preset = cfg_model_type

    manifest = ModelCifManifest(
        packaged_at=timestamp,
        tool_version=DEFAULT_TOOL_VERSION,
        license=OPEN_DATA_LICENSE,
        software_name=DEFAULT_SOFTWARE_NAME,
        software_version=resolved_version,
        software_commit=resolved_commit,
        model_preset=manifest_preset,
        run_dir_name=run_dir.name or str(run_dir),
        target_count=len(target_records),
        checksums=checksums,
        targets=target_records,
    )
    manifest_path_out = out_dir / MODELCIF_MANIFEST_FILENAME
    _atomic_write_text(manifest_path_out, manifest.model_dump_json(indent=2) + "\n")
    return manifest, manifest_path_out
