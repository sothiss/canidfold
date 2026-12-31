"""Deterministic offline tests for Phase 4 ModelCIF packaging.

Uses temporary fixtures only (no external network requests). Temp directories are
created with ``tempfile.TemporaryDirectory`` to avoid Windows ``.pytest_cache\\tmp``
ACL teardown issues.
"""

from __future__ import annotations

import hashlib
import json
import tempfile
from collections.abc import Iterator
from datetime import UTC, date, datetime
from pathlib import Path

import pytest
from typer.testing import CliRunner

from canidfold.cli import app, write_manifest
from canidfold.modelcif_packager import (
    MODELCIF_MANIFEST_FILENAME,
    ModelCifPackagingError,
    package_run_to_modelcif,
    parse_cif_block,
    validate_modelcif,
)
from canidfold.models import (
    AuditRunMetadata,
    CanidProteinAudit,
    ComputeTier,
    GapReason,
    ModelCifManifest,
    PlddtSummary,
)

runner = CliRunner()

AA1_TO_AA3 = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "F": "PHE",
    "G": "GLY",
    "H": "HIS",
    "I": "ILE",
    "K": "LYS",
    "L": "LEU",
    "M": "MET",
    "N": "ASN",
    "P": "PRO",
    "Q": "GLN",
    "R": "ARG",
    "S": "SER",
    "T": "THR",
    "V": "VAL",
    "W": "TRP",
    "Y": "TYR",
}


def _build_mock_pdb(sequence: str, plddts: list[float], chain: str = "A") -> str:
    """Build a minimal deterministic PDB with N, CA, C atoms per residue."""
    assert len(sequence) == len(plddts)
    lines: list[str] = []
    serial = 1
    for res_idx, (aa, bfac) in enumerate(zip(sequence, plddts, strict=True), start=1):
        comp = AA1_TO_AA3[aa]
        base_x = res_idx * 3.8
        for atom_name, dx, dy, dz, elem in (
            ("N", -0.5, 0.0, 0.0, "N"),
            ("CA", 0.0, 0.0, 0.0, "C"),
            ("C", 0.5, 0.2, 0.1, "C"),
        ):
            lines.append(
                f"ATOM  {serial:5d}  {atom_name:<3s} {comp:>3s} {chain}{res_idx:4d}    "
                f"{base_x + dx:8.3f}{dy:8.3f}{dz:8.3f}{1.00:6.2f}{bfac:6.2f}          {elem:>2s}"
            )
            serial += 1
    lines.append("END")
    return "\n".join(lines) + "\n"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _make_audit_record(
    accession: str,
    sequence: str,
    *,
    uniprot_id: str,
    gene_name: str,
    protein_name: str,
    organism_name: str = "Canis lupus familiaris",
    taxon_id: int = 9615,
    sequence_version: int = 2,
    crc64: str = "F2DEC6B9D5370AC3",
    last_update: date = date(2024, 10, 2),
) -> CanidProteinAudit:
    return CanidProteinAudit(
        accession=accession,
        uniprot_id=uniprot_id,
        reviewed=True,
        protein_name=protein_name,
        gene_name=gene_name,
        organism_name=organism_name,
        taxon_id=taxon_id,
        proteome_ids=["UP000805418"],
        has_uniprot_afdb_xref=False,
        is_fragment=False,
        sequence=sequence,
        sequence_length=len(sequence),
        sequence_version=sequence_version,
        sequence_crc64=crc64,
        last_sequence_update_date=last_update,
        afdb_http_status=404,
        afdb_exists=False,
        afdb_sequence_matches=None,
        non_standard_residues=[],
        gap_reason=GapReason.MISSING_IN_AFDB,
        compute_tier=ComputeTier.LOCAL_RTX_3060,
        audited_at=datetime(2026, 12, 30, 18, 53, 22, tzinfo=UTC),
    )


def _write_run_target(
    run_dir: Path,
    stem: str,
    sequence: str,
    plddts: list[float],
    *,
    preset: str = "alphafold2_ptm",
    model_index: int = 2,
    seed: int = 0,
    relaxed: bool = True,
    ptm: float | None = 0.9012,
    write_pdb: bool = True,
    write_scores: bool = True,
    rank: str = "001",
    score_plddts: list[float] | None = None,
) -> tuple[Path, Path]:
    run_dir.mkdir(parents=True, exist_ok=True)
    kind = "relaxed" if relaxed else "unrelaxed"
    pdb_path = (
        run_dir / f"{stem}_{kind}_rank_{rank}_{preset}_model_{model_index}_seed_{seed:03d}.pdb"
    )
    scores_path = (
        run_dir / f"{stem}_scores_rank_{rank}_{preset}_model_{model_index}_seed_{seed:03d}.json"
    )
    if write_pdb:
        pdb_path.write_text(_build_mock_pdb(sequence, plddts), encoding="utf-8")
    if write_scores:
        payload: dict[str, object] = {
            "plddt": plddts if score_plddts is None else score_plddts,
        }
        if ptm is not None:
            payload["ptm"] = ptm
        scores_path.write_text(json.dumps(payload), encoding="utf-8")
    return pdb_path, scores_path


def _write_provenance_fixtures(
    work_dir: Path,
) -> tuple[Path, Path, Path, Path, dict[str, str], dict[str, list[float]]]:
    seqs = {
        "P49823": "MRKMLAAVSR",  # 10 aa
        "P54835": "MAATTLLRAT",  # 10 aa
    }
    # Known buckets:
    # P49823: 5x95.0, 2x80.0, 1x60.0, 2x40.0 -> mean 77.50, >=90: 50.0, >=70: 70.0, <50: 20.0
    # P54835: 8x92.0, 1x75.0, 1x45.0 -> mean 85.60, >=90: 80.0, >=70: 90.0, <50: 10.0
    plddts = {
        "P49823": [95.0, 95.0, 95.0, 95.0, 95.0, 80.0, 80.0, 60.0, 40.0, 40.0],
        "P54835": [92.0, 92.0, 92.0, 92.0, 92.0, 92.0, 92.0, 92.0, 75.0, 45.0],
    }

    run_dir = work_dir / "smoke_run"
    _write_run_target(
        run_dir,
        "P49823",
        seqs["P49823"],
        plddts["P49823"],
        preset="alphafold2_ptm",
        model_index=2,
        ptm=0.9001,
    )
    _write_run_target(
        run_dir,
        "P54835",
        seqs["P54835"],
        plddts["P54835"],
        preset="alphafold2_ptm",
        model_index=3,
        ptm=0.7902,
    )
    (run_dir / "config.json").write_text(
        json.dumps(
            {
                "version": "1.6.3",
                "commit": "1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9",
                "model_type": "alphafold2_ptm",
            }
        ),
        encoding="utf-8",
    )

    fasta_path = work_dir / "pilot.fasta"
    fasta_path.write_text(
        f">P49823|9615|2|F2DEC6B9D5370AC3\n{seqs['P49823']}\n"
        f">P54835|9615|2|75A26E015DF22181\n{seqs['P54835']}\n",
        encoding="utf-8",
    )

    records = [
        _make_audit_record(
            "P49823",
            seqs["P49823"],
            uniprot_id="ODPA_CANLF",
            gene_name="PDHA1",
            protein_name="Pyruvate dehydrogenase E1 component subunit alpha",
            crc64="F2DEC6B9D5370AC3",
            last_update=date(2024, 10, 2),
        ),
        _make_audit_record(
            "P54835",
            seqs["P54835"],
            uniprot_id="EFTU_CANLF",
            gene_name="TUFM",
            protein_name="Elongation factor Tu, mitochondrial",
            crc64="75A26E015DF22181",
            last_update=date(2024, 11, 27),
        ),
        # Extra un-folded entry in manifest must NOT cause a missing-target error
        _make_audit_record(
            "A0ABM4Y7F2",
            "M" * 20,
            uniprot_id="A0ABM4Y7F2_CANLF",
            gene_name="EXTRA",
            protein_name="Unfolded manifest entry",
            crc64="2222222222222222",
        ),
    ]
    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 30, 18, 53, 22, tzinfo=UTC),
        uniprot_release="2026_04",
        uniprot_total_results=3,
        exported_count=3,
        query="(taxonomy_id:9608) AND NOT (database:alphafolddb)",
        taxon_id=9608,
    )
    jsonl_path, parquet_path, _ = write_manifest(records, meta, work_dir / "manifests", "audit")
    return run_dir, fasta_path, jsonl_path, parquet_path, seqs, plddts


@pytest.fixture
def work_dir() -> Iterator[Path]:
    with tempfile.TemporaryDirectory(
        prefix="canidfold_modelcif_test_",
        ignore_cleanup_errors=True,
    ) as tmp:
        yield Path(tmp)


def test_cli_package_modelcif_with_parquet_and_fasta(work_dir: Path) -> None:
    run_dir, fasta_path, _, parquet_path, seqs, plddts = _write_provenance_fixtures(work_dir)
    out_dir = work_dir / "modelcif_out"

    res = runner.invoke(
        app,
        [
            "package-modelcif",
            "--run-dir",
            str(run_dir),
            "--out-dir",
            str(out_dir),
            "--manifest",
            str(parquet_path),
            "--fasta",
            str(fasta_path),
        ],
    )
    assert res.exit_code == 0, res.output
    assert list(out_dir.glob("*.tmp")) == []

    manifest_path = out_dir / MODELCIF_MANIFEST_FILENAME
    assert manifest_path.is_file()
    manifest = ModelCifManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))

    assert manifest.license == "CC-BY-4.0"
    assert manifest.software_name == "LocalColabFold"
    assert manifest.software_version == "1.6.3"
    assert manifest.software_commit == "1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9"
    assert manifest.model_preset == "alphafold2_ptm"
    assert manifest.target_count == 2
    assert set(manifest.checksums.keys()) == {"P49823.cif", "P54835.cif"}

    by_target = {t.target: t for t in manifest.targets}
    p49823 = by_target["P49823"]
    assert p49823.is_relaxed is True
    assert p49823.model_index == 2
    assert p49823.seed == 0
    assert p49823.atom_count == 30
    assert p49823.plddt.mean_plddt == 77.5
    assert p49823.plddt.pct_ge_90 == 50.0
    assert p49823.plddt.pct_ge_70 == 70.0
    assert p49823.plddt.pct_lt_50 == 20.0
    assert p49823.plddt.ptm == 0.9001
    assert p49823.provenance.uniprot_id == "ODPA_CANLF"
    assert p49823.provenance.gene_name == "PDHA1"
    assert p49823.provenance.organism_name == "Canis lupus familiaris"
    assert p49823.provenance.taxon_id == 9615
    assert p49823.provenance.sequence_version == 2
    assert p49823.provenance.sequence_crc64 == "F2DEC6B9D5370AC3"
    assert p49823.provenance.last_sequence_update_date == date(2024, 10, 2)
    assert p49823.provenance.uniprot_release == "2026_04"

    for rec in manifest.targets:
        cif_path = out_dir / rec.cif_filename
        assert cif_path.is_file()
        assert rec.cif_sha256 == _sha256_file(cif_path)
        assert manifest.checksums[rec.cif_filename] == rec.cif_sha256

        cif_text = cif_path.read_text(encoding="utf-8")
        block = validate_modelcif(
            cif_text,
            expected_accession=rec.target,
            expected_atom_count=rec.atom_count,
            expected_residue_count=len(seqs[rec.target]),
            expected_plddt=rec.plddt,
            expected_taxon_id=9615,
            expected_crc64=rec.provenance.sequence_crc64,
        )
        assert block.items["_ma_target_ref_db_details.db_code"] == rec.provenance.uniprot_id
        assert block.items["_ma_target_ref_db_details.gene_name"] == rec.provenance.gene_name
        assert (
            block.items["_ma_target_ref_db_details.organism_scientific"]
            == "Canis lupus familiaris"
        )
        assert (
            block.items["_ma_target_ref_db_details.seq_db_sequence_version_date"]
            == rec.provenance.last_sequence_update_date.isoformat()
        )
        sw_params = {
            row["_ma_software_parameter.name"]: row["_ma_software_parameter.value"]
            for row in block.loops["_ma_software_parameter"].as_dicts()
        }
        assert sw_params["localcolabfold_version"] == "1.6.3"
        assert sw_params["localcolabfold_commit"] == "1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9"
        assert sw_params["model_preset"] == "alphafold2_ptm"
        assert sw_params["uniprot_release"] == "2026_04"
        assert sw_params["uniprot_sequence_version"] == "2"
        assert sw_params["license"] == "CC-BY-4.0"

    assert len(plddts["P54835"]) == 10


def test_cli_package_modelcif_with_jsonl_manifest(work_dir: Path) -> None:
    run_dir, fasta_path, jsonl_path, _, _, _ = _write_provenance_fixtures(work_dir)
    out_dir = work_dir / "modelcif_jsonl"

    res = runner.invoke(
        app,
        [
            "package-modelcif",
            "--run-dir",
            str(run_dir),
            "--out-dir",
            str(out_dir),
            "--manifest",
            str(jsonl_path),
            "--fasta",
            str(fasta_path),
        ],
    )
    assert res.exit_code == 0, res.output
    manifest = ModelCifManifest.model_validate_json(
        (out_dir / MODELCIF_MANIFEST_FILENAME).read_text(encoding="utf-8")
    )
    assert manifest.target_count == 2
    assert all(t.provenance.uniprot_release == "2026_04" for t in manifest.targets)
    assert all(t.provenance.provenance_sources == ["fasta", "manifest"] for t in manifest.targets)


def test_package_modelcif_run_dir_only_with_log_detection_and_no_ptm(work_dir: Path) -> None:
    run_dir = work_dir / "log_only_run"
    _write_run_target(
        run_dir,
        "P49823",
        "MRKML",
        [95.0, 91.0, 82.0, 65.0, 40.0],
        preset="alphafold2_ptm",
        model_index=1,
        ptm=None,
    )
    (run_dir / "log.txt").write_text(
        "2026-12-30 12:00:00 Running colabfold 1.6.3 (1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9)\n",
        encoding="utf-8",
    )
    out_dir = work_dir / "out"
    manifest, manifest_path = package_run_to_modelcif(run_dir=run_dir, out_dir=out_dir)

    assert manifest_path.is_file()
    assert manifest.software_version == "1.6.3"
    assert manifest.software_commit == "1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9"
    assert manifest.model_preset == "alphafold2_ptm"
    assert manifest.targets[0].plddt.ptm is None
    assert manifest.targets[0].provenance.provenance_sources == []


def test_package_modelcif_fasta_only_and_sanitized_header_stem(work_dir: Path) -> None:
    seq = "MRKML"
    plddts = [92.0, 93.0, 91.0, 90.0, 94.0]
    run_dir = work_dir / "sanitized_run"
    _write_run_target(
        run_dir,
        "P49823_9615_2_F2DEC6B9D5370AC3",
        seq,
        plddts,
        preset="alphafold2_ptm",
        model_index=1,
    )
    fasta_path = work_dir / "only.fasta"
    fasta_path.write_text(f">P49823|9615|2|F2DEC6B9D5370AC3\n{seq}\n", encoding="utf-8")

    manifest, _ = package_run_to_modelcif(
        run_dir=run_dir,
        out_dir=work_dir / "out",
        fasta_path=fasta_path,
    )
    assert manifest.target_count == 1
    rec = manifest.targets[0]
    assert rec.target == "P49823"
    assert rec.cif_filename == "P49823.cif"
    assert rec.provenance.taxon_id == 9615
    assert rec.provenance.sequence_version == 2
    assert rec.provenance.sequence_crc64 == "F2DEC6B9D5370AC3"
    assert rec.provenance.provenance_sources == ["fasta"]


def test_package_modelcif_prefers_relaxed_and_flags_unrelaxed_only(work_dir: Path) -> None:
    seq = "MRKML"
    plddts = [95.0, 95.0, 95.0, 95.0, 95.0]
    run_dir = work_dir / "relax_run"
    # P49823 has both relaxed and unrelaxed -> must prefer relaxed
    _write_run_target(run_dir, "P49823", seq, plddts, relaxed=True, write_scores=True)
    _write_run_target(run_dir, "P49823", seq, plddts, relaxed=False, write_scores=False)
    # P54835 has only unrelaxed -> must flag unrelaxed_only
    _write_run_target(run_dir, "P54835", seq, plddts, relaxed=False, write_scores=True)

    manifest, _ = package_run_to_modelcif(run_dir=run_dir, out_dir=work_dir / "out")
    by_target = {t.target: t for t in manifest.targets}
    assert by_target["P49823"].is_relaxed is True
    assert "unrelaxed_only" not in by_target["P49823"].qa_flags
    assert by_target["P54835"].is_relaxed is False
    assert "unrelaxed_only" in by_target["P54835"].qa_flags


def test_cli_hard_fails_on_missing_rank1_pdb(work_dir: Path) -> None:
    run_dir = work_dir / "missing_pdb_run"
    out_dir = work_dir / "out_missing_pdb"
    _write_run_target(
        run_dir,
        "P49823",
        "MRKML",
        [90.0] * 5,
        write_pdb=False,
        write_scores=True,
    )
    fasta_path = work_dir / "targets.fasta"
    fasta_path.write_text(
        ">P49823|9615|2|AAA\nMRKML\n>P54835|9615|2|BBB\nMRKML\n",
        encoding="utf-8",
    )

    res = runner.invoke(
        app,
        [
            "package-modelcif",
            "--run-dir",
            str(run_dir),
            "--out-dir",
            str(out_dir),
            "--fasta",
            str(fasta_path),
        ],
    )
    assert res.exit_code != 0
    assert "P49823" in res.output
    assert "P54835" in res.output
    assert "missing rank-1 PDB" in res.output
    assert not out_dir.exists() or list(out_dir.iterdir()) == []


def test_cli_hard_fails_on_missing_scores_json(work_dir: Path) -> None:
    run_dir = work_dir / "missing_scores_run"
    out_dir = work_dir / "out_missing_scores"
    _write_run_target(
        run_dir,
        "P49823",
        "MRKML",
        [90.0] * 5,
        write_pdb=True,
        write_scores=False,
    )

    res = runner.invoke(
        app,
        ["package-modelcif", "--run-dir", str(run_dir), "--out-dir", str(out_dir)],
    )
    assert res.exit_code != 0
    assert "P49823" in res.output
    assert "_scores_rank_001_" in res.output
    assert not out_dir.exists() or list(out_dir.iterdir()) == []


def test_cli_hard_fails_when_only_non_rank1_files_exist(work_dir: Path) -> None:
    run_dir = work_dir / "rank2_only"
    out_dir = work_dir / "out_rank2"
    _write_run_target(run_dir, "P49823", "MRKML", [90.0] * 5, relaxed=False, rank="002")

    res = runner.invoke(
        app,
        ["package-modelcif", "--run-dir", str(run_dir), "--out-dir", str(out_dir)],
    )
    assert res.exit_code != 0
    assert "P49823" in res.output
    assert "missing rank-1 PDB" in res.output
    assert not out_dir.exists() or list(out_dir.iterdir()) == []


@pytest.mark.parametrize("bad_model", ["alphafold3", "alphafold_server"])
def test_hard_fails_on_disallowed_closed_model_adr001(work_dir: Path, bad_model: str) -> None:
    run_dir = work_dir / f"closed_{bad_model}"
    _write_run_target(run_dir, "P49823", "MRKML", [90.0] * 5, preset=bad_model)

    with pytest.raises(ModelCifPackagingError, match="ADR-001"):
        package_run_to_modelcif(run_dir=run_dir, out_dir=work_dir / "out")


def test_hard_fails_on_provenance_and_data_mismatches(work_dir: Path) -> None:
    seq = "MRKML"
    plddts = [90.0] * 5

    # 1. FASTA vs manifest crc64 mismatch
    run_dir_1 = work_dir / "mismatch_prov"
    _write_run_target(run_dir_1, "P49823", seq, plddts)
    bad_fasta = work_dir / "bad_crc.fasta"
    bad_fasta.write_text(f">P49823|9615|2|WRONGCRC\n{seq}\n", encoding="utf-8")
    rec = _make_audit_record(
        "P49823",
        seq,
        uniprot_id="ODPA_CANLF",
        gene_name="PDHA1",
        protein_name="PDHA1",
        crc64="F2DEC6B9D5370AC3",
    )
    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 30, 18, 0, tzinfo=UTC),
        uniprot_release="2026_04",
        exported_count=1,
        query="taxonomy_id:9608",
        taxon_id=9608,
    )
    jsonl_path, _, _ = write_manifest([rec], meta, work_dir / "m1", "one")
    with pytest.raises(ModelCifPackagingError, match="sequence_crc64 mismatch"):
        package_run_to_modelcif(
            run_dir=run_dir_1,
            out_dir=work_dir / "o1",
            manifest_path=jsonl_path,
            fasta_path=bad_fasta,
        )

    # 2. PDB sequence vs FASTA sequence mismatch
    seq_fasta = work_dir / "bad_seq.fasta"
    seq_fasta.write_text(">P49823|9615|2|F2DEC6B9D5370AC3\nAAAAK\n", encoding="utf-8")
    with pytest.raises(ModelCifPackagingError, match="PDB sequence"):
        package_run_to_modelcif(
            run_dir=run_dir_1,
            out_dir=work_dir / "o2",
            fasta_path=seq_fasta,
        )

    # 3. Score JSON pLDDT length mismatch
    run_dir_3 = work_dir / "mismatch_plddt"
    _write_run_target(run_dir_3, "P49823", seq, plddts, score_plddts=[90.0, 91.0])
    with pytest.raises(ModelCifPackagingError, match="pLDDT length mismatch"):
        package_run_to_modelcif(run_dir=run_dir_3, out_dir=work_dir / "o3")

    # 4. Malformed FASTA provenance header
    malformed_fasta = work_dir / "malformed.fasta"
    malformed_fasta.write_text(f">P49823|bad_taxon|2|CRC\n{seq}\n", encoding="utf-8")
    with pytest.raises(ModelCifPackagingError, match="Malformed FASTA provenance header"):
        package_run_to_modelcif(
            run_dir=run_dir_1,
            out_dir=work_dir / "o4",
            fasta_path=malformed_fasta,
        )


def test_validate_modelcif_negative_cases(work_dir: Path) -> None:
    run_dir = work_dir / "neg_run"
    _write_run_target(run_dir, "P49823", "MRKML", [90.0] * 5, ptm=0.85)
    out_dir = work_dir / "neg_out"
    manifest, _ = package_run_to_modelcif(run_dir=run_dir, out_dir=out_dir)
    cif_text = (out_dir / "P49823.cif").read_text(encoding="utf-8")
    plddt = PlddtSummary.model_validate(manifest.targets[0].plddt.model_dump())

    # 1. Missing required category
    stripped = cif_text.replace("_ma_model_list.", "_removed_cat.")
    with pytest.raises(ModelCifPackagingError, match="missing required categories"):
        validate_modelcif(
            stripped,
            expected_accession="P49823",
            expected_atom_count=15,
            expected_residue_count=5,
            expected_plddt=plddt,
        )

    # 2. Ragged loop row count
    ragged = "data_BAD\nloop_\n_a.x\n_a.y\n1 2 3\n"
    with pytest.raises(ModelCifPackagingError, match="ragged 'loop_'"):
        parse_cif_block(ragged)

    # 3. Mismatched atom count
    with pytest.raises(ModelCifPackagingError, match="_atom_site row count mismatch"):
        validate_modelcif(
            cif_text,
            expected_accession="P49823",
            expected_atom_count=99,
            expected_residue_count=5,
            expected_plddt=plddt,
        )
