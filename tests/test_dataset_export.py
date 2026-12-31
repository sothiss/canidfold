"""Deterministic offline unit and CLI tests for `export-kaggle` and `export-hf`."""

from __future__ import annotations

import hashlib
import tempfile
from collections.abc import Iterator
from datetime import UTC, date, datetime
from pathlib import Path

import pytest
from pydantic import ValidationError
from typer.testing import CliRunner

from canidfold.cli import app, write_annotations, write_manifest
from canidfold.dataset_export import (
    BUNDLE_MANIFEST_FILENAME,
    DATASET_METADATA_FILENAME,
    HF_CARD_FILENAME,
    DatasetBundleManifest,
    DatasetExportError,
    KaggleDatasetMetadata,
    _derive_hf_config_name,
    export_hf_bundle,
    export_kaggle_bundle,
)
from canidfold.models import (
    AnnotationRunMetadata,
    AuditRunMetadata,
    CanidProteinAudit,
    CohortEntry,
    CohortManifest,
    CohortSelectionCriteria,
    ComputeTier,
    FoldseekHit,
    GapReason,
    ModelCifManifest,
    ModelCifTargetRecord,
    PlddtSummary,
    StructureAnnotation,
    UniProtTargetProvenance,
)

runner = CliRunner()


@pytest.fixture
def work_dir() -> Iterator[Path]:
    with tempfile.TemporaryDirectory(
        prefix="canidfold_export_test_",
        ignore_cleanup_errors=True,
    ) as tmp:
        yield Path(tmp)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _create_mock_workspace(
    work_dir: Path,
    *,
    license_name: str = "CC-BY-4.0",
    omit_file: str | None = None,
) -> tuple[Path, Path, Path, Path]:
    repo_root = work_dir / "repo"
    manifests_dir = repo_root / "data" / "manifests"
    fasta_dir = repo_root / "data" / "fasta"
    modelcif_dir = repo_root / "data" / "modelcif"
    batch_dir = modelcif_dir / "smoke_20261230"
    for d in (manifests_dir, fasta_dir, batch_dir):
        d.mkdir(parents=True, exist_ok=True)

    root_contents = {
        "LICENSE": "MIT License\n",
        "DATA_LICENSE": "Creative Commons Attribution 4.0 International\n",
        "CITATION.cff": (
            "cff-version: 1.2.0\n"
            "authors:\n"
            '  - family-names: "Severi Goncalves"\n'
            '    given-names: "Alice"\n'
            '    orcid: "https://orcid.org/0009-0003-0048-8982"\n'
        ),
    }
    for name, content in root_contents.items():
        if name != omit_file:
            (repo_root / name).write_text(content, encoding="utf-8")

    rec = CanidProteinAudit(
        accession="P49823",
        uniprot_id="ODPA_CANLF",
        reviewed=True,
        protein_name="PDHA1",
        gene_name="PDHA1",
        organism_name="Canis lupus familiaris",
        taxon_id=9615,
        proteome_ids=["UP000805418"],
        has_uniprot_afdb_xref=False,
        is_fragment=False,
        sequence="M" + "A" * 19,
        sequence_length=20,
        sequence_version=2,
        sequence_crc64="F2DEC6B9D5370AC3",
        last_sequence_update_date=date(2026, 1, 28),
        afdb_http_status=404,
        afdb_exists=False,
        afdb_sequence_matches=None,
        non_standard_residues=[],
        gap_reason=GapReason.MISSING_IN_AFDB,
        compute_tier=ComputeTier.LOCAL_RTX_3060,
        audited_at=datetime(2026, 12, 30, 18, 53, tzinfo=UTC),
    )
    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 30, 18, 53, tzinfo=UTC),
        uniprot_release="2026_04",
        uniprot_total_results=1,
        exported_count=1,
        query="(taxonomy_id:9608) AND NOT (database:alphafolddb)",
        taxon_id=9608,
    )
    write_manifest([rec], meta, manifests_dir, "canidfold_taxon9608_UP000805418_20261230T185829Z")
    (manifests_dir / "leftover.tmp").write_text("temp", encoding="utf-8")

    fasta_path = fasta_dir / "pilot.fasta"
    fasta_path.write_text(">P49823|9615|2|F2DEC6B9D5370AC3\n" + "M" + "A" * 19 + "\n", "utf-8")
    cohort = CohortManifest(
        created_at=datetime(2026, 12, 30, 22, 0, tzinfo=UTC),
        criteria=CohortSelectionCriteria(target_count=1, min_len=20, max_len=850),
        input_manifests=["canidfold_taxon9608_UP000805418_20261230T185829Z.parquet"],
        funnel={"total_loaded": 1, "selected_count": 1},
        selected_count=1,
        fasta_filename=fasta_path.name,
        fasta_sha256=_sha256_file(fasta_path),
        entries=[
            CohortEntry(
                accession="P49823",
                gene_name="PDHA1",
                protein_name="PDHA1",
                organism_name="Canis lupus familiaris",
                taxon_id=9615,
                reviewed=True,
                sequence_length=20,
                sequence_version=2,
                sequence_crc64="F2DEC6B9D5370AC3",
                last_sequence_update_date=date(2026, 1, 28),
                gap_reason=GapReason.MISSING_IN_AFDB,
                compute_tier=ComputeTier.LOCAL_RTX_3060,
                length_bucket="16-199",
                fasta_header="P49823|9615|2|F2DEC6B9D5370AC3",
                source_manifest="canidfold_taxon9608_UP000805418_20261230T185829Z.parquet",
            )
        ],
    )
    (manifests_dir / "pilot.cohort.json").write_text(cohort.model_dump_json(indent=2), "utf-8")

    cif_path = batch_dir / "P49823.cif"
    cif_path.write_text("data_CANIDFOLD_P49823\n_entry.id CANIDFOLD_P49823\n", encoding="utf-8")
    cif_sha = _sha256_file(cif_path)
    (batch_dir / "P49823_raw.pdb").write_text("END\n", encoding="utf-8")
    (batch_dir / "scratch.tmp").write_text("tmp\n", encoding="utf-8")

    mcif_manifest = ModelCifManifest(
        packaged_at=datetime(2026, 12, 30, 21, 0, tzinfo=UTC),
        license=license_name,
        software_version="1.6.3",
        software_commit="1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9",
        model_preset="alphafold2_ptm",
        run_dir_name="smoke_20261230",
        target_count=1,
        checksums={"P49823.cif": cif_sha},
        targets=[
            ModelCifTargetRecord(
                target="P49823",
                entry_id="CANIDFOLD_P49823",
                cif_filename="P49823.cif",
                cif_sha256=cif_sha,
                cif_bytes=cif_path.stat().st_size,
                source_pdb_filename="P49823_relaxed_rank_001_alphafold2_ptm_model_2.pdb",
                source_pdb_sha256="b" * 64,
                source_scores_filename="P49823_scores_rank_001_alphafold2_ptm_model_2.json",
                source_scores_sha256="c" * 64,
                is_relaxed=True,
                atom_count=10,
                model_preset="alphafold2_ptm",
                plddt=PlddtSummary(
                    residue_count=20,
                    mean_plddt=94.17,
                    pct_ge_90=90.0,
                    pct_ge_70=95.0,
                    pct_lt_50=0.0,
                    ptm=0.9,
                ),
                provenance=UniProtTargetProvenance(accession="P49823", taxon_id=9615),
            )
        ],
    )
    (batch_dir / "modelcif_manifest.json").write_text(
        mcif_manifest.model_dump_json(indent=2) + "\n",
        encoding="utf-8",
    )
    return repo_root, manifests_dir, modelcif_dir, fasta_dir


def test_derive_hf_config_name() -> None:
    assert (
        _derive_hf_config_name("canidfold_taxon9608_UP000805418_20261230T185829Z.parquet")
        == "up000805418_audit"
    )
    assert (
        _derive_hf_config_name("canidfold_drift_taxon9608_UP000805418_20261231T012924Z.parquet")
        == "up000805418_drift"
    )
    assert _derive_hf_config_name("canidfold_taxon9608_20261230T185322Z.parquet") == (
        "taxon9608_audit"
    )
    assert _derive_hf_config_name("custom-table.parquet") == "custom_table"


def test_cli_export_kaggle_and_hf_parity_and_idempotency(work_dir: Path) -> None:
    repo_root, manifests_dir, modelcif_dir, fasta_dir = _create_mock_workspace(work_dir)
    kaggle_out = work_dir / "dist" / "kaggle-export"
    hf_out = work_dir / "dist" / "hf-export"

    shared_args = [
        "--owner",
        "Sothiss",
        "--repo-root",
        str(repo_root),
        "--manifests-dir",
        str(manifests_dir),
        "--modelcif-dir",
        str(modelcif_dir),
        "--fasta-dir",
        str(fasta_dir),
    ]
    res_k = runner.invoke(app, ["export-kaggle", "--out-dir", str(kaggle_out), *shared_args])
    assert res_k.exit_code == 0, res_k.output
    assert "kaggle datasets create" in res_k.output

    res_h = runner.invoke(app, ["export-hf", "--out-dir", str(hf_out), *shared_args])
    assert res_h.exit_code == 0, res_h.output
    assert "hf upload Sothiss/canidfold" in res_h.output

    # Verify Kaggle metadata
    k_meta = KaggleDatasetMetadata.model_validate_json(
        (kaggle_out / DATASET_METADATA_FILENAME).read_text(encoding="utf-8")
    )
    assert k_meta.id == "sothiss/canidfold-canidae-structures"
    assert len(k_meta.title) <= 50
    assert 20 <= len(k_meta.subtitle) <= 80
    assert k_meta.licenses[0].name == "CC-BY-4.0"
    assert "https://orcid.org/0009-0003-0048-8982" in k_meta.description
    assert "2026_04" in k_meta.description
    assert "smoke_20261230" in k_meta.description

    # Verify HF Dataset Card YAML frontmatter & body
    readme = (hf_out / HF_CARD_FILENAME).read_text(encoding="utf-8")
    assert readme.startswith("---\n")
    assert "license: cc-by-4.0" in readme
    assert "pretty_name:" in readme
    assert "  - modelcif" in readme
    assert "  - config_name: up000805418_audit" in readme
    assert "      - split: train" in readme
    assert (
        'path: "manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.parquet"' in readme
    )
    assert "https://orcid.org/0009-0003-0048-8982" in readme
    assert 'load_dataset("Sothiss/canidfold", "up000805418_audit")' in readme

    # Verify bundle manifests and checksums
    k_bundle = DatasetBundleManifest.model_validate_json(
        (kaggle_out / BUNDLE_MANIFEST_FILENAME).read_text(encoding="utf-8")
    )
    h_bundle = DatasetBundleManifest.model_validate_json(
        (hf_out / BUNDLE_MANIFEST_FILENAME).read_text(encoding="utf-8")
    )
    assert k_bundle.platform == "kaggle"
    assert h_bundle.platform == "huggingface"
    assert k_bundle.parquet_count == h_bundle.parquet_count == 1
    assert k_bundle.modelcif_target_count == h_bundle.modelcif_target_count == 1

    for out_dir, bundle in ((kaggle_out, k_bundle), (hf_out, h_bundle)):
        paths = {item.path for item in bundle.files}
        assert "LICENSE" in paths
        assert "DATA_LICENSE" in paths
        assert "CITATION.cff" in paths
        assert "manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.parquet" in paths
        assert "manifests/pilot.cohort.json" in paths
        assert "fasta/pilot.fasta" in paths
        assert "modelcif/smoke_20261230/P49823.cif" in paths
        assert "modelcif/smoke_20261230/modelcif_manifest.json" in paths
        assert not any(
            p.endswith(".pdb") or p.endswith(".tmp") or p.endswith(".jsonl") for p in paths
        )
        for item in bundle.files:
            file_path = out_dir / item.path
            assert file_path.is_file()
            assert file_path.stat().st_size == item.bytes
            assert _sha256_file(file_path) == item.sha256

    # Shared scientific files must have identical SHA-256 across both mirrors
    k_shared = {
        item.path: item.sha256
        for item in k_bundle.files
        if item.path != DATASET_METADATA_FILENAME
    }
    h_shared = {
        item.path: item.sha256 for item in h_bundle.files if item.path != HF_CARD_FILENAME
    }
    assert k_shared == h_shared

    # Idempotent re-runs succeed without --force
    assert (
        runner.invoke(app, ["export-kaggle", "--out-dir", str(kaggle_out), *shared_args]).exit_code
        == 0
    )
    assert (
        runner.invoke(app, ["export-hf", "--out-dir", str(hf_out), *shared_args]).exit_code == 0
    )


def test_export_hard_fails_on_bad_cif_checksum_license_and_missing_notice(work_dir: Path) -> None:
    repo_root, manifests_dir, modelcif_dir, fasta_dir = _create_mock_workspace(work_dir)
    (modelcif_dir / "smoke_20261230" / "P49823.cif").write_text("CORRUPTED\n", encoding="utf-8")

    for fn, out_name in (
        (export_kaggle_bundle, "k_bad"),
        (export_hf_bundle, "h_bad"),
    ):
        out_dir = work_dir / out_name
        with pytest.raises(DatasetExportError, match="SHA-256 mismatch"):
            fn(
                owner="sothiss",
                out_dir=out_dir,
                repo_root=repo_root,
                manifests_dir=manifests_dir,
                modelcif_dir=modelcif_dir,
                fasta_dir=fasta_dir,
            )
        assert not out_dir.exists()

    w2 = work_dir / "bad_lic"
    r2, m2, c2, f2 = _create_mock_workspace(w2, license_name="CC-BY-NC-4.0")
    with pytest.raises(DatasetExportError, match="ADR-001"):
        export_hf_bundle(
            owner="sothiss",
            out_dir=w2 / "out",
            repo_root=r2,
            manifests_dir=m2,
            modelcif_dir=c2,
            fasta_dir=f2,
        )

    w3 = work_dir / "missing_lic"
    r3, m3, c3, f3 = _create_mock_workspace(w3, omit_file="DATA_LICENSE")
    with pytest.raises(FileNotFoundError, match="DATA_LICENSE"):
        export_kaggle_bundle(
            owner="sothiss",
            out_dir=w3 / "out",
            repo_root=r3,
            manifests_dir=m3,
            modelcif_dir=c3,
            fasta_dir=f3,
        )


def test_export_hard_fails_on_hygiene_leak_and_occupied_dir(work_dir: Path) -> None:
    repo_root, manifests_dir, modelcif_dir, fasta_dir = _create_mock_workspace(work_dir)
    occupied = work_dir / "occupied"
    occupied.mkdir()
    (occupied / "notes.txt").write_text("keep me", encoding="utf-8")
    with pytest.raises(DatasetExportError, match="--force"):
        export_hf_bundle(
            owner="sothiss",
            out_dir=occupied,
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )

    (fasta_dir / "leak.fasta").write_text(
        ">P99999 C:\\Users\\alice\\secret.fasta\nMAAA\n",
        encoding="utf-8",
    )
    out_leak = work_dir / "out_leak"
    with pytest.raises(DatasetExportError, match="Hygiene scan failed"):
        export_hf_bundle(
            owner="sothiss",
            out_dir=out_leak,
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )
    assert not out_leak.exists()


def test_export_hard_fails_on_invalid_ids_and_missing_batch(work_dir: Path) -> None:
    repo_root, manifests_dir, modelcif_dir, fasta_dir = _create_mock_workspace(work_dir)
    with pytest.raises(DatasetExportError, match="Invalid Kaggle owner"):
        export_kaggle_bundle(
            owner="<your-username>",
            out_dir=work_dir / "o1",
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )
    with pytest.raises(DatasetExportError, match="Invalid Hugging Face owner"):
        export_hf_bundle(
            owner="bad/owner",
            out_dir=work_dir / "o2",
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )
    with pytest.raises(ValidationError):
        export_kaggle_bundle(
            owner="sothiss",
            title="A" * 51,
            out_dir=work_dir / "o3",
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )
    with pytest.raises(FileNotFoundError, match="does_not_exist"):
        export_hf_bundle(
            owner="sothiss",
            batches=["does_not_exist"],
            out_dir=work_dir / "o4",
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
        )


def test_export_includes_annotations_parquet_and_metadata(work_dir: Path) -> None:
    repo_root, manifests_dir, modelcif_dir, fasta_dir = _create_mock_workspace(work_dir)
    annotations_dir = repo_root / "data" / "annotations"
    ann = StructureAnnotation(
        target="P49823",
        accession="P49823",
        organism_name="Canis lupus familiaris",
        taxon_id=9615,
        gene_name="PDHA1",
        cif_filename="P49823.cif",
        cif_sha256="a" * 64,
        mean_plddt=94.17,
        databases=["pdb100", "afdb_swissprot"],
        queried_at=datetime(2026, 12, 31, 15, 0, tzinfo=UTC),
        hit_count=1,
        top_hit_database="afdb_swissprot",
        top_hit_target="AF-P35486-F1-model_v6",
        top_hit_prob=1.0,
        top_hit_evalue=8.8e-76,
        top_hit_q_cov=1.0,
        hits=[
            FoldseekHit(
                database="afdb_swissprot",
                rank=1,
                target="AF-P35486-F1-model_v6",
                prob=1.0,
                evalue=8.8e-76,
                q_cov=1.0,
                is_high_confidence=True,
            )
        ],
    )
    ann_meta = AnnotationRunMetadata(
        annotated_at=datetime(2026, 12, 31, 15, 0, tzinfo=UTC),
        databases=["pdb100", "afdb_swissprot"],
        top_k=5,
        input_count=1,
        annotated_count=1,
        error_count=0,
    )
    write_annotations([ann], ann_meta, annotations_dir, "v0.2.0_foldseek")

    kaggle_out = work_dir / "kaggle_out"
    _, k_bundle = export_kaggle_bundle(
        owner="sothiss",
        out_dir=kaggle_out,
        repo_root=repo_root,
        manifests_dir=manifests_dir,
        modelcif_dir=modelcif_dir,
        fasta_dir=fasta_dir,
        annotations_dir=annotations_dir,
    )
    assert k_bundle.annotation_parquet_count == 1
    assert (kaggle_out / "annotations" / "v0.2.0_foldseek.parquet").is_file()
    assert (kaggle_out / "annotations" / "v0.2.0_foldseek.meta.json").is_file()
    assert not (kaggle_out / "annotations" / "v0.2.0_foldseek.jsonl").exists()

    hf_out = work_dir / "hf_out"
    card_meta, hf_bundle = export_hf_bundle(
        owner="sothiss",
        out_dir=hf_out,
        repo_root=repo_root,
        manifests_dir=manifests_dir,
        modelcif_dir=modelcif_dir,
        fasta_dir=fasta_dir,
    )
    assert hf_bundle.annotation_parquet_count == 1
    assert (hf_out / "annotations" / "v0.2.0_foldseek.parquet").is_file()
    cfg_names = {cfg.config_name: cfg.data_files for cfg in card_meta.configs}
    assert "annotations_v0_2_0_foldseek" in cfg_names
    assert cfg_names["annotations_v0_2_0_foldseek"] == ["annotations/v0.2.0_foldseek.parquet"]
    readme_text = (hf_out / HF_CARD_FILENAME).read_text(encoding="utf-8")
    assert "annotations_v0_2_0_foldseek" in readme_text
