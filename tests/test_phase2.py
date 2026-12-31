"""Deterministic offline unit and CLI tests for Phase 2 (`check-drift`, `select-cohort`)."""

from __future__ import annotations

import hashlib
import tempfile
from collections.abc import Iterator
from datetime import UTC, date, datetime
from pathlib import Path
from typing import Any

import httpx
import pytest
import respx
from typer.testing import CliRunner

from canidfold.afdb import AFDB_PREDICTION_URL
from canidfold.cli import app, load_manifest, write_manifest
from canidfold.cohort import (
    CohortSelectionError,
    assign_length_bucket,
    is_loc_gene,
    is_uncharacterized_name,
    select_pilot_cohort,
)
from canidfold.models import (
    AuditRunMetadata,
    CanidProteinAudit,
    CohortManifest,
    CohortSelectionCriteria,
    ComputeTier,
    GapReason,
    ModelCifManifest,
    ModelCifTargetRecord,
    PlddtSummary,
    UniProtTargetProvenance,
)
from canidfold.uniprot import UNIPROT_SEARCH_URL, build_uniprot_query

runner = CliRunner()


@pytest.fixture
def work_dir() -> Iterator[Path]:
    with tempfile.TemporaryDirectory(
        prefix="canidfold_phase2_test_",
        ignore_cleanup_errors=True,
    ) as tmp:
        yield Path(tmp)


def _make_uniprot_raw(
    accession: str,
    sequence: str,
    *,
    gene_name: str = "PDHA1",
    reviewed: bool = True,
    taxon_id: int = 9615,
    crc64: str = "0123456789ABCDEF",
) -> dict[str, Any]:
    return {
        "primaryAccession": accession,
        "uniProtkbId": f"{accession}_CANLF",
        "entryType": (
            "UniProtKB reviewed (Swiss-Prot)"
            if reviewed
            else "UniProtKB unreviewed (TrEMBL)"
        ),
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": f"Protein {accession}"}}
        },
        "genes": [{"geneName": {"value": gene_name}}],
        "organism": {"scientificName": "Canis lupus familiaris", "taxonId": taxon_id},
        "uniProtKBCrossReferences": [
            {"database": "Proteomes", "id": "UP000805418"},
            {"database": "AlphaFoldDB", "id": accession},
        ],
        "sequence": {"value": sequence, "length": len(sequence), "crc64": crc64, "version": 2},
        "entryAudit": {"lastSequenceUpdateDate": "2026-01-28"},
    }


def _make_audit(
    accession: str,
    length: int,
    *,
    gene_name: str | None = "GENE1",
    protein_name: str | None = "Enzyme alpha",
    organism_name: str = "Canis lupus familiaris",
    taxon_id: int = 9615,
    reviewed: bool = False,
    crc64: str | None = None,
    gap_reason: GapReason = GapReason.MISSING_IN_AFDB,
    compute_tier: ComputeTier = ComputeTier.LOCAL_RTX_3060,
    afdb_http_status: int | None = 404,
    afdb_exists: bool = False,
    afdb_sequence_matches: bool | None = None,
    sequence_char: str = "A",
) -> CanidProteinAudit:
    seq = "M" + sequence_char * (length - 1)
    digest = crc64 or hashlib.sha256(f"{accession}:{seq}".encode()).hexdigest()[:16].upper()
    return CanidProteinAudit(
        accession=accession,
        uniprot_id=f"{accession}_ID",
        reviewed=reviewed,
        protein_name=protein_name,
        gene_name=gene_name,
        organism_name=organism_name,
        taxon_id=taxon_id,
        proteome_ids=["UP000805418" if taxon_id == 9615 else "UP001652641"],
        has_uniprot_afdb_xref=afdb_exists,
        is_fragment=False,
        sequence=seq,
        sequence_length=length,
        sequence_version=2,
        sequence_crc64=digest,
        last_sequence_update_date=date(2026, 1, 28),
        afdb_http_status=afdb_http_status,
        afdb_exists=afdb_exists,
        afdb_sequence_matches=afdb_sequence_matches,
        non_standard_residues=[],
        gap_reason=gap_reason,
        compute_tier=compute_tier,
        audited_at=datetime(2026, 12, 30, 19, 0, tzinfo=UTC),
    )


def _write_mock_modelcif_manifest(path: Path, target: str) -> Path:
    sha = "a" * 64
    manifest = ModelCifManifest(
        packaged_at=datetime(2026, 12, 30, 21, 0, tzinfo=UTC),
        software_version="1.6.3",
        run_dir_name="smoke_20261230",
        target_count=1,
        checksums={f"{target}.cif": sha},
        targets=[
            ModelCifTargetRecord(
                target=target,
                entry_id=f"CANIDFOLD_{target}",
                cif_filename=f"{target}.cif",
                cif_sha256=sha,
                cif_bytes=100,
                source_pdb_filename=f"{target}_relaxed_rank_001_alphafold2_ptm_model_1.pdb",
                source_pdb_sha256="b" * 64,
                source_scores_filename=f"{target}_scores_rank_001_alphafold2_ptm_model_1.json",
                source_scores_sha256="c" * 64,
                is_relaxed=True,
                atom_count=10,
                model_preset="alphafold2_ptm",
                plddt=PlddtSummary(
                    residue_count=200,
                    mean_plddt=90.0,
                    pct_ge_90=80.0,
                    pct_ge_70=95.0,
                    pct_lt_50=2.0,
                    ptm=0.88,
                ),
                provenance=UniProtTargetProvenance(accession=target),
            )
        ],
    )
    path.write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")
    return path


def test_build_uniprot_query_with_afdb_and_reviewed() -> None:
    query = build_uniprot_query(
        taxon_id=9608,
        proteome_id="UP000805418",
        only_missing_afdb_xref=False,
        only_with_afdb_xref=True,
        reviewed_only=True,
        exclude_fragments=True,
    )
    assert "(database:alphafolddb)" in query
    assert "NOT (database:alphafolddb)" not in query
    assert "xref:alphafolddb" not in query
    assert "(reviewed:true)" in query
    assert "(proteome:UP000805418)" in query
    assert "(fragment:false)" in query

    with pytest.raises(ValueError, match="cannot both be True"):
        build_uniprot_query(only_missing_afdb_xref=True, only_with_afdb_xref=True)

    unchar_query = build_uniprot_query(
        taxon_id=9608,
        proteome_id="UP001652641",
        exclude_fragments=True,
        uncharacterized_only=True,
    )
    assert "(protein_name:Uncharacterized)" in unchar_query
    assert "NOT (database:alphafolddb)" in unchar_query


@respx.mock
def test_cli_check_drift_full_and_drift_only(work_dir: Path) -> None:
    entries = [
        _make_uniprot_raw("Q8WMS6", "M" + "A" * 199, gene_name="EXACT"),
        _make_uniprot_raw("A0ABM4Y7F2", "M" + "C" * 199, gene_name="DRIFT"),
        _make_uniprot_raw("P49823", "M" + "G" * 199, gene_name="STALE404"),
    ]
    respx.get(url=UNIPROT_SEARCH_URL).mock(
        return_value=httpx.Response(
            200,
            json={"results": entries},
            headers={"X-UniProt-Release": "2026_04", "X-Total-Results": "3"},
        )
    )
    respx.get(AFDB_PREDICTION_URL.format(accession="Q8WMS6")).mock(
        return_value=httpx.Response(
            200,
            json=[
                {"entryId": "AF-Q8WMS6-F1", "latestVersion": 6, "sequence": "M" + "A" * 199}
            ],
        )
    )
    respx.get(AFDB_PREDICTION_URL.format(accession="A0ABM4Y7F2")).mock(
        return_value=httpx.Response(
            200,
            json=[
                {
                    "entryId": "AF-A0ABM4Y7F2-F1",
                    "latestVersion": 4,
                    "uniprotSequence": "M" + "D" * 180,
                }
            ],
        )
    )
    respx.get(AFDB_PREDICTION_URL.format(accession="P49823")).mock(
        return_value=httpx.Response(404)
    )

    out_full = work_dir / "drift_full"
    res = runner.invoke(
        app,
        [
            "check-drift",
            "--proteome",
            "UP000805418",
            "--reviewed-only",
            "--out-dir",
            str(out_full),
        ],
    )
    assert res.exit_code == 0, res.output
    assert "33.33%" in res.output
    assert "A0ABM4Y7F2" in res.output
    assert "DRIFT" in res.output

    parquet_files = list(out_full.glob("canidfold_drift_*.parquet"))
    assert len(parquet_files) == 1
    recs, meta = load_manifest(parquet_files[0])
    assert len(recs) == 3
    assert meta is not None and "(database:alphafolddb)" in meta.query
    assert "NOT (database:alphafolddb)" not in meta.query
    assert "(reviewed:true)" in meta.query

    out_only = work_dir / "drift_only"
    res_only = runner.invoke(
        app,
        ["check-drift", "--drift-only", "--out-dir", str(out_only)],
    )
    assert res_only.exit_code == 0, res_only.output
    only_recs, only_meta = load_manifest(next(out_only.glob("canidfold_drift_*.parquet")))
    assert {r.accession for r in only_recs} == {"A0ABM4Y7F2", "P49823"}
    assert only_meta is not None and only_meta.exported_count == 2


def test_cohort_helpers() -> None:
    assert assign_length_bucket(16) == "16-199"
    assert assign_length_bucket(200) == "200-399"
    assert assign_length_bucket(399) == "200-399"
    assert assign_length_bucket(400) == "400-599"
    assert assign_length_bucket(600) == "600-850"
    assert assign_length_bucket(851) == ">850"

    assert is_uncharacterized_name(None) is True
    assert is_uncharacterized_name("Uncharacterized protein") is True
    assert is_uncharacterized_name("Hypothetical kinase") is True
    assert is_uncharacterized_name("Pyruvate dehydrogenase") is False

    assert is_loc_gene("LOC119879418") is True
    assert is_loc_gene("loc42") is True
    assert is_loc_gene("PDHA1") is False


def test_cli_select_cohort_qa_dedupe_stratify_and_exclude(work_dir: Path) -> None:
    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 30, 19, 0, tzinfo=UTC),
        uniprot_release="2026_04",
        exported_count=1,
        query="taxonomy_id:9608",
        taxon_id=9608,
    )
    dog_records = [
        # Stale <16 aa entry mislabeled as local_rtx_3060 -> must be reclassified & dropped
        _make_audit("A0A8I3P5N5", 15, gene_name="TINY", compute_tier=ComputeTier.LOCAL_RTX_3060),
        # Excluded via modelcif_manifest.json
        _make_audit("P49823", 388, gene_name="PDHA1", reviewed=True),
        # Excluded via --exclude
        _make_audit("P54835", 450, gene_name="TUFM", reviewed=True),
        # Filtered by annotation QA
        _make_audit("DOG_LOC", 300, gene_name="LOC123456", protein_name="Beta-defensin"),
        _make_audit("DOG_UNCH", 320, gene_name="FOO1", protein_name="Uncharacterized protein"),
        _make_audit("DOG_NOGENE", 340, gene_name=None, protein_name="Named kinase"),
        # Duplicate CRC64 (prefer DOG_CRC_REV reviewed over DOG_CRC_UNREV)
        _make_audit("DOG_CRC_UNREV", 250, gene_name="DUPA", crc64="SAMECRC000000001"),
        _make_audit(
            "DOG_CRC_REV", 250, gene_name="DUPA", reviewed=True, crc64="SAMECRC000000001"
        ),
        # Dog clean across 3 buckets + drift priority
        _make_audit(
            "DOG_200_DRIFT",
            260,
            gene_name="DRFG1",
            gap_reason=GapReason.SEQUENCE_DRIFT_STALE_AFDB,
            afdb_http_status=200,
            afdb_exists=True,
            afdb_sequence_matches=False,
        ),
        _make_audit("DOG_400", 420, gene_name="D400", sequence_char="C"),
        _make_audit("DOG_600", 650, gene_name="D600", sequence_char="G"),
    ]
    fox_records = [
        # Isoform duplicate gene AK4 (keep longer 223 aa FOX_AK4_LONG)
        _make_audit(
            "FOX_AK4_SHORT", 222, gene_name="AK4", taxon_id=9627, organism_name="Vulpes vulpes"
        ),
        _make_audit(
            "FOX_AK4_LONG",
            223,
            gene_name="AK4",
            taxon_id=9627,
            organism_name="Vulpes vulpes",
            sequence_char="L",
        ),
        _make_audit(
            "FOX_400",
            450,
            gene_name="F400",
            taxon_id=9627,
            organism_name="Vulpes vulpes",
            sequence_char="V",
        ),
        _make_audit(
            "FOX_600",
            700,
            gene_name="F600",
            taxon_id=9627,
            organism_name="Vulpes vulpes",
            sequence_char="I",
        ),
    ]

    _, dog_parquet, _ = write_manifest(dog_records, meta, work_dir / "m", "dog")
    _, fox_parquet, _ = write_manifest(fox_records, meta, work_dir / "m", "fox")
    mcif_path = _write_mock_modelcif_manifest(work_dir / "modelcif_manifest.json", "P49823")

    out_fasta = work_dir / "out" / "cohort.fasta"
    out_cohort = work_dir / "out" / "cohort.json"

    res = runner.invoke(
        app,
        [
            "select-cohort",
            "--manifest",
            str(dog_parquet),
            "--manifest",
            str(fox_parquet),
            "--count",
            "6",
            "--exclude",
            "P54835",
            "--exclude-modelcif",
            str(mcif_path),
            "--out-fasta",
            str(out_fasta),
            "--out-cohort",
            str(out_cohort),
        ],
    )
    assert res.exit_code == 0, res.output
    assert out_fasta.is_file()
    assert out_cohort.is_file()

    cohort = CohortManifest.model_validate_json(out_cohort.read_text(encoding="utf-8"))
    assert cohort.selected_count == 6
    assert cohort.fasta_sha256 == hashlib.sha256(out_fasta.read_bytes()).hexdigest()
    selected_accs = [e.accession for e in cohort.entries]
    # Sorted ascending by length
    lengths = [e.sequence_length for e in cohort.entries]
    assert lengths == sorted(lengths)
    # Excluded / filtered never appear
    for bad in ("A0A8I3P5N5", "P49823", "P54835", "DOG_LOC", "DOG_UNCH", "DOG_NOGENE"):
        assert bad not in selected_accs
    # Drift target prioritized in Dog 200-399 bucket, AK4 deduped to longer isoform
    assert "DOG_200_DRIFT" in selected_accs
    assert "FOX_AK4_LONG" in selected_accs
    assert "FOX_AK4_SHORT" not in selected_accs
    # Balanced across both species (3 Dog, 3 Fox) and all 3 buckets
    assert sum(1 for e in cohort.entries if e.taxon_id == 9615) == 3
    assert sum(1 for e in cohort.entries if e.taxon_id == 9627) == 3
    assert {e.length_bucket for e in cohort.entries} == {"200-399", "400-599", "600-850"}

    # Check FASTA headers follow acc|taxon|seq_ver|crc64
    headers = [
        ln for ln in out_fasta.read_text(encoding="utf-8").splitlines() if ln.startswith(">")
    ]
    assert len(headers) == 6
    assert all(len(h[1:].split("|")) == 4 for h in headers)


def test_select_cohort_hard_fails_on_quarantine_and_conflict(work_dir: Path) -> None:
    with pytest.raises(ValueError, match="quarantine_do_not_fold"):
        CohortSelectionCriteria(target_count=5, tier=ComputeTier.QUARANTINE_DO_NOT_FOLD)

    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 30, 19, 0, tzinfo=UTC),
        uniprot_release="2026_04",
        exported_count=1,
        query="taxonomy_id:9608",
        taxon_id=9608,
    )
    _, p1, _ = write_manifest(
        [_make_audit("P49823", 250, sequence_char="A")], meta, work_dir / "c1", "m1"
    )
    _, p2, _ = write_manifest(
        [_make_audit("P49823", 250, sequence_char="C")], meta, work_dir / "c2", "m2"
    )
    with pytest.raises(CohortSelectionError, match="Conflicting sequence/CRC64"):
        select_pilot_cohort(
            manifest_paths=[p1, p2],
            criteria=CohortSelectionCriteria(target_count=1),
        )


def test_select_cohort_uncharacterized_only(work_dir: Path) -> None:
    with pytest.raises(ValueError, match="cannot both be True"):
        CohortSelectionCriteria(
            target_count=5,
            uncharacterized_only=True,
            exclude_uncharacterized=True,
        )

    meta = AuditRunMetadata(
        audited_at=datetime(2026, 12, 31, 15, 0, tzinfo=UTC),
        uniprot_release="2026_04",
        exported_count=3,
        query="taxonomy_id:9608",
        taxon_id=9608,
    )
    records = [
        _make_audit(
            "DOG_KNOWN",
            300,
            gene_name="PDHA1",
            protein_name="Pyruvate dehydrogenase",
            sequence_char="A",
        ),
        _make_audit(
            "DOG_UNCH",
            272,
            gene_name="LOC119868779",
            protein_name="Uncharacterized protein",
            sequence_char="C",
        ),
        _make_audit(
            "FOX_UNCH",
            310,
            gene_name=None,
            protein_name="Uncharacterized protein",
            taxon_id=9627,
            organism_name="Vulpes vulpes",
            sequence_char="D",
        ),
    ]
    _, p_manifest, _ = write_manifest(records, meta, work_dir / "unch", "mixed")

    out_fasta = work_dir / "out" / "unch.fasta"
    out_cohort = work_dir / "out" / "unch.cohort.json"
    res = runner.invoke(
        app,
        [
            "select-cohort",
            "--manifest",
            str(p_manifest),
            "--count",
            "5",
            "--uncharacterized-only",
            "--out-fasta",
            str(out_fasta),
            "--out-cohort",
            str(out_cohort),
        ],
    )
    assert res.exit_code == 0, res.output
    cohort = CohortManifest.model_validate_json(out_cohort.read_text(encoding="utf-8"))
    assert [e.accession for e in cohort.entries] == ["DOG_UNCH", "FOX_UNCH"]
    assert cohort.criteria.uncharacterized_only is True
    assert cohort.criteria.exclude_uncharacterized is False
