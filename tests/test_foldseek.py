"""Deterministic offline tests for Foldseek structural-to-functional annotation.

All HTTP traffic is mocked with ``respx`` (no live network requests). Temp directories
use ``tempfile.TemporaryDirectory`` to avoid Windows ``.pytest_cache\\tmp`` ACL issues.
"""

from __future__ import annotations

import asyncio
import hashlib
import json
import tempfile
from collections.abc import Iterator
from datetime import UTC, date, datetime
from pathlib import Path
from typing import Any

import httpx
import pyarrow.parquet as pq
import pytest
import respx
from typer.testing import CliRunner

from canidfold.cli import app
from canidfold.foldseek import (
    FOLDSEEK_API_BASE,
    annotate_structures,
    discover_modelcif_targets,
    parse_foldseek_hits,
    query_foldseek_structure,
    validate_databases,
    validate_mode,
)
from canidfold.models import (
    AnnotationRunMetadata,
    ComputeTier,
    GapReason,
    ModelCifManifest,
    ModelCifTargetRecord,
    PlddtSummary,
    StructureAnnotation,
    UniProtTargetProvenance,
)

runner = CliRunner()


@pytest.fixture
def temp_workspace() -> Iterator[Path]:
    with tempfile.TemporaryDirectory() as tmp:
        yield Path(tmp)


def _make_p49823_cif_and_record(directory: Path) -> tuple[Path, ModelCifTargetRecord]:
    cif_content = (
        "data_P49823\n"
        "_entry.id P49823\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.B_iso_or_equiv\n"
        "ATOM 1 94.17\n"
    )
    cif_path = directory / "P49823.cif"
    cif_path.write_text(cif_content, encoding="utf-8")
    cif_bytes = cif_path.read_bytes()
    cif_sha = hashlib.sha256(cif_bytes).hexdigest()
    dummy_sha = "0" * 64

    record = ModelCifTargetRecord(
        target="P49823",
        entry_id="P49823",
        cif_filename="P49823.cif",
        cif_sha256=cif_sha,
        cif_bytes=len(cif_bytes),
        source_pdb_filename="P49823_relaxed_rank_001.pdb",
        source_pdb_sha256=dummy_sha,
        source_scores_filename="P49823_scores_rank_001.json",
        source_scores_sha256=dummy_sha,
        is_relaxed=True,
        atom_count=1,
        model_preset="alphafold2_ptm",
        model_index=2,
        seed=0,
        plddt=PlddtSummary(
            residue_count=388,
            mean_plddt=94.17,
            pct_ge_90=92.5,
            pct_ge_70=92.8,
            pct_lt_50=6.7,
            ptm=0.900,
        ),
        provenance=UniProtTargetProvenance(
            accession="P49823",
            uniprot_id="ODPA_CANLF",
            reviewed=True,
            protein_name="Pyruvate dehydrogenase E1 component subunit alpha",
            gene_name="PDHA1",
            organism_name="Canis lupus familiaris",
            taxon_id=9615,
            proteome_ids=["UP000805418"],
            sequence_version=2,
            sequence_crc64="F2DEC6B9D5370AC3",
            last_sequence_update_date=date(2024, 10, 2),
            uniprot_release="2026_01",
            gap_reason=GapReason.MISSING_IN_AFDB,
            compute_tier=ComputeTier.LOCAL_RTX_3060,
        ),
    )
    return cif_path, record


def test_validate_databases_and_mode() -> None:
    assert validate_databases(["pdb100", "afdb-swissprot", "afdb_swissprot", "pdb100"]) == [
        "pdb100",
        "afdb_swissprot",
    ]
    assert validate_mode("3DIAA") == "3diaa"
    assert validate_mode("tmalign") == "tmalign"

    with pytest.raises(ValueError, match="Unsupported Foldseek database"):
        validate_databases(["pdb100", "invalid_db"])

    with pytest.raises(ValueError, match="At least one"):
        validate_databases([])

    with pytest.raises(ValueError, match="Unsupported Foldseek mode"):
        validate_mode("foldseek_magic")


def test_parse_foldseek_hits_ranks_and_gates_confidence() -> None:
    payload: dict[str, Any] = {
        "results": [
            {
                "db": "pdb100",
                "alignments": [
                    [
                        {
                            "target": "3exe_A Pyruvate dehydrogenase E1",
                            "eval": 1.2e-45,
                            "prob": 1.0,
                            "score": 1450,
                            "seqId": 96.4,
                            "alnLength": 360,
                            "qStartPos": 29,
                            "qEndPos": 388,
                            "qLen": 388,
                            "dbStartPos": 1,
                            "dbEndPos": 360,
                            "dbLen": 362,
                            "alntmscore": 0.98,
                            "lddt": 0.95,
                            "taxId": 9606,
                            "taxName": "Homo sapiens",
                        },
                        {
                            "target": "1ni4_B Short motif hit",
                            "eval": 1.0e-12,
                            "prob": 0.95,
                            "qStartPos": 50,
                            "qEndPos": 100,
                            "qLen": 388,
                            "dbStartPos": 10,
                            "dbEndPos": 60,
                            "dbLen": 200,
                            "alntmscore": 0.42,
                        },
                    ]
                ],
            },
            {
                "db": "afdb-swissprot",
                "alignments": [
                    {
                        "target": "AF-P08559-F1-model_v4 ODPA_HUMAN",
                        "eValue": 2.0e-50,
                        "probability": 1.0,
                        "qStartPos": 1,
                        "qEndPos": 388,
                        "qLen": 388,
                        "dbStartPos": 1,
                        "dbEndPos": 390,
                        "dbLen": 390,
                        "alntmscore": 0.99,
                    },
                    {
                        "target": "AF-P35486-F1-model_v6 ODPA_MOUSE",
                        "eValue": 3.0e-48,
                        "probability": 1.0,
                        "qStartPos": 1,
                        "qEndPos": 388,
                        "qLen": 388,
                        "dbStartPos": 1,
                        "dbEndPos": 390,
                        "dbLen": 390,
                        "alntmscore": 0.99,
                    },
                    {
                        "target": "AF-Q99999-F1-model_v4 Low prob hit",
                        "eval": 0.25,
                        "prob": 0.40,
                        "qStartPos": 1,
                        "qEndPos": 300,
                        "qLen": 388,
                    },
                ],
            },
        ]
    }

    hits = parse_foldseek_hits(payload, top_k=2)
    assert len(hits) == 4
    assert [h.rank for h in hits] == [1, 2, 3, 4]
    # Top 2 in afdb-swissprot + top 2 in pdb100 retained without crowding each other out
    assert hits[0].database == "afdb-swissprot"
    assert hits[0].target.startswith("AF-P08559-F1")
    assert hits[0].q_cov == pytest.approx(1.0)
    assert hits[0].t_cov == pytest.approx(1.0)
    assert hits[0].is_high_confidence is True

    assert hits[1].database == "afdb-swissprot"
    assert hits[1].target.startswith("AF-P35486-F1")

    assert hits[2].database == "pdb100"
    assert hits[2].q_cov == pytest.approx(360 / 388)
    assert hits[2].is_high_confidence is True

    # Low coverage (51/388) + alntmscore < 0.5 fails high-confidence gate
    assert hits[3].target.startswith("1ni4_B")
    assert hits[3].is_high_confidence is False

    # top_k=1 retains 1 hit from afdb-swissprot AND 1 hit from pdb100
    top1_per_db = parse_foldseek_hits(payload, top_k=1)
    assert len(top1_per_db) == 2
    assert [h.database for h in top1_per_db] == ["afdb-swissprot", "pdb100"]
    assert top1_per_db[0].target.startswith("AF-P08559-F1")
    assert top1_per_db[1].target.startswith("3exe_A")


@respx.mock
async def test_query_foldseek_structure_lifecycle_and_429_retry(temp_workspace: Path) -> None:
    cif_path, record = _make_p49823_cif_and_record(temp_workspace)
    raw_dir = temp_workspace / "raw"

    respx.post(f"{FOLDSEEK_API_BASE}/ticket").mock(
        side_effect=[
            httpx.Response(429, headers={"Retry-After": "0"}),
            httpx.Response(200, json={"id": "ticket-p49823"}),
        ]
    )
    respx.get(f"{FOLDSEEK_API_BASE}/ticket/ticket-p49823").mock(
        side_effect=[
            httpx.Response(200, json={"status": "RUNNING"}),
            httpx.Response(200, json={"status": "COMPLETE"}),
        ]
    )
    respx.get(f"{FOLDSEEK_API_BASE}/result/ticket-p49823/0").mock(
        return_value=httpx.Response(
            200,
            json={
                "results": [
                    {
                        "db": "pdb100",
                        "alignments": [
                            [
                                {
                                    "target": "3exe_A Pyruvate dehydrogenase",
                                    "eval": 1e-40,
                                    "prob": 1.0,
                                    "qStartPos": 1,
                                    "qEndPos": 388,
                                    "qLen": 388,
                                    "alntmscore": 0.97,
                                }
                            ]
                        ],
                    }
                ]
            },
        )
    )

    async with httpx.AsyncClient() as client:
        ann = await query_foldseek_structure(
            client=client,
            cif_path=cif_path,
            semaphore=asyncio.Semaphore(2),
            record=record,
            databases=["pdb100", "afdb-swissprot"],
            poll_interval_seconds=0.01,
            base_backoff_seconds=0.01,
            raw_dir=raw_dir,
        )

    assert ann.error is None
    assert ann.target == "P49823"
    assert ann.accession == "P49823"
    assert ann.gene_name == "PDHA1"
    assert ann.mean_plddt == pytest.approx(94.17)
    assert ann.low_plddt_warning is False
    assert ann.ticket_id == "ticket-p49823"
    assert ann.hit_count == 1
    assert ann.top_hit_database == "pdb100"
    assert ann.top_hit_target == "3exe_A Pyruvate dehydrogenase"
    assert (raw_dir / "P49823_foldseek.json").is_file()


@respx.mock
async def test_query_foldseek_structure_server_error_captured(temp_workspace: Path) -> None:
    cif_path, record = _make_p49823_cif_and_record(temp_workspace)
    low_plddt_record = record.model_copy(
        update={
            "plddt": record.plddt.model_copy(update={"mean_plddt": 62.5}),
        }
    )

    respx.post(f"{FOLDSEEK_API_BASE}/ticket").mock(
        return_value=httpx.Response(200, json={"id": "ticket-err"})
    )
    respx.get(f"{FOLDSEEK_API_BASE}/ticket/ticket-err").mock(
        return_value=httpx.Response(200, json={"status": "ERROR"})
    )

    async with httpx.AsyncClient() as client:
        results = await annotate_structures(
            [(cif_path, low_plddt_record)],
            client=client,
            poll_interval_seconds=0.01,
            base_backoff_seconds=0.01,
        )

    assert len(results) == 1
    ann = results[0]
    assert ann.error == "FoldseekJobStatus:ERROR"
    assert ann.hit_count == 0
    assert ann.low_plddt_warning is True


def test_discover_modelcif_targets_manifest_and_bare_file(temp_workspace: Path) -> None:
    manifest_dir = temp_workspace / "batch"
    manifest_dir.mkdir()
    cif_path, record = _make_p49823_cif_and_record(manifest_dir)

    manifest = ModelCifManifest(
        packaged_at=datetime(2026, 12, 30, 12, 0, tzinfo=UTC),
        software_version="1.6.3",
        run_dir_name="smoke_20261230",
        target_count=1,
        checksums={record.cif_filename: record.cif_sha256},
        targets=[record],
    )
    (manifest_dir / "modelcif_manifest.json").write_text(
        manifest.model_dump_json(indent=2), encoding="utf-8"
    )

    bare_cif = temp_workspace / "A0ABM4Y7F2.cif"
    bare_cif.write_text("data_A0ABM4Y7F2\n", encoding="utf-8")

    discovered = discover_modelcif_targets([manifest_dir, cif_path, bare_cif])
    assert len(discovered) == 2
    assert discovered[0][0] == cif_path
    assert discovered[0][1] is not None and discovered[0][1].target == "P49823"
    assert discovered[1][0] == bare_cif
    assert discovered[1][1] is None


def test_cli_annotate_writes_validated_outputs(
    temp_workspace: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cif_dir = temp_workspace / "models"
    cif_dir.mkdir()
    cif_path, record = _make_p49823_cif_and_record(cif_dir)
    out_dir = temp_workspace / "annotations"

    manifest = ModelCifManifest(
        packaged_at=datetime(2026, 12, 30, 12, 0, tzinfo=UTC),
        software_version="1.6.3",
        run_dir_name="smoke_20261230",
        target_count=1,
        checksums={record.cif_filename: record.cif_sha256},
        targets=[record],
    )
    (cif_dir / "modelcif_manifest.json").write_text(
        manifest.model_dump_json(indent=2), encoding="utf-8"
    )

    async def _fake_annotate(
        targets: list[tuple[Path, ModelCifTargetRecord | None]],
        **kwargs: Any,
    ) -> list[StructureAnnotation]:
        path, rec = targets[0]
        assert path == cif_path
        assert rec is not None
        hits = parse_foldseek_hits(
            {
                "results": [
                    {
                        "db": "pdb100",
                        "alignments": [
                            {
                                "target": "3exe_A Pyruvate dehydrogenase E1",
                                "eval": 1e-45,
                                "prob": 1.0,
                                "qStartPos": 1,
                                "qEndPos": 388,
                                "qLen": 388,
                                "alntmscore": 0.98,
                            }
                        ],
                    }
                ]
            },
            top_k=kwargs["top_k"],
        )
        return [
            StructureAnnotation(
                target=rec.target,
                accession=rec.provenance.accession,
                organism_name=rec.provenance.organism_name,
                taxon_id=rec.provenance.taxon_id,
                gene_name=rec.provenance.gene_name,
                protein_name=rec.provenance.protein_name,
                reviewed=rec.provenance.reviewed,
                sequence_version=rec.provenance.sequence_version,
                sequence_crc64=rec.provenance.sequence_crc64,
                cif_filename=rec.cif_filename,
                cif_sha256=rec.cif_sha256,
                mean_plddt=rec.plddt.mean_plddt,
                low_plddt_warning=False,
                databases=list(kwargs["databases"]),
                mode=kwargs["mode"],
                ticket_id="ticket-cli-1",
                queried_at=datetime(2026, 12, 31, 15, 0, tzinfo=UTC),
                hit_count=len(hits),
                top_hit_database=hits[0].database,
                top_hit_target=hits[0].target,
                top_hit_prob=hits[0].prob,
                top_hit_evalue=hits[0].evalue,
                top_hit_q_cov=hits[0].q_cov,
                top_hit_aln_tmscore=hits[0].aln_tmscore,
                hits=hits,
            )
        ]

    monkeypatch.setattr("canidfold.cli.annotate_structures", _fake_annotate)

    result = runner.invoke(
        app,
        [
            "annotate",
            "--input",
            str(cif_dir),
            "--out-dir",
            str(out_dir),
            "--stem",
            "test_run",
            "--db",
            "pdb100",
            "--db",
            "afdb-swissprot",
            "--top-k",
            "5",
        ],
    )
    assert result.exit_code == 0, result.output

    jsonl_path = out_dir / "test_run.jsonl"
    parquet_path = out_dir / "test_run.parquet"
    meta_path = out_dir / "test_run.meta.json"
    assert jsonl_path.is_file()
    assert parquet_path.is_file()
    assert meta_path.is_file()

    loaded_ann = StructureAnnotation.model_validate_json(
        jsonl_path.read_text(encoding="utf-8").strip()
    )
    assert loaded_ann.top_hit_target == "3exe_A Pyruvate dehydrogenase E1"

    loaded_meta = AnnotationRunMetadata.model_validate_json(meta_path.read_text(encoding="utf-8"))
    assert loaded_meta.annotated_count == 1
    assert loaded_meta.error_count == 0

    table = pq.read_table(parquet_path)
    assert table.num_rows == 1
    row = table.to_pylist()[0]
    assert row["target"] == "P49823"
    assert json.loads(row["hits_json"])[0]["database"] == "pdb100"
