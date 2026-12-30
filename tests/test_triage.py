"""Deterministic unit and integration tests for canidfold Phase 1 MVP.

All HTTP traffic is mocked with ``respx`` and pinned to the six real Canidae
accessions listed in ``AGENTS.md``:
``P49823``, ``A0ABM4Y7F2``, ``P49894``, ``P01874``, ``Q8WMS6``, ``O97592``.
No live UniProtKB or AlphaFold DB requests are made.
"""

from __future__ import annotations

import json
import tempfile
from collections.abc import Iterator
from datetime import UTC, date, datetime
from pathlib import Path
from typing import Any

import httpx
import pytest
import respx
from pydantic import ValidationError
from typer.testing import CliRunner

from canidfold.afdb import AFDB_PREDICTION_URL, check_afdb_batch, check_afdb_entry
from canidfold.cli import app, load_manifest, write_manifest
from canidfold.models import (
    AfdbCheckResult,
    AuditRunMetadata,
    ComputeTier,
    GapReason,
)
from canidfold.triage import build_protein_audit, classify_protein, find_non_standard_residues
from canidfold.uniprot import (
    UNIPROT_SEARCH_URL,
    build_uniprot_query,
    fetch_uniprot_entries,
    parse_next_link,
    parse_uniprot_entry,
)

runner = CliRunner()

# Real verified Canidae accessions from AGENTS.md
CANID_ACCESSIONS = ("P49823", "A0ABM4Y7F2", "P49894", "P01874", "Q8WMS6", "O97592")


def _make_uniprot_raw(
    accession: str,
    sequence: str,
    *,
    uniprot_id: str | None = None,
    reviewed: bool = True,
    organism_name: str = "Canis lupus familiaris",
    taxon_id: int = 9615,
    proteome_id: str = "UP000805418",
    is_fragment: bool = False,
    has_afdb_xref: bool = False,
    sequence_version: int = 2,
    use_entry_audit_version: bool = False,
    crc64: str = "0123456789ABCDEF",
    last_sequence_update_date: str = "2024-10-02",
) -> dict[str, Any]:
    seq_block: dict[str, Any] = {
        "value": sequence,
        "length": len(sequence),
        "crc64": crc64,
    }
    entry_audit: dict[str, Any] = {
        "lastSequenceUpdateDate": last_sequence_update_date,
    }
    if use_entry_audit_version:
        entry_audit["sequenceVersion"] = sequence_version
    else:
        seq_block["version"] = sequence_version

    xrefs = [{"database": "Proteomes", "id": proteome_id}]
    if has_afdb_xref:
        xrefs.append({"database": "AlphaFoldDB", "id": accession})

    protein_description: dict[str, Any] = {
        "recommendedName": {"fullName": {"value": f"Mock Canid Protein {accession}"}}
    }
    if is_fragment:
        protein_description["flag"] = "Fragment"

    return {
        "primaryAccession": accession,
        "uniProtkbId": uniprot_id or f"{accession}_CANLF",
        "entryType": (
            "UniProtKB reviewed (Swiss-Prot)"
            if reviewed
            else "UniProtKB unreviewed (TrEMBL)"
        ),
        "proteinDescription": protein_description,
        "genes": [{"geneName": {"value": f"GENE_{accession}"}}],
        "organism": {"scientificName": organism_name, "taxonId": taxon_id},
        "uniProtKBCrossReferences": xrefs,
        "sequence": seq_block,
        "entryAudit": entry_audit,
    }


def _fixture_entries() -> list[dict[str, Any]]:
    """Build 6 deterministic UniProtKB entries pinned to AGENTS.md accessions."""
    return [
        # P49823: clean local_rtx_3060 (240 aa), missing in AFDB
        _make_uniprot_raw(
            "P49823",
            "M" + "A" * 239,
            organism_name="Canis lupus familiaris",
            taxon_id=9615,
            crc64="1111111111111111",
            sequence_version=1,
        ),
        # A0ABM4Y7F2: clean local_rtx_3060 (300 aa), stale AFDB sequence drift
        _make_uniprot_raw(
            "A0ABM4Y7F2",
            "M" + "C" * 299,
            reviewed=False,
            organism_name="Canis lupus dingo",
            taxon_id=286419,
            proteome_id="UP000694391",
            crc64="2222222222222222",
            sequence_version=3,
            use_entry_audit_version=True,
        ),
        # P49894: selenoprotein (strictly U non-standard), 210 aa
        _make_uniprot_raw(
            "P49894",
            "M" + "G" * 100 + "U" + "G" * 108,
            organism_name="Vulpes vulpes",
            taxon_id=9627,
            proteome_id="UP001652641",
            crc64="3333333333333333",
        ),
        # P01874: fragment -> quarantine_do_not_fold
        _make_uniprot_raw(
            "P01874",
            "M" + "L" * 120,
            is_fragment=True,
            organism_name="Canis lupus familiaris",
            taxon_id=9615,
            crc64="4444444444444444",
        ),
        # Q8WMS6: already modeled in AFDB (exact sequence match)
        _make_uniprot_raw(
            "Q8WMS6",
            "M" + "K" * 180,
            has_afdb_xref=True,
            organism_name="Canis lupus",
            taxon_id=9612,
            crc64="5555555555555555",
        ),
        # O97592: ambiguous residue X -> quarantine_do_not_fold
        _make_uniprot_raw(
            "O97592",
            "M" + "V" * 50 + "X" + "V" * 100,
            organism_name="Canis lupus familiaris",
            taxon_id=9615,
            crc64="6666666666666666",
        ),
    ]


# ---------------------------------------------------------------------------
# Pure triage classification tests
# ---------------------------------------------------------------------------


def test_find_non_standard_residues_normalizes_and_sorts() -> None:
    assert find_non_standard_residues("acdefghiklmnpqrstvwy") == []
    assert find_non_standard_residues("mXuBzjU") == ["B", "J", "U", "X", "Z"]


@pytest.mark.parametrize(
    ("length", "expected_reason", "expected_tier"),
    [
        (15, GapReason.BELOW_AFDB_MIN_LENGTH, ComputeTier.QUARANTINE_DO_NOT_FOLD),
        (16, GapReason.MISSING_IN_AFDB, ComputeTier.LOCAL_RTX_3060),
        (850, GapReason.MISSING_IN_AFDB, ComputeTier.LOCAL_RTX_3060),
        (851, GapReason.MISSING_IN_AFDB, ComputeTier.LOCAL_RTX_3060_CAUTION),
        (1000, GapReason.MISSING_IN_AFDB, ComputeTier.LOCAL_RTX_3060_CAUTION),
        (1001, GapReason.MISSING_IN_AFDB, ComputeTier.CLOUD_BURST),
        (2700, GapReason.MISSING_IN_AFDB, ComputeTier.CLOUD_BURST),
        (2701, GapReason.EXCEEDS_AFDB_LENGTH, ComputeTier.DOMAIN_SPLIT_REQUIRED),
    ],
)
def test_classify_protein_length_boundaries(
    length: int,
    expected_reason: GapReason,
    expected_tier: ComputeTier,
) -> None:
    gap, tier, non_std = classify_protein(
        sequence="M" * length,
        is_fragment=False,
        afdb_http_status=404,
        afdb_sequence_matches=None,
    )
    assert gap == expected_reason
    assert tier == expected_tier
    assert non_std == []


@pytest.mark.parametrize(
    ("length", "reviewed", "expected_reason", "expected_tier"),
    [
        (1280, False, GapReason.MISSING_IN_AFDB, ComputeTier.CLOUD_BURST),
        (1281, False, GapReason.EXCEEDS_TREMBL_AFDB_LENGTH, ComputeTier.CLOUD_BURST),
        (2700, False, GapReason.EXCEEDS_TREMBL_AFDB_LENGTH, ComputeTier.CLOUD_BURST),
        (2701, False, GapReason.EXCEEDS_AFDB_LENGTH, ComputeTier.DOMAIN_SPLIT_REQUIRED),
        (1281, True, GapReason.MISSING_IN_AFDB, ComputeTier.CLOUD_BURST),
        (2700, True, GapReason.MISSING_IN_AFDB, ComputeTier.CLOUD_BURST),
    ],
)
def test_classify_protein_trembl_length_cutoff(
    length: int,
    reviewed: bool,
    expected_reason: GapReason,
    expected_tier: ComputeTier,
) -> None:
    gap, tier, non_std = classify_protein(
        sequence="M" * length,
        is_fragment=False,
        afdb_http_status=404,
        afdb_sequence_matches=None,
        reviewed=reviewed,
    )
    assert gap == expected_reason
    assert tier == expected_tier
    assert non_std == []


@pytest.mark.parametrize("ambig", ["X", "B", "Z", "J"])
def test_classify_protein_ambiguous_residues_quarantined(ambig: str) -> None:
    gap, tier, non_std = classify_protein(
        sequence=f"MAAAAAAAA{ambig}AAAAAAAAAA",
        is_fragment=False,
        afdb_http_status=404,
        afdb_sequence_matches=None,
    )
    assert gap == GapReason.AMBIGUOUS_RESIDUES
    assert tier == ComputeTier.QUARANTINE_DO_NOT_FOLD
    assert non_std == [ambig]


def test_classify_protein_special_branches_and_precedence() -> None:
    # Already modeled (exact match)
    assert classify_protein("M" + "A" * 19, False, 200, True) == (
        GapReason.ALREADY_MODELED,
        ComputeTier.NONE_ALREADY_MODELED,
        [],
    )
    # Sequence drift on clean short protein -> stale AFDB + local RTX 3060
    assert classify_protein("M" * 400, False, 200, False) == (
        GapReason.SEQUENCE_DRIFT_STALE_AFDB,
        ComputeTier.LOCAL_RTX_3060,
        [],
    )
    # Sequence drift on a fragment -> stale AFDB reason, quarantined tier
    assert classify_protein("M" * 200, True, 200, False) == (
        GapReason.SEQUENCE_DRIFT_STALE_AFDB,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        [],
    )
    # Short (< 16 aa) clean peptide (e.g. A0A8I3P5N5 at 15 aa) -> quarantined
    assert classify_protein("M" * 15, False, 404, None) == (
        GapReason.BELOW_AFDB_MIN_LENGTH,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        [],
    )
    # Short (< 16 aa) selenopeptide -> quarantined as below_afdb_min_length
    assert classify_protein("MAAAAUGGGGG", False, 404, None) == (
        GapReason.BELOW_AFDB_MIN_LENGTH,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        ["U"],
    )
    # Fragment takes precedence over selenoprotein
    assert classify_protein("MAAAAAAAAUGGGGGGGGGG", True, 404, None) == (
        GapReason.FRAGMENT,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        ["U"],
    )
    # Pure selenoprotein (strictly {"U"}, >= 16 aa)
    assert classify_protein("MAAAAAAAAUGGGGGGGGGG", False, 404, None) == (
        GapReason.SELENOPROTEIN,
        ComputeTier.SPECIAL_SELENOPROTEIN,
        ["U"],
    )
    # Non-U non-standard residue (pyrrolysine O, >= 16 aa) -> quarantine
    assert classify_protein("MAAAAAAAAOGGGGGGGGGG", False, 404, None) == (
        GapReason.NON_STANDARD_RESIDUES,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        ["O"],
    )
    # Selenoprotein mixed with ambiguous X (>= 16 aa) -> quarantined
    assert classify_protein("MAAAAAAAAUGGGGGGGGGX", False, 404, None) == (
        GapReason.AMBIGUOUS_RESIDUES,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        ["U", "X"],
    )
    # AFDB error (500 or transport None) -> quarantine
    assert classify_protein("M" + "A" * 19, False, 500, None) == (
        GapReason.AFDB_API_ERROR,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        [],
    )
    assert classify_protein("M" + "A" * 19, False, None, None) == (
        GapReason.AFDB_API_ERROR,
        ComputeTier.QUARANTINE_DO_NOT_FOLD,
        [],
    )


def test_build_protein_audit_preserves_provenance() -> None:
    raw = _fixture_entries()[0]
    record = parse_uniprot_entry(raw)
    afdb = AfdbCheckResult(
        accession=record.accession,
        http_status=404,
        exists_in_afdb=False,
        sequence_matches=None,
    )
    ts = datetime(2026, 12, 30, 12, 0, tzinfo=UTC)
    audit = build_protein_audit(record, afdb, audited_at=ts)

    assert audit.accession == "P49823"
    assert audit.sequence_version == 1
    assert audit.sequence_crc64 == "1111111111111111"
    assert audit.last_sequence_update_date == date(2024, 10, 2)
    assert audit.gap_reason == GapReason.MISSING_IN_AFDB
    assert audit.compute_tier == ComputeTier.LOCAL_RTX_3060
    assert audit.audited_at == ts


def test_build_protein_audit_classifies_unreviewed_trembl_cutoff() -> None:
    raw = _make_uniprot_raw(
        "A0ABM4Y7F2",
        "M" + "A" * 1499,
        reviewed=False,
        organism_name="Canis lupus dingo",
        taxon_id=286419,
        proteome_id="UP000694391",
    )
    record = parse_uniprot_entry(raw)
    afdb = AfdbCheckResult(
        accession=record.accession,
        http_status=404,
        exists_in_afdb=False,
        sequence_matches=None,
    )
    audit = build_protein_audit(record, afdb, audited_at=datetime(2026, 12, 30, 12, 0, tzinfo=UTC))
    assert audit.gap_reason == GapReason.EXCEEDS_TREMBL_AFDB_LENGTH
    assert audit.compute_tier == ComputeTier.CLOUD_BURST


# ---------------------------------------------------------------------------
# UniProtKB client tests (mocked with respx)
# ---------------------------------------------------------------------------


def test_build_uniprot_query_uses_database_filter_not_xref() -> None:
    query = build_uniprot_query(
        taxon_id=9608,
        proteome_id="UP000805418",
        min_len=50,
        max_len=850,
        only_missing_afdb_xref=True,
        exclude_fragments=True,
    )
    assert "(taxonomy_id:9608)" in query
    assert "database:alphafolddb" in query
    assert "xref:alphafolddb" not in query
    assert "(proteome:UP000805418)" in query
    assert "(length:[50 TO 850])" in query
    assert "(fragment:false)" in query


def test_parse_next_link_handles_multiple_links() -> None:
    header = (
        '<https://rest.uniprot.org/uniprotkb/search?cursor=prev>; rel="prev", '
        '<https://rest.uniprot.org/uniprotkb/search?cursor=abc123>; rel="next"'
    )
    assert parse_next_link(header) == "https://rest.uniprot.org/uniprotkb/search?cursor=abc123"
    assert parse_next_link('<https://example.com>; rel="prev"') is None
    assert parse_next_link(None) is None


def test_parse_uniprot_entry_distinguishes_reviewed_from_unreviewed() -> None:
    entries = _fixture_entries()
    reviewed_rec = parse_uniprot_entry(entries[0])
    unreviewed_rec = parse_uniprot_entry(entries[1])
    assert reviewed_rec.reviewed is True
    assert unreviewed_rec.reviewed is False
    # entryAudit.sequenceVersion fallback worked for A0ABM4Y7F2
    assert unreviewed_rec.sequence_version == 3


def test_parse_uniprot_entry_raises_on_malformed_record() -> None:
    bad_raw = _make_uniprot_raw("P49823", "MAAA")
    del bad_raw["sequence"]["crc64"]
    with pytest.raises(ValidationError):
        parse_uniprot_entry(bad_raw)


@respx.mock
async def test_fetch_uniprot_entries_paginates_and_retries() -> None:
    entries = _fixture_entries()
    page1_url = UNIPROT_SEARCH_URL
    page2_url = f"{UNIPROT_SEARCH_URL}?cursor=page2"

    route_page2 = respx.get(
        url=UNIPROT_SEARCH_URL,
        params={"cursor": "page2"},
    ).mock(return_value=httpx.Response(200, json={"results": entries[3:]}))
    route_page1 = respx.get(url=page1_url).mock(
        side_effect=[
            httpx.Response(429, headers={"Retry-After": "0"}),
            httpx.Response(
                200,
                json={"results": entries[:3]},
                headers={
                    "X-UniProt-Release": "2026_05",
                    "X-Total-Results": "6",
                    "Link": f'<{page2_url}>; rel="next"',
                },
            ),
        ]
    )

    async with httpx.AsyncClient() as client:
        result = await fetch_uniprot_entries(
            client=client,
            taxon_id=9608,
            base_backoff_seconds=0.0,
        )

    assert route_page1.call_count == 2
    assert route_page2.call_count == 1
    assert "database:alphafolddb" in result.query
    assert "xref:alphafolddb" not in result.query
    assert result.uniprot_release == "2026_05"
    assert result.total_results == 6
    assert result.pages_fetched == 2
    assert tuple(r.accession for r in result.records) == CANID_ACCESSIONS


# ---------------------------------------------------------------------------
# AlphaFold DB v6 client tests (mocked with respx)
# ---------------------------------------------------------------------------


@respx.mock
async def test_check_afdb_entry_exact_match_drift_and_404() -> None:
    import asyncio

    sem = asyncio.Semaphore(10)
    seq_a = "MAAAA"
    seq_b = "MCCCC"

    # Match via "sequence" key
    respx.get(AFDB_PREDICTION_URL.format(accession="Q8WMS6")).mock(
        return_value=httpx.Response(
            200,
            json=[{"entryId": "AF-Q8WMS6-F1", "latestVersion": 6, "sequence": seq_a}],
        )
    )
    # Match via "uniprotSequence" key
    respx.get(AFDB_PREDICTION_URL.format(accession="P49823")).mock(
        return_value=httpx.Response(
            200,
            json=[{"entryId": "AF-P49823-F1", "latestVersion": 6, "uniprotSequence": seq_a}],
        )
    )
    # Sequence drift
    respx.get(AFDB_PREDICTION_URL.format(accession="A0ABM4Y7F2")).mock(
        return_value=httpx.Response(
            200,
            json=[{"entryId": "AF-A0ABM4Y7F2-F1", "latestVersion": 4, "sequence": seq_a}],
        )
    )
    # Missing 404
    respx.get(AFDB_PREDICTION_URL.format(accession="P49894")).mock(
        return_value=httpx.Response(404)
    )

    async with httpx.AsyncClient() as client:
        match_1 = await check_afdb_entry(client, "Q8WMS6", seq_a, sem, base_backoff_seconds=0.0)
        match_2 = await check_afdb_entry(client, "P49823", seq_a, sem, base_backoff_seconds=0.0)
        drift = await check_afdb_entry(client, "A0ABM4Y7F2", seq_b, sem, base_backoff_seconds=0.0)
        missing = await check_afdb_entry(client, "P49894", seq_a, sem, base_backoff_seconds=0.0)

    assert match_1.http_status == 200
    assert match_1.exists_in_afdb is True
    assert match_1.sequence_matches is True
    assert match_1.afdb_model_id == "AF-Q8WMS6-F1"
    assert match_1.afdb_latest_version == 6

    assert match_2.sequence_matches is True

    assert drift.http_status == 200
    assert drift.exists_in_afdb is True
    assert drift.sequence_matches is False
    assert drift.afdb_sequence_length == len(seq_a)

    assert missing.http_status == 404
    assert missing.exists_in_afdb is False
    assert missing.sequence_matches is None


@respx.mock
async def test_check_afdb_entry_retries_and_captures_exhausted_error() -> None:
    import asyncio

    sem = asyncio.Semaphore(10)
    recovered_route = respx.get(AFDB_PREDICTION_URL.format(accession="P01874")).mock(
        side_effect=[
            httpx.Response(503),
            httpx.Response(429, headers={"Retry-After": "0"}),
            httpx.Response(404),
        ]
    )
    error_route = respx.get(AFDB_PREDICTION_URL.format(accession="O97592")).mock(
        return_value=httpx.Response(500)
    )

    async with httpx.AsyncClient() as client:
        recovered = await check_afdb_entry(
            client, "P01874", "MAAA", sem, max_retries=3, base_backoff_seconds=0.0
        )
        failed = await check_afdb_entry(
            client, "O97592", "MAAA", sem, max_retries=2, base_backoff_seconds=0.0
        )

    assert recovered_route.call_count == 3
    assert recovered.http_status == 404
    assert recovered.error is None

    assert error_route.call_count == 3
    assert failed.http_status == 500
    assert failed.exists_in_afdb is False
    assert failed.error == "HTTP 500"


@respx.mock
async def test_check_afdb_batch_all_six_canidae_accessions() -> None:
    records = [parse_uniprot_entry(raw) for raw in _fixture_entries()]
    for rec in records:
        if rec.accession == "Q8WMS6":
            respx.get(AFDB_PREDICTION_URL.format(accession=rec.accession)).mock(
                return_value=httpx.Response(
                    200,
                    json=[
                        {
                            "entryId": f"AF-{rec.accession}-F1",
                            "latestVersion": 6,
                            "sequence": rec.sequence,
                        }
                    ],
                )
            )
        elif rec.accession == "A0ABM4Y7F2":
            respx.get(AFDB_PREDICTION_URL.format(accession=rec.accession)).mock(
                return_value=httpx.Response(
                    200,
                    json=[
                        {
                            "entryId": f"AF-{rec.accession}-F1",
                            "latestVersion": 4,
                            "uniprotSequence": "M" + "D" * (rec.sequence_length - 1),
                        }
                    ],
                )
            )
        else:
            respx.get(AFDB_PREDICTION_URL.format(accession=rec.accession)).mock(
                return_value=httpx.Response(404)
            )

    async with httpx.AsyncClient() as client:
        results = await check_afdb_batch(records, client=client, base_backoff_seconds=0.0)

    assert set(results.keys()) == set(CANID_ACCESSIONS)
    assert results["Q8WMS6"].sequence_matches is True
    assert results["A0ABM4Y7F2"].sequence_matches is False
    assert results["P49823"].http_status == 404


# ---------------------------------------------------------------------------
# Manifest I/O and CLI tests (mocked with respx + CliRunner)
# ---------------------------------------------------------------------------


@pytest.fixture
def work_dir() -> Iterator[Path]:
    """Provide an isolated temporary directory without pytest's Windows symlink teardown."""
    with tempfile.TemporaryDirectory(
        prefix="canidfold_test_",
        ignore_cleanup_errors=True,
    ) as tmp:
        yield Path(tmp)


@respx.mock
def test_cli_audit_summarize_and_export_fasta(work_dir: Path) -> None:
    entries = _fixture_entries()
    respx.get(url=UNIPROT_SEARCH_URL).mock(
        return_value=httpx.Response(
            200,
            json={"results": entries},
            headers={
                "X-UniProt-Release": "2026_05",
                "X-Total-Results": "6",
            },
        )
    )
    for raw in entries:
        acc = raw["primaryAccession"]
        seq = raw["sequence"]["value"]
        if acc == "Q8WMS6":
            respx.get(AFDB_PREDICTION_URL.format(accession=acc)).mock(
                return_value=httpx.Response(
                    200,
                    json=[{"entryId": f"AF-{acc}-F1", "latestVersion": 6, "sequence": seq}],
                )
            )
        elif acc == "A0ABM4Y7F2":
            respx.get(AFDB_PREDICTION_URL.format(accession=acc)).mock(
                return_value=httpx.Response(
                    200,
                    json=[
                        {
                            "entryId": f"AF-{acc}-F1",
                            "latestVersion": 4,
                            "uniprotSequence": "M" + "T" * (len(seq) - 1),
                        }
                    ],
                )
            )
        else:
            respx.get(AFDB_PREDICTION_URL.format(accession=acc)).mock(
                return_value=httpx.Response(404)
            )

    out_dir = work_dir / "manifests"
    audit_res = runner.invoke(app, ["audit", "--taxon", "9608", "--out-dir", str(out_dir)])
    assert audit_res.exit_code == 0, audit_res.output

    # Ensure no leftover .tmp files
    assert list(out_dir.glob("*.tmp")) == []
    jsonl_files = list(out_dir.glob("*.jsonl"))
    parquet_files = list(out_dir.glob("*.parquet"))
    meta_files = list(out_dir.glob("*.meta.json"))
    assert len(jsonl_files) == 1
    assert len(parquet_files) == 1
    assert len(meta_files) == 1

    jsonl_path = jsonl_files[0]
    parquet_path = parquet_files[0]

    # Round-trip both formats
    j_records, j_meta = load_manifest(jsonl_path)
    p_records, p_meta = load_manifest(parquet_path)
    assert len(j_records) == 6
    assert len(p_records) == 6
    assert j_meta is not None and p_meta is not None
    assert j_meta.uniprot_release == "2026_05"
    assert p_meta.uniprot_release == "2026_05"
    assert j_meta.uniprot_total_results == 6
    assert p_meta.exported_count == 6
    assert {r.accession: r.compute_tier for r in j_records} == {
        "P49823": ComputeTier.LOCAL_RTX_3060,
        "A0ABM4Y7F2": ComputeTier.LOCAL_RTX_3060,
        "P49894": ComputeTier.SPECIAL_SELENOPROTEIN,
        "P01874": ComputeTier.QUARANTINE_DO_NOT_FOLD,
        "Q8WMS6": ComputeTier.NONE_ALREADY_MODELED,
        "O97592": ComputeTier.QUARANTINE_DO_NOT_FOLD,
    }
    assert {r.accession: r.gap_reason for r in p_records} == {
        "P49823": GapReason.MISSING_IN_AFDB,
        "A0ABM4Y7F2": GapReason.SEQUENCE_DRIFT_STALE_AFDB,
        "P49894": GapReason.SELENOPROTEIN,
        "P01874": GapReason.FRAGMENT,
        "Q8WMS6": GapReason.ALREADY_MODELED,
        "O97592": GapReason.AMBIGUOUS_RESIDUES,
    }

    # Summarize both JSONL and Parquet manifests
    for path in (jsonl_path, parquet_path):
        sum_res = runner.invoke(app, ["summarize", str(path)])
        assert sum_res.exit_code == 0, sum_res.output
        assert "sequence_drift_stale_afdb" in sum_res.output
        assert "local_rtx_3060" in sum_res.output
        assert "Canis lupus familiaris" in sum_res.output
        assert "Vulpes vulpes" in sum_res.output

    # Export local_rtx_3060 FASTA
    exp_res = runner.invoke(
        app,
        ["export-fasta", str(parquet_path), "--tier", "local_rtx_3060", "--limit", "25"],
    )
    assert exp_res.exit_code == 0, exp_res.output
    assert ">P49823|9615|1|1111111111111111" in exp_res.output
    assert ">A0ABM4Y7F2|286419|3|2222222222222222" in exp_res.output
    assert ">P01874" not in exp_res.output
    assert ">O97592" not in exp_res.output
    assert ">Q8WMS6" not in exp_res.output

    # Refuse quarantined export by default
    refuse_res = runner.invoke(
        app,
        ["export-fasta", str(jsonl_path), "--tier", "quarantine_do_not_fold"],
    )
    assert refuse_res.exit_code != 0

    # Allow quarantined export with explicit flag
    allow_res = runner.invoke(
        app,
        [
            "export-fasta",
            str(jsonl_path),
            "--tier",
            "quarantine_do_not_fold",
            "--include-quarantined",
        ],
    )
    assert allow_res.exit_code == 0, allow_res.output
    assert ">P01874|9615|2|4444444444444444" in allow_res.output
    assert ">O97592|9615|2|6666666666666666" in allow_res.output


def test_write_and_load_empty_manifest(work_dir: Path) -> None:
    meta = AuditRunMetadata(
        audited_at=datetime.now(UTC),
        uniprot_release="2026_05",
        uniprot_total_results=0,
        exported_count=0,
        query="(taxonomy_id:9608) AND NOT (database:alphafolddb)",
        taxon_id=9608,
    )
    jsonl_path, parquet_path, meta_path = write_manifest([], meta, work_dir, "empty")
    assert json.loads(meta_path.read_text(encoding="utf-8"))["exported_count"] == 0

    j_records, j_meta = load_manifest(jsonl_path)
    p_records, p_meta = load_manifest(parquet_path)
    assert j_records == []
    assert p_records == []
    assert j_meta is not None and j_meta.exported_count == 0
    assert p_meta is not None and p_meta.exported_count == 0
