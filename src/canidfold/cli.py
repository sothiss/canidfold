"""Typer CLI for canidfold structural gap auditing, summarizing, and FASTA export."""

from __future__ import annotations

import asyncio
import json
import logging
from collections import Counter
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Annotated

import pyarrow as pa
import pyarrow.parquet as pq
import typer
from pydantic import ValidationError
from rich.console import Console
from rich.table import Table

from canidfold.afdb import DEFAULT_MAX_CONCURRENCY, check_afdb_batch
from canidfold.cohort import (
    CohortSelectionError,
    load_excluded_from_modelcif,
    select_pilot_cohort,
)
from canidfold.dataset_export import (
    DEFAULT_HF_PRETTY_NAME,
    DEFAULT_HF_REPO_NAME,
    DEFAULT_KAGGLE_SLUG,
    DEFAULT_KAGGLE_SUBTITLE,
    DEFAULT_KAGGLE_TITLE,
    DatasetExportError,
    export_hf_bundle,
    export_kaggle_bundle,
)
from canidfold.foldseek import (
    DEFAULT_DATABASES,
    annotate_structures,
    discover_modelcif_targets,
    validate_databases,
    validate_mode,
)
from canidfold.foldseek import DEFAULT_MAX_CONCURRENCY as FOLDSEEK_DEFAULT_CONCURRENCY
from canidfold.modelcif_packager import ModelCifPackagingError, package_run_to_modelcif
from canidfold.models import (
    AnnotationRunMetadata,
    AuditRunMetadata,
    CanidProteinAudit,
    CohortSelectionCriteria,
    ComputeTier,
    GapReason,
    StructureAnnotation,
)
from canidfold.triage import build_protein_audit
from canidfold.uniprot import fetch_uniprot_entries

logger = logging.getLogger(__name__)
console = Console()
err_console = Console(stderr=True)

app = typer.Typer(
    name="canidfold",
    help="Open-science structural biology gap auditor for the Canidae family (taxonomy_id:9608).",
    no_args_is_help=True,
)

_METADATA_KEY = b"canidfold_metadata"

AUDIT_PARQUET_SCHEMA = pa.schema(
    [
        ("accession", pa.string()),
        ("uniprot_id", pa.string()),
        ("reviewed", pa.bool_()),
        ("protein_name", pa.string()),
        ("gene_name", pa.string()),
        ("organism_name", pa.string()),
        ("taxon_id", pa.int64()),
        ("proteome_ids", pa.list_(pa.string())),
        ("has_uniprot_afdb_xref", pa.bool_()),
        ("is_fragment", pa.bool_()),
        ("sequence", pa.string()),
        ("sequence_length", pa.int64()),
        ("sequence_version", pa.int64()),
        ("sequence_crc64", pa.string()),
        ("last_sequence_update_date", pa.string()),
        ("afdb_http_status", pa.int64()),
        ("afdb_exists", pa.bool_()),
        ("afdb_sequence_matches", pa.bool_()),
        ("afdb_model_id", pa.string()),
        ("afdb_latest_version", pa.int64()),
        ("afdb_sequence_length", pa.int64()),
        ("afdb_error", pa.string()),
        ("non_standard_residues", pa.list_(pa.string())),
        ("gap_reason", pa.string()),
        ("compute_tier", pa.string()),
        ("audited_at", pa.string()),
    ]
)


def _atomic_write_text(target: Path, content: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f"{target.name}.tmp")
    try:
        tmp_path.write_text(content, encoding="utf-8")
        tmp_path.replace(target)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _atomic_write_parquet(target: Path, table: pa.Table) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.with_name(f"{target.name}.tmp")
    try:
        pq.write_table(table, tmp_path)
        tmp_path.replace(target)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _build_manifest_stem(
    taxon_id: int,
    proteome_id: str | None,
    audited_at: datetime,
) -> str:
    ts = audited_at.astimezone(UTC).strftime("%Y%m%dT%H%M%SZ")
    scope = f"taxon{taxon_id}"
    if proteome_id:
        scope = f"{scope}_{proteome_id}"
    return f"canidfold_{scope}_{ts}"


def _records_to_table(
    records: Sequence[CanidProteinAudit],
    metadata: AuditRunMetadata,
) -> pa.Table:
    rows = [rec.model_dump(mode="json") for rec in records]
    meta_bytes = metadata.model_dump_json().encode("utf-8")
    schema = AUDIT_PARQUET_SCHEMA.with_metadata({_METADATA_KEY: meta_bytes})
    if not rows:
        return pa.Table.from_pylist([], schema=schema)
    return pa.Table.from_pylist(rows, schema=schema)


def write_manifest(
    records: Sequence[CanidProteinAudit],
    metadata: AuditRunMetadata,
    out_dir: Path,
    stem: str,
) -> tuple[Path, Path, Path]:
    """Atomically write ``.jsonl``, ``.parquet``, and ``.meta.json`` manifest files."""
    out_dir.mkdir(parents=True, exist_ok=True)
    jsonl_path = out_dir / f"{stem}.jsonl"
    parquet_path = out_dir / f"{stem}.parquet"
    meta_path = out_dir / f"{stem}.meta.json"

    jsonl_lines = [rec.model_dump_json() for rec in records]
    jsonl_content = ("\n".join(jsonl_lines) + "\n") if jsonl_lines else ""
    _atomic_write_text(jsonl_path, jsonl_content)

    table = _records_to_table(records, metadata)
    _atomic_write_parquet(parquet_path, table)

    _atomic_write_text(meta_path, metadata.model_dump_json(indent=2) + "\n")
    return jsonl_path, parquet_path, meta_path


def _load_sibling_metadata(manifest_path: Path) -> AuditRunMetadata | None:
    meta_path = manifest_path.with_suffix(".meta.json")
    if meta_path.is_file():
        return AuditRunMetadata.model_validate_json(meta_path.read_text(encoding="utf-8"))
    return None


def load_manifest(manifest_path: Path) -> tuple[list[CanidProteinAudit], AuditRunMetadata | None]:
    """Load and validate a ``.jsonl`` or ``.parquet`` manifest and optional metadata."""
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
        if _METADATA_KEY in schema_meta:
            raw_meta = schema_meta[_METADATA_KEY].decode("utf-8")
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
        raise ValueError(
            f"Unsupported manifest format {manifest_path.suffix!r}; expected .jsonl or .parquet."
        )

    return records, metadata


def _format_count_table(title: str, key_header: str, counts: Counter[str], total: int) -> Table:
    table = Table(title=title)
    table.add_column(key_header, style="cyan")
    table.add_column("Count", justify="right", style="magenta")
    table.add_column("Percent", justify="right", style="green")
    for key, count in counts.most_common():
        pct = f"{(count / total) * 100:.1f}%" if total > 0 else "0.0%"
        table.add_row(key, str(count), pct)
    return table


def _render_summary(
    records: Sequence[CanidProteinAudit],
    metadata: AuditRunMetadata | None,
) -> None:
    total = len(records)
    if metadata is not None:
        meta_table = Table(title="Audit Run Metadata")
        meta_table.add_column("Field", style="cyan")
        meta_table.add_column("Value")
        meta_table.add_row("audited_at (UTC)", metadata.audited_at.isoformat())
        meta_table.add_row("uniprot_release", metadata.uniprot_release or "n/a")
        meta_table.add_row(
            "uniprot_total_results",
            str(metadata.uniprot_total_results)
            if metadata.uniprot_total_results is not None
            else "n/a",
        )
        meta_table.add_row("exported_count", str(metadata.exported_count))
        meta_table.add_row("query", metadata.query)
        meta_table.add_row("license", metadata.license)
        console.print(meta_table)

    console.print(f"[bold]Total manifest entries:[/bold] {total}")
    if total == 0:
        return

    gap_counts: Counter[str] = Counter(rec.gap_reason.value for rec in records)
    tier_counts: Counter[str] = Counter(rec.compute_tier.value for rec in records)
    org_counts: Counter[str] = Counter(
        f"{rec.organism_name} (taxid:{rec.taxon_id})" for rec in records
    )

    console.print(_format_count_table("Breakdown by Gap Reason", "Gap Reason", gap_counts, total))
    console.print(
        _format_count_table("Breakdown by Compute Tier", "Compute Tier", tier_counts, total)
    )
    console.print(_format_count_table("Breakdown by Organism", "Organism", org_counts, total))

    pilot_candidates = sorted(
        (rec for rec in records if rec.compute_tier == ComputeTier.LOCAL_RTX_3060),
        key=lambda r: (r.sequence_length, r.accession),
    )[:10]
    if pilot_candidates:
        pilot_table = Table(title="Cleanest local_rtx_3060 Pilot Candidates (<= 850 aa)")
        pilot_table.add_column("Accession", style="cyan")
        pilot_table.add_column("Length", justify="right")
        pilot_table.add_column("Organism")
        pilot_table.add_column("Gap Reason")
        pilot_table.add_column("CRC64")
        for rec in pilot_candidates:
            pilot_table.add_row(
                rec.accession,
                str(rec.sequence_length),
                rec.organism_name,
                rec.gap_reason.value,
                rec.sequence_crc64,
            )
        console.print(pilot_table)


def _wrap_sequence(sequence: str, width: int = 80) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def _format_fasta_entry(record: CanidProteinAudit) -> str:
    header = (
        f">{record.accession}|{record.taxon_id}|{record.sequence_version}|{record.sequence_crc64}"
    )
    return f"{header}\n{_wrap_sequence(record.sequence)}"


async def _run_audit_pipeline(
    *,
    taxon_id: int,
    proteome_id: str | None,
    min_len: int | None,
    max_len: int | None,
    limit: int | None,
    only_missing_afdb_xref: bool,
    only_with_afdb_xref: bool = False,
    reviewed_only: bool = False,
    exclude_fragments: bool,
    uncharacterized_only: bool = False,
    concurrency: int,
) -> tuple[list[CanidProteinAudit], AuditRunMetadata]:
    audited_at = datetime.now(UTC)
    fetch_result = await fetch_uniprot_entries(
        taxon_id=taxon_id,
        proteome_id=proteome_id,
        min_len=min_len,
        max_len=max_len,
        limit=limit,
        only_missing_afdb_xref=only_missing_afdb_xref,
        only_with_afdb_xref=only_with_afdb_xref,
        reviewed_only=reviewed_only,
        exclude_fragments=exclude_fragments,
        uncharacterized_only=uncharacterized_only,
    )
    afdb_results = await check_afdb_batch(
        fetch_result.records,
        max_concurrency=concurrency,
    )
    audited_records = [
        build_protein_audit(
            record=rec,
            afdb_result=afdb_results[rec.accession],
            audited_at=audited_at,
        )
        for rec in fetch_result.records
    ]
    metadata = AuditRunMetadata(
        audited_at=audited_at,
        uniprot_release=fetch_result.uniprot_release,
        uniprot_total_results=fetch_result.total_results,
        exported_count=len(audited_records),
        validation_error_count=0,
        query=fetch_result.query,
        taxon_id=taxon_id,
        proteome_id=proteome_id,
        min_length=min_len,
        max_length=max_len,
        exclude_fragments=exclude_fragments,
        limit=limit,
    )
    return audited_records, metadata


@app.command()
def audit(
    taxon: Annotated[int, typer.Option("--taxon", min=1, help="NCBI taxonomy ID.")] = 9608,
    proteome: Annotated[
        str | None,
        typer.Option("--proteome", help="Optional UniProt proteome ID filter (e.g. UP000805418)."),
    ] = None,
    min_len: Annotated[
        int | None,
        typer.Option("--min-len", min=1, help="Minimum sequence length filter."),
    ] = None,
    max_len: Annotated[
        int | None,
        typer.Option("--max-len", min=1, help="Maximum sequence length filter."),
    ] = None,
    limit: Annotated[
        int | None,
        typer.Option("--limit", min=1, help="Optional maximum number of entries to audit."),
    ] = None,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for atomic manifest files."),
    ] = Path("data/manifests"),
    include_afdb_xref: Annotated[
        bool,
        typer.Option(
            "--include-afdb-xref",
            help="Also audit entries that already carry a UniProt AlphaFoldDB cross-reference.",
        ),
    ] = False,
    exclude_fragments: Annotated[
        bool,
        typer.Option(
            "--exclude-fragments",
            help="Filter out fragment entries in UniProtKB query via (fragment:false).",
        ),
    ] = False,
    uncharacterized_only: Annotated[
        bool,
        typer.Option(
            "--uncharacterized-only",
            help="Filter UniProtKB query to entries with (protein_name:Uncharacterized).",
        ),
    ] = False,
    concurrency: Annotated[
        int,
        typer.Option("--concurrency", min=1, help="Maximum concurrent AFDB v6 requests."),
    ] = DEFAULT_MAX_CONCURRENCY,
) -> None:
    """Run a UniProtKB vs AlphaFold DB v6 structural gap audit and write manifests atomically."""
    if min_len is not None and max_len is not None and min_len > max_len:
        err_console.print(f"[red]Error:[/red] --min-len ({min_len}) exceeds --max-len ({max_len}).")
        raise typer.Exit(code=1)

    records, metadata = asyncio.run(
        _run_audit_pipeline(
            taxon_id=taxon,
            proteome_id=proteome,
            min_len=min_len,
            max_len=max_len,
            limit=limit,
            only_missing_afdb_xref=not include_afdb_xref,
            exclude_fragments=exclude_fragments,
            uncharacterized_only=uncharacterized_only,
            concurrency=concurrency,
        )
    )

    stem = _build_manifest_stem(taxon, proteome, metadata.audited_at)
    jsonl_path, parquet_path, meta_path = write_manifest(records, metadata, out_dir, stem)

    if (
        limit is None
        and metadata.uniprot_total_results is not None
        and metadata.exported_count != metadata.uniprot_total_results
    ):
        err_console.print(
            "[yellow]Warning:[/yellow] exported_count "
            f"({metadata.exported_count}) != X-Total-Results ({metadata.uniprot_total_results})."
        )

    console.print(f"[green]Wrote JSONL:[/green] {jsonl_path}")
    console.print(f"[green]Wrote Parquet:[/green] {parquet_path}")
    console.print(f"[green]Wrote Metadata:[/green] {meta_path}")
    _render_summary(records, metadata)


@app.command()
def summarize(
    manifest: Annotated[
        Path,
        typer.Argument(help="Path to a .jsonl or .parquet audit manifest."),
    ],
) -> None:
    """Display Rich breakdowns by gap reason, compute tier, and organism."""
    try:
        records, metadata = load_manifest(manifest)
    except (FileNotFoundError, ValueError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    _render_summary(records, metadata)


@app.command("export-fasta")
def export_fasta(
    manifest: Annotated[
        Path,
        typer.Argument(help="Path to a .jsonl or .parquet audit manifest."),
    ],
    tier: Annotated[
        ComputeTier | None,
        typer.Option("--tier", help="Filter entries to a specific ComputeTier."),
    ] = None,
    limit: Annotated[
        int | None,
        typer.Option("--limit", min=1, help="Maximum number of FASTA entries to export."),
    ] = None,
    out: Annotated[
        Path | None,
        typer.Option("--out", "-o", help="Optional output FASTA file path (atomic write)."),
    ] = None,
    include_quarantined: Annotated[
        bool,
        typer.Option(
            "--include-quarantined",
            help="Explicitly allow exporting quarantine_do_not_fold entries.",
        ),
    ] = False,
) -> None:
    """Export audited entries as FASTA with headers ``acc|taxon|seq_ver|crc64``."""
    if tier == ComputeTier.QUARANTINE_DO_NOT_FOLD and not include_quarantined:
        err_console.print(
            "[red]Error:[/red] Refusing to export quarantine_do_not_fold entries without "
            "--include-quarantined."
        )
        raise typer.Exit(code=1)

    try:
        records, _ = load_manifest(manifest)
    except (FileNotFoundError, ValueError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    filtered: list[CanidProteinAudit] = []
    for rec in records:
        if tier is not None:
            if rec.compute_tier != tier:
                continue
        else:
            if rec.compute_tier == ComputeTier.NONE_ALREADY_MODELED:
                continue
            if rec.compute_tier == ComputeTier.QUARANTINE_DO_NOT_FOLD and not include_quarantined:
                continue
        filtered.append(rec)

    filtered.sort(key=lambda r: (r.sequence_length, r.accession))
    if limit is not None:
        filtered = filtered[:limit]

    fasta_text = "\n".join(_format_fasta_entry(rec) for rec in filtered)
    if fasta_text:
        fasta_text += "\n"

    if out is not None:
        _atomic_write_text(out, fasta_text)
        console.print(f"[green]Exported {len(filtered)} FASTA entries to[/green] {out}")
    else:
        typer.echo(fasta_text, nl=False)


@app.command("package-modelcif")
def package_modelcif(
    run_dir: Annotated[
        Path,
        typer.Option("--run-dir", help="Directory containing LocalColabFold rank-1 outputs."),
    ],
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for validated .cif files and manifest."),
    ],
    manifest: Annotated[
        list[Path] | None,
        typer.Option("--manifest", help="Optional .parquet or .jsonl audit manifest (repeatable)."),
    ] = None,
    fasta: Annotated[
        Path | None,
        typer.Option("--fasta", help="Optional FASTA with acc|taxon|seq_ver|crc64 headers."),
    ] = None,
    software_version: Annotated[
        str | None,
        typer.Option("--software-version", help="Override detected LocalColabFold version."),
    ] = None,
    software_commit: Annotated[
        str | None,
        typer.Option("--software-commit", help="Override detected LocalColabFold git commit."),
    ] = None,
    model_preset: Annotated[
        str | None,
        typer.Option("--model-preset", help="Override detected model preset."),
    ] = None,
    uniprot_release: Annotated[
        str | None,
        typer.Option("--uniprot-release", help="Override UniProt release string."),
    ] = None,
) -> None:
    """Package LocalColabFold rank-1 outputs into validated ModelCIF files and manifest."""
    try:
        mcif_manifest, manifest_out = package_run_to_modelcif(
            run_dir=run_dir,
            out_dir=out_dir,
            manifest_path=manifest,
            fasta_path=fasta,
            software_version=software_version,
            software_commit=software_commit,
            model_preset=model_preset,
            uniprot_release=uniprot_release,
        )
    except (FileNotFoundError, ModelCifPackagingError, ValueError, ValidationError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    table = Table(title="Packaged ModelCIF Targets")
    table.add_column("Target", style="cyan")
    table.add_column("Length", justify="right")
    table.add_column("Mean pLDDT", justify="right")
    table.add_column("pTM", justify="right")
    table.add_column(">=90%", justify="right")
    table.add_column(">=70%", justify="right")
    table.add_column("<50%", justify="right")
    table.add_column("QA Flags")
    table.add_column("CIF File")
    table.add_column("SHA-256 (prefix)")

    for rec in mcif_manifest.targets:
        ptm_str = f"{rec.plddt.ptm:.4f}" if rec.plddt.ptm is not None else "n/a"
        qa_str = ", ".join(rec.qa_flags) if rec.qa_flags else "none"
        table.add_row(
            rec.target,
            str(rec.plddt.residue_count),
            f"{rec.plddt.mean_plddt:.2f}",
            ptm_str,
            f"{rec.plddt.pct_ge_90:.1f}%",
            f"{rec.plddt.pct_ge_70:.1f}%",
            f"{rec.plddt.pct_lt_50:.1f}%",
            qa_str,
            rec.cif_filename,
            rec.cif_sha256[:12],
        )

    console.print(table)
    console.print(
        f"[green]Packaged {mcif_manifest.target_count} ModelCIF file(s) to[/green] {out_dir}"
    )
    console.print(f"[green]Wrote manifest:[/green] {manifest_out}")


@app.command("check-drift")
def check_drift(
    taxon: Annotated[int, typer.Option("--taxon", min=1, help="NCBI taxonomy ID.")] = 9608,
    proteome: Annotated[
        str | None,
        typer.Option("--proteome", help="Optional UniProt proteome ID filter (e.g. UP000805418)."),
    ] = None,
    min_len: Annotated[
        int | None,
        typer.Option("--min-len", min=1, help="Minimum sequence length filter."),
    ] = None,
    max_len: Annotated[
        int | None,
        typer.Option("--max-len", min=1, help="Maximum sequence length filter."),
    ] = None,
    limit: Annotated[
        int | None,
        typer.Option("--limit", min=1, help="Optional maximum number of entries to check."),
    ] = None,
    reviewed_only: Annotated[
        bool,
        typer.Option("--reviewed-only", help="Restrict query to Swiss-Prot reviewed entries."),
    ] = False,
    exclude_fragments: Annotated[
        bool,
        typer.Option(
            "--exclude-fragments",
            help="Filter out fragment entries in UniProtKB query via (fragment:false).",
        ),
    ] = False,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for atomic drift manifest files."),
    ] = Path("data/manifests"),
    drift_only: Annotated[
        bool,
        typer.Option(
            "--drift-only",
            help="Write only drifted or non-matching entries to the output manifest.",
        ),
    ] = False,
    concurrency: Annotated[
        int,
        typer.Option("--concurrency", min=1, help="Maximum concurrent AFDB v6 requests."),
    ] = DEFAULT_MAX_CONCURRENCY,
) -> None:
    """Scan entries WITH ``database:alphafolddb`` for silent AFDB v6 sequence drift."""
    if min_len is not None and max_len is not None and min_len > max_len:
        err_console.print(f"[red]Error:[/red] --min-len ({min_len}) exceeds --max-len ({max_len}).")
        raise typer.Exit(code=1)

    records, metadata = asyncio.run(
        _run_audit_pipeline(
            taxon_id=taxon,
            proteome_id=proteome,
            min_len=min_len,
            max_len=max_len,
            limit=limit,
            only_missing_afdb_xref=False,
            only_with_afdb_xref=True,
            reviewed_only=reviewed_only,
            exclude_fragments=exclude_fragments,
            concurrency=concurrency,
        )
    )

    checked = len(records)
    already_modeled = sum(1 for r in records if r.gap_reason == GapReason.ALREADY_MODELED)
    drifted_recs = [r for r in records if r.gap_reason == GapReason.SEQUENCE_DRIFT_STALE_AFDB]
    missing_xref = sum(1 for r in records if r.afdb_http_status == 404)
    afdb_errors = sum(1 for r in records if r.gap_reason == GapReason.AFDB_API_ERROR)
    drift_rate_pct = (len(drifted_recs) / checked * 100.0) if checked > 0 else 0.0

    to_write = (
        [r for r in records if r.gap_reason != GapReason.ALREADY_MODELED]
        if drift_only
        else records
    )
    export_meta = metadata.model_copy(update={"exported_count": len(to_write)})

    ts = metadata.audited_at.astimezone(UTC).strftime("%Y%m%dT%H%M%SZ")
    scope = f"taxon{taxon}"
    if proteome:
        scope = f"{scope}_{proteome}"
    stem = f"canidfold_drift_{scope}_{ts}"
    jsonl_path, parquet_path, meta_path = write_manifest(to_write, export_meta, out_dir, stem)

    console.print(f"[green]Wrote JSONL:[/green] {jsonl_path}")
    console.print(f"[green]Wrote Parquet:[/green] {parquet_path}")
    console.print(f"[green]Wrote Metadata:[/green] {meta_path}")

    stats = Table(title="AFDB v6 Sequence-Drift Summary")
    stats.add_column("Metric", style="cyan")
    stats.add_column("Value", justify="right")
    stats.add_row("uniprot_release", metadata.uniprot_release or "n/a")
    stats.add_row("checked", str(checked))
    stats.add_row("already_modeled (exact match)", str(already_modeled))
    stats.add_row("drifted (sequence_drift_stale_afdb)", str(len(drifted_recs)))
    stats.add_row("missing_despite_xref (HTTP 404)", str(missing_xref))
    stats.add_row("afdb_errors", str(afdb_errors))
    stats.add_row("drift_rate_pct", f"{drift_rate_pct:.2f}%")
    stats.add_row("exported_count", str(len(to_write)))
    console.print(stats)

    if drifted_recs:
        drift_table = Table(title="Drifted Entries (Stale AFDB v6 Sequence)")
        drift_table.add_column("Accession", style="cyan", no_wrap=True)
        drift_table.add_column("Gene")
        drift_table.add_column("UniProt Len", justify="right")
        drift_table.add_column("AFDB Len", justify="right")
        drift_table.add_column("AFDB Ver", justify="right")
        drift_table.add_column("Compute Tier")
        drift_table.add_column("Last Seq Update")
        for rec in drifted_recs:
            drift_table.add_row(
                rec.accession,
                rec.gene_name or "—",
                str(rec.sequence_length),
                str(rec.afdb_sequence_length) if rec.afdb_sequence_length is not None else "n/a",
                str(rec.afdb_latest_version) if rec.afdb_latest_version is not None else "n/a",
                rec.compute_tier.value,
                rec.last_sequence_update_date.isoformat(),
            )
        console.print(drift_table)


@app.command("select-cohort")
def select_cohort(
    manifest: Annotated[
        list[Path],
        typer.Option(
            "--manifest",
            help="Input .parquet or .jsonl audit manifest (repeatable).",
        ),
    ],
    count: Annotated[
        int,
        typer.Option("--count", min=1, help="Target number of pilot cohort entries."),
    ] = 20,
    tier: Annotated[
        ComputeTier,
        typer.Option("--tier", help="Target ComputeTier to curate."),
    ] = ComputeTier.LOCAL_RTX_3060,
    min_len: Annotated[
        int,
        typer.Option("--min-len", min=16, help="Minimum sequence length."),
    ] = 200,
    max_len: Annotated[
        int,
        typer.Option("--max-len", min=16, help="Maximum sequence length."),
    ] = 850,
    exclude: Annotated[
        str | None,
        typer.Option("--exclude", help="Comma-separated accessions to exclude."),
    ] = None,
    exclude_modelcif: Annotated[
        list[Path] | None,
        typer.Option(
            "--exclude-modelcif",
            help="Exclude targets present in a modelcif_manifest.json (repeatable).",
        ),
    ] = None,
    dedupe_genes: Annotated[
        bool,
        typer.Option("--dedupe-genes/--no-dedupe-genes", help="Deduplicate by (taxon_id, gene)."),
    ] = True,
    require_gene: Annotated[
        bool,
        typer.Option("--require-gene/--no-require-gene", help="Require a non-empty gene symbol."),
    ] = True,
    exclude_uncharacterized: Annotated[
        bool,
        typer.Option(
            "--exclude-uncharacterized/--include-uncharacterized",
            help="Exclude uncharacterized/hypothetical/unnamed protein descriptions.",
        ),
    ] = True,
    uncharacterized_only: Annotated[
        bool,
        typer.Option(
            "--uncharacterized-only",
            help="Select only uncharacterized/hypothetical/unnamed entries (implies "
            "--include-uncharacterized, --no-require-gene, --include-loc).",
        ),
    ] = False,
    exclude_loc: Annotated[
        bool,
        typer.Option(
            "--exclude-loc/--include-loc",
            help="Exclude placeholder LOC<digits> gene symbols.",
        ),
    ] = True,
    balance_species: Annotated[
        bool,
        typer.Option(
            "--balance-species/--no-balance-species",
            help="Round-robin balance selected targets across taxon IDs.",
        ),
    ] = True,
    stratify_length: Annotated[
        bool,
        typer.Option(
            "--stratify-length/--no-stratify-length",
            help="Round-robin stratify selected targets across length buckets.",
        ),
    ] = True,
    out_fasta: Annotated[
        Path | None,
        typer.Option("--out-fasta", help="Optional output FASTA path (atomic write)."),
    ] = None,
    out_cohort: Annotated[
        Path | None,
        typer.Option("--out-cohort", help="Optional output cohort JSON manifest path."),
    ] = None,
) -> None:
    """Deterministically curate a balanced, deduplicated pilot folding cohort."""
    try:
        excluded_list: list[str] = []
        if exclude:
            excluded_list.extend(item.strip() for item in exclude.split(",") if item.strip())
        if exclude_modelcif:
            excluded_list.extend(load_excluded_from_modelcif(exclude_modelcif))

        criteria = CohortSelectionCriteria(
            target_count=count,
            tier=tier,
            min_len=min_len,
            max_len=max_len,
            dedupe_genes=dedupe_genes,
            require_gene_name=False if uncharacterized_only else require_gene,
            exclude_uncharacterized=False if uncharacterized_only else exclude_uncharacterized,
            uncharacterized_only=uncharacterized_only,
            exclude_loc_genes=False if uncharacterized_only else exclude_loc,
            balance_by_organism=balance_species,
            stratify_by_length=stratify_length,
            excluded_accessions=sorted(set(excluded_list)),
        )
        cohort_manifest, _ = select_pilot_cohort(
            manifest_paths=manifest,
            criteria=criteria,
            out_fasta=out_fasta,
            out_cohort=out_cohort,
        )
    except (FileNotFoundError, CohortSelectionError, ValueError, ValidationError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    funnel_table = Table(title="Cohort Selection Funnel")
    funnel_table.add_column("Stage", style="cyan")
    funnel_table.add_column("Count", justify="right", style="magenta")
    for stage, stage_count in cohort_manifest.funnel.items():
        funnel_table.add_row(stage, str(stage_count))
    console.print(funnel_table)

    cohort_table = Table(title=f"Selected Pilot Cohort ({cohort_manifest.selected_count} entries)")
    cohort_table.add_column("Accession", style="cyan", no_wrap=True)
    cohort_table.add_column("Gene")
    cohort_table.add_column("Len", justify="right")
    cohort_table.add_column("Bucket")
    cohort_table.add_column("Taxon", justify="right")
    cohort_table.add_column("Reviewed")
    cohort_table.add_column("Gap Reason")
    cohort_table.add_column("Protein Name")
    for entry in cohort_manifest.entries:
        cohort_table.add_row(
            entry.accession,
            entry.gene_name or "—",
            str(entry.sequence_length),
            entry.length_bucket,
            str(entry.taxon_id),
            "yes" if entry.reviewed else "no",
            entry.gap_reason.value,
            (entry.protein_name or "")[:48],
        )
    console.print(cohort_table)

    if out_fasta is not None:
        console.print(
            f"[green]Wrote FASTA:[/green] {out_fasta} "
            f"(SHA-256: {cohort_manifest.fasta_sha256})"
        )
    if out_cohort is not None:
        console.print(f"[green]Wrote cohort manifest:[/green] {out_cohort}")


@app.command("export-kaggle")
def export_kaggle(
    owner: Annotated[
        str,
        typer.Option("--owner", help="Kaggle username owning the target dataset."),
    ],
    slug: Annotated[
        str,
        typer.Option("--slug", help="Kaggle dataset URL slug (6-50 lowercase chars/hyphens)."),
    ] = DEFAULT_KAGGLE_SLUG,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Dedicated staging directory (outside active run dirs)."),
    ] = Path("dist/kaggle-export"),
    repo_root: Annotated[
        Path,
        typer.Option("--repo-root", help="Repository root containing LICENSE/DATA_LICENSE."),
    ] = Path("."),
    manifests_dir: Annotated[
        Path,
        typer.Option("--manifests-dir", help="Directory containing .parquet/.meta.json manifests."),
    ] = Path("data/manifests"),
    modelcif_dir: Annotated[
        Path,
        typer.Option(
            "--modelcif-dir",
            help="Directory containing validated ModelCIF batch folders.",
        ),
    ] = Path("data/modelcif"),
    fasta_dir: Annotated[
        Path,
        typer.Option("--fasta-dir", help="Directory containing provenance-pinned .fasta files."),
    ] = Path("data/fasta"),
    annotations_dir: Annotated[
        Path | None,
        typer.Option(
            "--annotations-dir",
            help="Directory containing Foldseek annotation .parquet/.meta.json files "
            "(default: <repo-root>/data/annotations).",
        ),
    ] = None,
    batch: Annotated[
        list[str] | None,
        typer.Option("--batch", help="Optional ModelCIF batch subdirectory name (repeatable)."),
    ] = None,
    title: Annotated[
        str,
        typer.Option("--title", help="Kaggle dataset title (6-50 chars)."),
    ] = DEFAULT_KAGGLE_TITLE,
    subtitle: Annotated[
        str,
        typer.Option("--subtitle", help="Kaggle dataset subtitle (20-80 chars)."),
    ] = DEFAULT_KAGGLE_SUBTITLE,
    include_jsonl: Annotated[
        bool,
        typer.Option("--include-jsonl", help="Also copy raw .jsonl audit manifests."),
    ] = False,
    force: Annotated[
        bool,
        typer.Option("--force", help="Allow overwriting a non-empty --out-dir without metadata."),
    ] = False,
) -> None:
    """Stage a sanitized, checksummed Kaggle dataset bundle with ``dataset-metadata.json``."""
    try:
        metadata, bundle = export_kaggle_bundle(
            owner=owner,
            slug=slug,
            out_dir=out_dir,
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
            annotations_dir=annotations_dir,
            batches=batch,
            title=title,
            subtitle=subtitle,
            include_jsonl=include_jsonl,
            force=force,
        )
    except (FileNotFoundError, DatasetExportError, ValueError, ValidationError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    summary = Table(title="Kaggle Export Bundle Summary")
    summary.add_column("Field", style="cyan")
    summary.add_column("Value")
    summary.add_row("dataset_id", metadata.id)
    summary.add_row("license", bundle.license)
    summary.add_row(
        "uniprot_releases",
        ", ".join(bundle.uniprot_releases) if bundle.uniprot_releases else "n/a",
    )
    summary.add_row("parquet_files", str(bundle.parquet_count))
    summary.add_row("annotation_parquets", str(bundle.annotation_parquet_count))
    summary.add_row("fasta_files", str(bundle.fasta_count))
    summary.add_row(
        "modelcif_batches",
        ", ".join(bundle.modelcif_batches) if bundle.modelcif_batches else "none",
    )
    summary.add_row("modelcif_targets", str(bundle.modelcif_target_count))
    summary.add_row("file_count", str(bundle.file_count))
    summary.add_row("total_bytes", f"{bundle.total_bytes:,}")
    console.print(summary)
    console.print(f"[green]Staged Kaggle bundle to:[/green] {out_dir}")
    console.print(
        f"[bold]Upload command:[/bold] kaggle datasets create -p {out_dir} --dir-mode zip"
    )


@app.command("export-hf")
def export_hf(
    owner: Annotated[
        str,
        typer.Option("--owner", help="Hugging Face username or org owning the dataset repo."),
    ],
    repo_name: Annotated[
        str,
        typer.Option("--repo-name", help="Hugging Face dataset repository name."),
    ] = DEFAULT_HF_REPO_NAME,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Dedicated staging directory (outside active run dirs)."),
    ] = Path("dist/hf-export"),
    repo_root: Annotated[
        Path,
        typer.Option("--repo-root", help="Repository root containing LICENSE/DATA_LICENSE."),
    ] = Path("."),
    manifests_dir: Annotated[
        Path,
        typer.Option("--manifests-dir", help="Directory containing .parquet/.meta.json manifests."),
    ] = Path("data/manifests"),
    modelcif_dir: Annotated[
        Path,
        typer.Option(
            "--modelcif-dir",
            help="Directory containing validated ModelCIF batch folders.",
        ),
    ] = Path("data/modelcif"),
    fasta_dir: Annotated[
        Path,
        typer.Option("--fasta-dir", help="Directory containing provenance-pinned .fasta files."),
    ] = Path("data/fasta"),
    annotations_dir: Annotated[
        Path | None,
        typer.Option(
            "--annotations-dir",
            help="Directory containing Foldseek annotation .parquet/.meta.json files "
            "(default: <repo-root>/data/annotations).",
        ),
    ] = None,
    batch: Annotated[
        list[str] | None,
        typer.Option("--batch", help="Optional ModelCIF batch subdirectory name (repeatable)."),
    ] = None,
    pretty_name: Annotated[
        str,
        typer.Option("--pretty-name", help="Dataset display title in HF README.md frontmatter."),
    ] = DEFAULT_HF_PRETTY_NAME,
    include_jsonl: Annotated[
        bool,
        typer.Option("--include-jsonl", help="Also copy raw .jsonl audit manifests."),
    ] = False,
    force: Annotated[
        bool,
        typer.Option("--force", help="Allow overwriting a non-empty --out-dir without card."),
    ] = False,
) -> None:
    """Stage a sanitized, checksummed Hugging Face dataset bundle with Dataset Card README.md."""
    try:
        card_meta, bundle = export_hf_bundle(
            owner=owner,
            repo_name=repo_name,
            out_dir=out_dir,
            repo_root=repo_root,
            manifests_dir=manifests_dir,
            modelcif_dir=modelcif_dir,
            fasta_dir=fasta_dir,
            annotations_dir=annotations_dir,
            batches=batch,
            pretty_name=pretty_name,
            include_jsonl=include_jsonl,
            force=force,
        )
    except (FileNotFoundError, DatasetExportError, ValueError, ValidationError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    summary = Table(title="Hugging Face Export Bundle Summary")
    summary.add_column("Field", style="cyan")
    summary.add_column("Value")
    summary.add_row("repo_id", card_meta.repo_id)
    summary.add_row("license", card_meta.license)
    summary.add_row(
        "uniprot_releases",
        ", ".join(bundle.uniprot_releases) if bundle.uniprot_releases else "n/a",
    )
    summary.add_row("parquet_configs", str(len(card_meta.configs)))
    summary.add_row("parquet_files", str(bundle.parquet_count))
    summary.add_row("annotation_parquets", str(bundle.annotation_parquet_count))
    summary.add_row("fasta_files", str(bundle.fasta_count))
    summary.add_row(
        "modelcif_batches",
        ", ".join(bundle.modelcif_batches) if bundle.modelcif_batches else "none",
    )
    summary.add_row("modelcif_targets", str(bundle.modelcif_target_count))
    summary.add_row("file_count", str(bundle.file_count))
    summary.add_row("total_bytes", f"{bundle.total_bytes:,}")
    console.print(summary)
    console.print(f"[green]Staged Hugging Face bundle to:[/green] {out_dir}")
    console.print(
        f"[bold]Upload command:[/bold] hf upload {card_meta.repo_id} {out_dir} . "
        "--repo-type dataset"
    )


ANNOTATION_PARQUET_SCHEMA = pa.schema(
    [
        ("target", pa.string()),
        ("accession", pa.string()),
        ("organism_name", pa.string()),
        ("taxon_id", pa.int64()),
        ("gene_name", pa.string()),
        ("protein_name", pa.string()),
        ("reviewed", pa.bool_()),
        ("sequence_version", pa.int64()),
        ("sequence_crc64", pa.string()),
        ("cif_filename", pa.string()),
        ("cif_sha256", pa.string()),
        ("mean_plddt", pa.float64()),
        ("low_plddt_warning", pa.bool_()),
        ("backend", pa.string()),
        ("mode", pa.string()),
        ("databases", pa.list_(pa.string())),
        ("ticket_id", pa.string()),
        ("queried_at", pa.string()),
        ("hit_count", pa.int64()),
        ("top_hit_database", pa.string()),
        ("top_hit_target", pa.string()),
        ("top_hit_prob", pa.float64()),
        ("top_hit_evalue", pa.float64()),
        ("top_hit_q_cov", pa.float64()),
        ("top_hit_aln_tmscore", pa.float64()),
        ("hits_json", pa.string()),
        ("error", pa.string()),
    ]
)


def _annotations_to_table(
    records: Sequence[StructureAnnotation],
    metadata: AnnotationRunMetadata,
) -> pa.Table:
    rows: list[dict[str, object]] = []
    for rec in records:
        row = rec.model_dump(mode="json")
        hits_list = row.pop("hits")
        row["hits_json"] = json.dumps(hits_list)
        rows.append(row)
    meta_bytes = metadata.model_dump_json().encode("utf-8")
    schema = ANNOTATION_PARQUET_SCHEMA.with_metadata({_METADATA_KEY: meta_bytes})
    if not rows:
        return pa.Table.from_pylist([], schema=schema)
    return pa.Table.from_pylist(rows, schema=schema)


def write_annotations(
    records: Sequence[StructureAnnotation],
    metadata: AnnotationRunMetadata,
    out_dir: Path,
    stem: str,
) -> tuple[Path, Path, Path]:
    """Atomically write ``.jsonl``, ``.parquet``, and ``.meta.json`` annotation files."""
    out_dir.mkdir(parents=True, exist_ok=True)
    jsonl_path = out_dir / f"{stem}.jsonl"
    parquet_path = out_dir / f"{stem}.parquet"
    meta_path = out_dir / f"{stem}.meta.json"

    jsonl_lines = [rec.model_dump_json() for rec in records]
    jsonl_content = ("\n".join(jsonl_lines) + "\n") if jsonl_lines else ""
    _atomic_write_text(jsonl_path, jsonl_content)

    table = _annotations_to_table(records, metadata)
    _atomic_write_parquet(parquet_path, table)

    _atomic_write_text(meta_path, metadata.model_dump_json(indent=2) + "\n")
    return jsonl_path, parquet_path, meta_path


def _truncate_text(text: str, max_len: int = 44) -> str:
    if len(text) <= max_len:
        return text
    return text[: max_len - 3] + "..."


def _render_annotations_table(records: Sequence[StructureAnnotation]) -> None:
    table = Table(title="Foldseek Structural Annotation Summary")
    table.add_column("Target", style="cyan")
    table.add_column("Organism")
    table.add_column("Gene")
    table.add_column("Mean pLDDT", justify="right")
    table.add_column("Top DB")
    table.add_column("Top Hit")
    table.add_column("Prob", justify="right")
    table.add_column("E-value", justify="right")
    table.add_column("Q-Cov", justify="right")
    table.add_column("TM-score", justify="right")

    for rec in records:
        if rec.mean_plddt is None:
            plddt_str = "n/a"
        elif rec.low_plddt_warning:
            plddt_str = f"[yellow]{rec.mean_plddt:.2f} (!)[/yellow]"
        else:
            plddt_str = f"{rec.mean_plddt:.2f}"

        if rec.error:
            top_db = "[red]ERROR[/red]"
            top_hit = _truncate_text(rec.error, 44)
        else:
            top_db = rec.top_hit_database or "-"
            top_hit = _truncate_text(rec.top_hit_target, 44) if rec.top_hit_target else "no hits"

        prob_str = f"{rec.top_hit_prob:.3f}" if rec.top_hit_prob is not None else "-"
        eval_str = f"{rec.top_hit_evalue:.2e}" if rec.top_hit_evalue is not None else "-"
        qcov_str = f"{rec.top_hit_q_cov * 100:.1f}%" if rec.top_hit_q_cov is not None else "-"
        tm_str = f"{rec.top_hit_aln_tmscore:.3f}" if rec.top_hit_aln_tmscore is not None else "-"

        table.add_row(
            rec.target,
            rec.organism_name or "-",
            rec.gene_name or "-",
            plddt_str,
            top_db,
            top_hit,
            prob_str,
            eval_str,
            qcov_str,
            tm_str,
        )
    console.print(table)


@app.command("annotate")
def annotate(
    inputs: Annotated[
        list[Path],
        typer.Option(
            "--input",
            "-i",
            help="ModelCIF directory, modelcif_manifest.json folder, or .cif/.mmcif/.pdb file.",
        ),
    ],
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for annotation files."),
    ] = Path("data/annotations"),
    stem: Annotated[
        str | None,
        typer.Option("--stem", help="Optional output filename stem."),
    ] = None,
    databases: Annotated[
        list[str] | None,
        typer.Option(
            "--db",
            help="Foldseek target database (repeatable; default: pdb100, afdb_swissprot).",
        ),
    ] = None,
    mode: Annotated[
        str,
        typer.Option("--mode", help="Foldseek search mode: 3diaa or tmalign."),
    ] = "3diaa",
    top_k: Annotated[
        int,
        typer.Option("--top-k", min=1, max=100, help="Top ranked hits to keep per database."),
    ] = 10,
    concurrency: Annotated[
        int,
        typer.Option("--concurrency", min=1, max=5, help="Max concurrent Foldseek jobs."),
    ] = FOLDSEEK_DEFAULT_CONCURRENCY,
    poll_interval: Annotated[
        float,
        typer.Option("--poll-interval", min=0.1, help="Seconds between Foldseek polls."),
    ] = 3.0,
    timeout: Annotated[
        float,
        typer.Option("--timeout", min=1.0, help="Per-target Foldseek timeout in seconds."),
    ] = 300.0,
    raw_dir: Annotated[
        Path | None,
        typer.Option("--raw-dir", help="Optional directory to write raw Foldseek JSON responses."),
    ] = None,
) -> None:
    """Query Foldseek Web API with ModelCIF structures to infer structural & functional homologs."""
    try:
        selected_dbs = validate_databases(databases if databases else list(DEFAULT_DATABASES))
        selected_mode = validate_mode(mode)
        targets = discover_modelcif_targets(inputs)
    except (FileNotFoundError, ValueError, ValidationError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    console.print(
        f"Querying Foldseek ({selected_mode}) for {len(targets)} structure(s) "
        f"against {', '.join(selected_dbs)} (concurrency={concurrency})..."
    )

    records = asyncio.run(
        annotate_structures(
            targets,
            databases=selected_dbs,
            mode=selected_mode,
            top_k=top_k,
            max_concurrency=concurrency,
            poll_interval_seconds=poll_interval,
            timeout_seconds=timeout,
            raw_dir=raw_dir,
        )
    )

    annotated_at = datetime.now(UTC)
    resolved_stem = stem or f"canidfold_annotations_{annotated_at.strftime('%Y%m%dT%H%M%SZ')}"
    error_count = sum(1 for rec in records if rec.error is not None)
    metadata = AnnotationRunMetadata(
        annotated_at=annotated_at,
        backend="foldseek_api",
        mode=selected_mode,
        databases=selected_dbs,
        top_k=top_k,
        input_count=len(targets),
        annotated_count=len(records) - error_count,
        error_count=error_count,
    )
    jsonl_path, parquet_path, meta_path = write_annotations(
        records, metadata, out_dir, resolved_stem
    )

    _render_annotations_table(records)
    console.print(f"[green]Wrote JSONL:[/green] {jsonl_path}")
    console.print(f"[green]Wrote Parquet:[/green] {parquet_path}")
    console.print(f"[green]Wrote Meta:[/green] {meta_path}")
    if error_count > 0:
        err_console.print(
            f"[yellow]Warning:[/yellow] {error_count}/{len(records)} target(s) failed Foldseek "
            "annotation; inspect `error` field in the output manifest."
        )
