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
from canidfold.modelcif_packager import ModelCifPackagingError, package_run_to_modelcif
from canidfold.models import AuditRunMetadata, CanidProteinAudit, ComputeTier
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
    exclude_fragments: bool,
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
        exclude_fragments=exclude_fragments,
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
        Path | None,
        typer.Option("--manifest", help="Optional .parquet or .jsonl audit manifest."),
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
