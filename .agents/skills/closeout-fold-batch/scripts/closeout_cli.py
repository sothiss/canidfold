# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Offline CLI helper for closing out LocalColabFold folding batches.

Subcommands:
  inspect-run      Verify rank-1 PDB + score JSON, compute pLDDT/pTM & SHA-256.
  check-assets     Validate Mol* PNG renders (magic bytes, 1 MB warn, 5 MB cap).
  hygiene-scan     Scan docs/scripts/README for leaks, CRLF, and +x mode.
  render-snippets  Render Markdown blocks for RUN_LOG, JOURNAL, and README.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
BINARY_EXTENSIONS = {
    ".png",
    ".jpg",
    ".jpeg",
    ".gif",
    ".webp",
    ".parquet",
    ".pdf",
    ".zip",
    ".gz",
    ".pyc",
}

RELAXED_PDB_RE = re.compile(r"^(.+)_relaxed_rank_001_.*\.pdb$")
UNRELAXED_PDB_RE = re.compile(r"^(.+)_unrelaxed_rank_001_.*\.pdb$")
SCORES_JSON_RE = re.compile(r"^(.+)_scores_rank_001_.*\.json$")

HYGIENE_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("windows_user_path", re.compile(r"C:\\Users", re.IGNORECASE)),
    ("wsl_windows_user_path", re.compile(r"/mnt/c/Users", re.IGNORECASE)),
    ("serial_marker", re.compile(r"\bserial\b", re.IGNORECASE)),
    ("sn_marker", re.compile(r"\bS/N\b", re.IGNORECASE)),
    ("cpuz_marker", re.compile(r"CPU-Z", re.IGNORECASE)),
    (
        "uuid",
        re.compile(
            r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b",
            re.IGNORECASE,
        ),
    ),
]


def _write_json(data: dict, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def _write_text(text: str, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(text, encoding="utf-8")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_fasta(fasta_path: Path) -> dict[str, dict[str, str | int]]:
    entries: dict[str, dict[str, str | int]] = {}
    current_acc: str | None = None
    current_header = ""
    seq_parts: list[str] = []

    def _flush() -> None:
        if current_acc is not None:
            sequence = "".join(seq_parts)
            entries[current_acc] = {
                "header": current_header,
                "length": len(sequence),
            }

    for raw_line in fasta_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            current_header = line[1:].strip()
            current_acc = current_header.split("|", 1)[0].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line)
    _flush()
    return entries


def _extract_ca_plddts(pdb_path: Path) -> list[float]:
    seen: set[tuple[str, str, str]] = set()
    plddts: list[float] = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  ") or len(line) < 66:
            continue
        if line[12:16].strip() != "CA":
            continue
        altloc = line[16].strip()
        if altloc not in {"", "A"}:
            continue
        key = (line[21], line[22:26].strip(), line[26].strip())
        if key in seen:
            continue
        seen.add(key)
        plddts.append(float(line[60:66].strip()))
    return plddts


def _discover_run_files(
    run_dir: Path,
) -> tuple[dict[str, Path], dict[str, Path], dict[str, Path]]:
    relaxed: dict[str, Path] = {}
    unrelaxed: dict[str, Path] = {}
    scores: dict[str, Path] = {}
    for entry in sorted(run_dir.iterdir()):
        if not entry.is_file():
            continue
        name = entry.name
        if match := RELAXED_PDB_RE.match(name):
            relaxed.setdefault(match.group(1), entry)
        elif match := UNRELAXED_PDB_RE.match(name):
            unrelaxed.setdefault(match.group(1), entry)
        elif match := SCORES_JSON_RE.match(name):
            scores.setdefault(match.group(1), entry)
    return relaxed, unrelaxed, scores


def cmd_inspect_run(args: argparse.Namespace) -> int:
    run_dir = Path(args.run_dir)
    output_path = Path(args.output)
    if not run_dir.is_dir():
        payload = {
            "status": "error",
            "batch_id": args.batch_id,
            "errors": [f"Run directory not found: {run_dir}"],
            "targets": [],
        }
        _write_json(payload, output_path)
        print(f"Error: Run directory not found. Report written to: {output_path}", file=sys.stderr)
        return 1

    fasta_map: dict[str, dict[str, str | int]] = {}
    if args.fasta:
        fasta_path = Path(args.fasta)
        if not fasta_path.is_file():
            payload = {
                "status": "error",
                "batch_id": args.batch_id,
                "errors": [f"FASTA file not found: {fasta_path}"],
                "targets": [],
            }
            _write_json(payload, output_path)
            print(f"Error: FASTA not found. Report written to: {output_path}", file=sys.stderr)
            return 1
        fasta_map = _parse_fasta(fasta_path)

    relaxed, unrelaxed, scores = _discover_run_files(run_dir)
    target_set: set[str] = set(relaxed) | set(unrelaxed) | set(scores) | set(fasta_map)
    if args.targets:
        target_set |= {t.strip() for t in args.targets.split(",") if t.strip()}

    if not target_set:
        payload = {
            "status": "error",
            "batch_id": args.batch_id,
            "errors": [f"No rank-1 PDB/score files found in {run_dir}"],
            "targets": [],
        }
        _write_json(payload, output_path)
        print(f"Error: No targets found. Report written to: {output_path}", file=sys.stderr)
        return 1

    errors: list[str] = []
    targets_out: list[dict] = []

    for target in sorted(target_set):
        pdb_path = relaxed.get(target) or unrelaxed.get(target)
        is_relaxed = target in relaxed
        score_path = scores.get(target)

        if pdb_path is None:
            errors.append(f"{target}: missing rank-1 PDB file")
            continue
        if score_path is None:
            errors.append(f"{target}: missing *_scores_rank_001_*.json file")
            continue

        try:
            plddts = _extract_ca_plddts(pdb_path)
        except (OSError, ValueError) as exc:
            errors.append(f"{target}: failed parsing PDB {pdb_path.name}: {exc}")
            continue
        if not plddts:
            errors.append(f"{target}: no ATOM CA records found in {pdb_path.name}")
            continue

        try:
            score_data = json.loads(score_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            errors.append(f"{target}: failed parsing JSON {score_path.name}: {exc}")
            continue

        count = len(plddts)
        mean_plddt = round(sum(plddts) / count, 2)
        pct_ge_90 = round(100.0 * sum(1 for v in plddts if v >= 90.0) / count, 1)
        pct_ge_70 = round(100.0 * sum(1 for v in plddts if v >= 70.0) / count, 1)
        pct_lt_50 = round(100.0 * sum(1 for v in plddts if v < 50.0) / count, 1)

        raw_ptm = score_data.get("ptm")
        ptm = round(float(raw_ptm), 3) if isinstance(raw_ptm, (int, float)) else None

        qa_flags: list[str] = []
        if not is_relaxed:
            qa_flags.append("unrelaxed_only")
        if mean_plddt < 70.0:
            qa_flags.append("low_mean_plddt")
        if pct_lt_50 > 30.0:
            qa_flags.append("high_disorder")

        fasta_info = fasta_map.get(target)
        provenance_header = str(fasta_info["header"]) if fasta_info else target
        fasta_length = int(fasta_info["length"]) if fasta_info else None
        if fasta_length is not None and fasta_length != count:
            qa_flags.append("length_mismatch")

        targets_out.append(
            {
                "target": target,
                "provenance_header": provenance_header,
                "pdb_filename": pdb_path.name,
                "score_filename": score_path.name,
                "is_relaxed": is_relaxed,
                "residue_count": count,
                "fasta_length": fasta_length,
                "mean_plddt": mean_plddt,
                "ptm": ptm,
                "pct_ge_90": pct_ge_90,
                "pct_ge_70": pct_ge_70,
                "pct_lt_50": pct_lt_50,
                "sha256": _sha256_file(pdb_path),
                "qa_flags": qa_flags,
            }
        )

    status = "error" if errors else "ok"
    payload = {
        "status": status,
        "batch_id": args.batch_id,
        "software": args.software,
        "commit": args.commit,
        "flags": args.flags,
        "errors": errors,
        "targets": targets_out,
    }
    _write_json(payload, output_path)

    if errors:
        print(
            f"Error: inspect-run failed ({len(errors)} error(s)). Report written to: {output_path}",
            file=sys.stderr,
        )
        return 1

    print(f"Success! Inspected {len(targets_out)} target(s). Report written to: {output_path}")
    return 0


def cmd_check_assets(args: argparse.Namespace) -> int:
    inspect_data = json.loads(Path(args.inspect_json).read_text(encoding="utf-8"))
    assets_dir = Path(args.assets_dir)
    output_path = Path(args.output)
    warn_bytes = int(args.warn_mb * 1024 * 1024)
    max_bytes = int(args.max_mb * 1024 * 1024)

    errors: list[str] = []
    warnings: list[str] = []
    assets_out: list[dict] = []

    for item in inspect_data.get("targets", []):
        target = item["target"]
        png_path = assets_dir / f"{target.lower()}_plddt.png"
        if not png_path.is_file():
            if args.skip_images:
                warnings.append(f"{target}: missing {png_path.name} (skipped via --skip-images)")
                assets_out.append(
                    {
                        "target": target,
                        "filename": png_path.name,
                        "exists": False,
                        "bytes": 0,
                        "valid_png": False,
                        "status": "skipped",
                    }
                )
            else:
                errors.append(f"{target}: missing required render {png_path.name}")
                assets_out.append(
                    {
                        "target": target,
                        "filename": png_path.name,
                        "exists": False,
                        "bytes": 0,
                        "valid_png": False,
                        "status": "missing_image",
                    }
                )
            continue

        size_bytes = png_path.stat().st_size
        with png_path.open("rb") as fh:
            header = fh.read(len(PNG_SIGNATURE))
        valid_png = header == PNG_SIGNATURE

        status = "ok"
        if not valid_png:
            errors.append(f"{target}: {png_path.name} does not have a valid PNG header")
            status = "invalid_png_header"
        elif size_bytes > max_bytes:
            errors.append(
                f"{target}: {png_path.name} is {size_bytes} bytes (> {args.max_mb} MB ceiling)"
            )
            status = "exceeds_max_size"
        elif size_bytes > warn_bytes:
            warnings.append(
                f"{target}: {png_path.name} is {size_bytes} bytes (> {args.warn_mb} MB warning)"
            )
            status = "exceeds_warn_size"

        assets_out.append(
            {
                "target": target,
                "filename": png_path.name,
                "exists": True,
                "bytes": size_bytes,
                "valid_png": valid_png,
                "status": status,
            }
        )

    payload = {
        "status": "error" if errors else "ok",
        "warn_mb": args.warn_mb,
        "max_mb": args.max_mb,
        "skip_images": bool(args.skip_images),
        "errors": errors,
        "warnings": warnings,
        "assets": assets_out,
    }
    _write_json(payload, output_path)

    if errors:
        print(
            f"Error: check-assets failed ({len(errors)} error(s)). "
            f"Report written to: {output_path}",
            file=sys.stderr,
        )
        return 1

    print(
        f"Success! Checked {len(assets_out)} asset(s) ({len(warnings)} warning(s)). "
        f"Report written to: {output_path}"
    )
    return 0


def _git_index_mode(repo_root: Path, rel_posix: str) -> str | None:
    try:
        proc = subprocess.run(
            ["git", "-C", str(repo_root), "ls-files", "-s", "--", rel_posix],
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError:
        return None
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    return proc.stdout.strip().split()[0]


def cmd_hygiene_scan(args: argparse.Namespace) -> int:
    repo_root = Path(args.repo_root).resolve()
    output_path = Path(args.output)
    rel_paths = [p.strip() for p in args.paths.split(",") if p.strip()]

    files_to_scan: list[Path] = []
    for rel in rel_paths:
        target = repo_root / rel
        if target.is_file():
            files_to_scan.append(target)
        elif target.is_dir():
            files_to_scan.extend(p for p in sorted(target.rglob("*")) if p.is_file())

    violations: list[dict] = []
    notes: list[str] = []

    for path in files_to_scan:
        rel_posix = path.relative_to(repo_root).as_posix()
        if path.suffix.lower() == ".sh":
            raw = path.read_bytes()
            if b"\r" in raw:
                violations.append(
                    {
                        "file": rel_posix,
                        "rule": "crlf_line_endings",
                        "detail": "Shell script contains CR (\\r) bytes; convert to LF-only.",
                    }
                )
            mode = _git_index_mode(repo_root, rel_posix)
            if mode == "100644":
                violations.append(
                    {
                        "file": rel_posix,
                        "rule": "missing_executable_bit",
                        "detail": "Tracked shell script has mode 100644; expected 100755.",
                    }
                )
            elif mode is None:
                notes.append(f"{rel_posix}: untracked .sh (stage with git add --chmod=+x)")

        if path.suffix.lower() in BINARY_EXTENSIONS:
            continue

        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue

        for line_no, line in enumerate(text.splitlines(), start=1):
            for rule, pattern in HYGIENE_PATTERNS:
                if pattern.search(line):
                    violations.append(
                        {
                            "file": rel_posix,
                            "line": line_no,
                            "rule": rule,
                            "detail": f"Matched restricted pattern: {rule}",
                        }
                    )

    payload = {
        "status": "error" if violations else "ok",
        "scanned_files": len(files_to_scan),
        "violations": violations,
        "notes": notes,
    }
    _write_json(payload, output_path)

    if violations:
        print(
            f"Error: hygiene-scan found {len(violations)} violation(s). "
            f"Report written to: {output_path}",
            file=sys.stderr,
        )
        return 1

    print(
        f"Success! hygiene-scan clean ({len(files_to_scan)} files). "
        f"Report written to: {output_path}"
    )
    return 0


def cmd_render_snippets(args: argparse.Namespace) -> int:
    inspect_data = json.loads(Path(args.inspect_json).read_text(encoding="utf-8"))
    assets_map: dict[str, dict] = {}
    if args.assets_json:
        assets_data = json.loads(Path(args.assets_json).read_text(encoding="utf-8"))
        assets_map = {a["target"]: a for a in assets_data.get("assets", [])}

    batch_id = inspect_data["batch_id"]
    software = inspect_data["software"]
    commit = inspect_data["commit"]
    flags = inspect_data["flags"]
    targets = inspect_data.get("targets", [])

    lines: list[str] = [
        f"## {args.date} — Phase 3 Folding Batch (`{batch_id}`)",
        "",
        f"- **Software:** {software} (`{commit}`)",
        f"- **Parameters:** {flags}",
    ]
    if args.telemetry:
        lines.append(f"- **Telemetry:** {args.telemetry}")

    lines.extend(
        [
            "",
            "| Target | Length | Provenance Header | Rank 1 Structure | Mean pLDDT | pTM "
            "| `>=90` | `>=70` | `<50` | QA Flags | SHA-256 |",
            "|---|---:|---|---|---:|---:|---:|---:|---:|---|---|",
        ]
    )

    for item in targets:
        header_esc = item["provenance_header"].replace("|", "\\|")
        ptm_str = f"`{item['ptm']:.3f}`" if item["ptm"] is not None else "N/A"
        qa_str = ", ".join(f"`{f}`" for f in item["qa_flags"]) if item["qa_flags"] else "none"
        lines.append(
            f"| `{item['target']}` | `{item['residue_count']} aa` | `{header_esc}` "
            f"| `{item['pdb_filename']}` | `{item['mean_plddt']:.2f}` | {ptm_str} "
            f"| `{item['pct_ge_90']:.1f}%` | `{item['pct_ge_70']:.1f}%` "
            f"| `{item['pct_lt_50']:.1f}%` | {qa_str} | `{item['sha256']}` |"
        )

    existing_assets = [a for a in assets_map.values() if a.get("exists")]
    if existing_assets:
        lines.extend(["", "- **Mol* pLDDT Visualization Figures:**"])
        for asset in existing_assets:
            lines.append(f"  - `docs/assets/{asset['filename']}` (`{asset['bytes']:,}` bytes)")

    qa_summary = [
        f"`{t['target']}` ({', '.join(t['qa_flags'])})" for t in targets if t.get("qa_flags")
    ]
    qa_note = "; QA flags: " + "; ".join(qa_summary) if qa_summary else "; zero QA flags"

    lines.extend(
        [
            "",
            "---",
            "",
            f"## Entry {args.entry_num} — {args.date}: Folding Batch `{batch_id}` Closeout",
            f"- **Phase / Scope:** Phase 3 — `{batch_id}` ({len(targets)} target(s))",
            f"- **Summary:** Completed {software} run (`{flags}`){qa_note}.",
            "- **Evidence & Artifacts:** Checksums and per-residue metrics logged in "
            "[RUN_LOG.md](RUN_LOG.md).",
            "- **Decisions / Next:** Compliant with ADR-001 and ADR-005; review next batch queue.",
        ]
    )

    if args.featured and targets:
        lines.extend(["", "---", "", f"## Featured Results (`{batch_id}`)", ""])
        for idx in range(0, len(targets), 2):
            pair = targets[idx : idx + 2]
            headers = []
            imgs = []
            metrics = []
            for item in pair:
                header_esc = item["provenance_header"].replace("|", "\\|")
                headers.append(
                    f"**`{item['target']}` ({item['residue_count']} aa)** — `{header_esc}`"
                )
                imgs.append(
                    f"![{item['target']} pLDDT](docs/assets/{item['target'].lower()}_plddt.png)"
                )
                ptm_str = f"`{item['ptm']:.3f}`" if item["ptm"] is not None else "N/A"
                metrics.append(
                    f"mean pLDDT **`{item['mean_plddt']:.2f}`** · pTM {ptm_str}<br>"
                    f"`>=90`: `{item['pct_ge_90']:.1f}%` · `>=70`: `{item['pct_ge_70']:.1f}%` · "
                    f"`<50`: `{item['pct_lt_50']:.1f}%`"
                )
            lines.append("| " + " | ".join(headers) + " |")
            lines.append("| " + " | ".join([":---:"] * len(pair)) + " |")
            lines.append("| " + " | ".join(imgs) + " |")
            lines.append("| " + " | ".join(metrics) + " |")
            lines.append("")

    output_path = Path(args.output)
    _write_text("\n".join(lines).rstrip() + "\n", output_path)
    print(f"Success! Rendered closeout snippets to: {output_path}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Closeout CLI for local folding batches")
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_inspect = subparsers.add_parser("inspect-run", help="Verify rank-1 PDB/JSON and compute QA")
    p_inspect.add_argument("--run-dir", required=True, help="Directory with LocalColabFold outputs")
    p_inspect.add_argument("--batch-id", required=True, help="Batch/run identifier")
    p_inspect.add_argument("--software", required=True, help="Software name and version")
    p_inspect.add_argument("--commit", required=True, help="Software commit hash")
    p_inspect.add_argument("--flags", required=True, help="Inference and relaxation flags used")
    p_inspect.add_argument("--fasta", help="Optional provenance-pinned input FASTA")
    p_inspect.add_argument("--targets", help="Optional comma-separated target accessions")
    p_inspect.add_argument("--output", required=True, help="Output JSON report path")
    p_inspect.set_defaults(func=cmd_inspect_run)

    p_assets = subparsers.add_parser("check-assets", help="Validate Mol* PNG renders")
    p_assets.add_argument("--inspect-json", required=True, help="JSON output from inspect-run")
    p_assets.add_argument("--assets-dir", required=True, help="Directory containing *_plddt.png")
    p_assets.add_argument("--warn-mb", type=float, default=1.0, help="Warning threshold in MB")
    p_assets.add_argument("--max-mb", type=float, default=5.0, help="Hard-fail ceiling in MB")
    p_assets.add_argument(
        "--skip-images",
        action="store_true",
        help="Allow missing PNG renders as warnings for draft closeout",
    )
    p_assets.add_argument("--output", required=True, help="Output JSON report path")
    p_assets.set_defaults(func=cmd_check_assets)

    p_hygiene = subparsers.add_parser("hygiene-scan", help="Scan for leaks, CRLF, and +x mode")
    p_hygiene.add_argument("--repo-root", required=True, help="Repository root directory")
    p_hygiene.add_argument(
        "--paths",
        required=True,
        help="Comma-separated relative paths (e.g. docs,scripts,README.md)",
    )
    p_hygiene.add_argument("--output", required=True, help="Output JSON report path")
    p_hygiene.set_defaults(func=cmd_hygiene_scan)

    p_render = subparsers.add_parser("render-snippets", help="Render Markdown closeout snippets")
    p_render.add_argument("--inspect-json", required=True, help="JSON output from inspect-run")
    p_render.add_argument("--assets-json", help="Optional JSON output from check-assets")
    p_render.add_argument("--entry-num", required=True, help="Journal entry number (e.g. 006)")
    p_render.add_argument("--date", required=True, help="ISO date YYYY-MM-DD")
    p_render.add_argument("--telemetry", help="Optional hardware telemetry summary")
    p_render.add_argument(
        "--featured",
        action="store_true",
        help="Include side-by-side README.md hero table",
    )
    p_render.add_argument("--output", required=True, help="Output Markdown file path")
    p_render.set_defaults(func=cmd_render_snippets)

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
