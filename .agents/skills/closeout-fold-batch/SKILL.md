---
name: closeout-fold-batch
description: >-
  Close out a completed local structure-prediction folding batch (such as
  LocalColabFold on WSL2 GPU) with per-residue pLDDT/pTM QA metrics, PDB
  SHA-256 checksums, Mol* render checks, RUN_LOG/JOURNAL/CHECKPOINT/README
  updates, and pre-commit hygiene gates. Use when finishing a folding batch,
  recording structure-prediction provenance, or preparing a safe noreply-email
  commit.
---

# Close Out Folding Batch

## Overview

Packages the recurring **Phase 3 folding-batch closeout** workflow in a strictly **local/offline** procedure: verify rank-1 PDB and score JSON outputs, compute per-residue pLDDT buckets and PDB SHA-256 checksums, validate Mol* render assets, update provenance logs (`docs/RUN_LOG.md`, `docs/JOURNAL.md`, `docs/CHECKPOINT.md`, and optionally `README.md`), run pre-commit hygiene and test gates, and stop before `git commit` / `git push` for user approval.

Batch execution itself (`scripts/fold_batch.sh` under `ADR-005` and `docs/HARDWARE.md`) is a referenced **prerequisite**, not re-run by this skill.

## Dependencies

- **`uv`**: Runtime prerequisite for executing `closeout_cli.py`, `uv run ruff check .`, and `uv run pytest`.
- **`audit-canidae`**: Upstream producer of provenance-pinned FASTA headers (`acc|taxon|seq_ver|crc64`) and hardware compute tiers.
- **`biomolecular-structure-viewer`**: Interactive Mol* 3D visual QA of folded `.pdb`/`.cif` files prior to exporting `docs/assets/<target_lower>_plddt.png` (`pymol` is a fallback renderer when Mol* is unavailable).
- **`project-checkpoint-v2`**: Structure and separation conventions for updating `docs/CHECKPOINT.md` without mixing narrative history into it.

## Quick Start

```bash
uv run .agents/skills/closeout-fold-batch/scripts/closeout_cli.py inspect-run \
  --run-dir runs/pilot_20261231 \
  --batch-id pilot_20261231 \
  --software "LocalColabFold 1.6.3 (alphafold2_ptm)" \
  --commit 1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9 \
  --flags="--templates --max-msa 256:512 --amber --num-relax 1 --use-gpu-relax" \
  --fasta data/fasta/pilot_local_rtx_3060.fasta \
  --output /tmp/closeout_inspect.json

uv run .agents/skills/closeout-fold-batch/scripts/closeout_cli.py check-assets \
  --inspect-json /tmp/closeout_inspect.json \
  --assets-dir docs/assets \
  --output /tmp/closeout_assets.json

uv run .agents/skills/closeout-fold-batch/scripts/closeout_cli.py render-snippets \
  --inspect-json /tmp/closeout_inspect.json \
  --assets-json /tmp/closeout_assets.json \
  --entry-num 006 \
  --date 2026-12-31 \
  --output /tmp/closeout_snippets.md

uv run .agents/skills/closeout-fold-batch/scripts/closeout_cli.py hygiene-scan \
  --repo-root . \
  --paths docs,scripts,README.md \
  --output /tmp/closeout_hygiene.json
```

*(On Windows PowerShell, direct `--output` to a temporary path such as `$env:TEMP\closeout_inspect.json` instead of `/tmp/`.)*

## Utility Scripts

All commands live in `.agents/skills/closeout-fold-batch/scripts/closeout_cli.py` (Python stdlib only, zero external dependencies, offline). Every subcommand writes structured output to `--output` and prints only a brief status line to stdout.

- **`inspect-run`**:
  - Required: `--run-dir`, `--batch-id`, `--software`, `--commit`, `--flags`, `--output`.
  - Optional: `--fasta` (for header/length cross-checks), `--targets` (comma-separated override/addition).
  - Hard-fails (`exit 1`) if no targets are found or if any target is missing a rank-1 PDB or `*_scores_rank_001_*.json`. Prefers `*_relaxed_rank_001_*.pdb`; falls back to `*_unrelaxed_rank_001_*.pdb` with QA flag `unrelaxed_only`.
  - Computes PDB SHA-256, unique `CA` residue count, B-factor pLDDT (`mean_plddt`, `pct_ge_90`, `pct_ge_70`, `pct_lt_50`), extracts `ptm`, and attaches explicit QA flags (`low_mean_plddt`, `high_disorder`, `length_mismatch`, `unrelaxed_only`).
- **`check-assets`**:
  - Required: `--inspect-json`, `--assets-dir`, `--output`.
  - Optional: `--warn-mb` (default `1.0`), `--max-mb` (default `5.0`), `--skip-images` (draft override for headless batches).
  - Validates `<target_lower>_plddt.png` existence, 8-byte PNG magic header, warning threshold (`> 1 MB`), and hard ceiling (`> 5 MB`).
- **`hygiene-scan`**:
  - Required: `--repo-root`, `--paths` (comma-separated relative paths), `--output`.
  - Scans text files for local user paths, hardware serial markers, raw CPU-Z markers, and UUIDs; checks `*.sh` files for LF-only line endings (`\r` forbidden) and tracked executable bit (`100755`). Exits `1` on any hard violation.
- **`render-snippets`**:
  - Required: `--inspect-json`, `--entry-num`, `--date`, `--output`.
  - Optional: `--assets-json`, `--featured` (emits side-by-side `README.md` table), `--telemetry`.
  - Generates Markdown blocks ready to append to `docs/RUN_LOG.md`, `docs/JOURNAL.md`, and (only when `--featured`) `README.md`.

## Workflow

1. **Verify batch outputs & compute QA metrics:**
   - Run `inspect-run` against the completed LocalColabFold run directory (and `--fasta` when available).
   - Hard-stop if any target is missing its rank-1 PDB or score JSON. Do not synthesize or checksum partial outputs.
   - Note any QA flags (`low_mean_plddt`, `high_disorder`, `length_mismatch`, `unrelaxed_only`) to log explicitly in `docs/RUN_LOG.md` and summarize at the end.
2. **Check visualization renders:**
   - Inspect folded rank-1 PDBs visually with `biomolecular-structure-viewer` (Mol*, colored by B-factor/pLDDT; `pymol` fallback) and confirm `<target_lower>_plddt.png` files exist in `docs/assets/`.
   - Run `check-assets`. Warn above `1 MB`; hard-fail above `5 MB`, on invalid PNG headers, or on missing renders (unless `--skip-images` is explicitly requested for a draft closeout).
   - Keep `scripts/fold_batch.sh` referenced as the execution prerequisite rather than re-running full folds inside closeout.
3. **Update provenance and narrative docs:**
   - Run `render-snippets` (pass `--featured` only when the user asks to highlight the batch in `README.md`).
   - Append verified metrics, filenames, QA flags, and SHA-256 checksums to `docs/RUN_LOG.md`.
   - Append a concise chronological entry to `docs/JOURNAL.md` matching its **How to Append** template.
   - Refresh `docs/CHECKPOINT.md` with current milestone, active state, benchmarks, and next actions (following `project-checkpoint-v2`).
   - Update `README.md` hero tables only when explicitly marked as a featured/hero batch.
4. **Run hygiene and test gates:**
   - Run `hygiene-scan` over `docs,scripts,README.md` (confirm exit `0`, zero violations).
   - Run `uv run ruff check .` and `uv run pytest` (confirm both exit `0`).
5. **Review and stop before Git commit/push:**
   - Present a concise diff summary, QA warnings (if any), hygiene scan result, and test results.
   - **Never run `git commit` or `git push` without explicit user approval.**
   - Once approved, follow [references/closeout-checklist.md](references/closeout-checklist.md) to set a GitHub noreply email (`<id>+<user>@users.noreply.github.com`), preserve `+x` (`git add --chmod=+x`) on shell scripts, and commit only scoped artifacts.

## Reference Materials

- [references/closeout-checklist.md](references/closeout-checklist.md) — Hard-stop vs. warning gate matrix, doc responsibilities, and Git noreply / `+x` protocol.
- [references/modelcif-provenance.md](references/modelcif-provenance.md) — Open-weight licensing rules (`ADR-001`), ModelArchive/3D-Beacons provenance (`ADR-003`), and ColabFold B-factor/JSON conventions.

## Common Mistakes

- **Committing raw diagnostic exports or host identifiers:** Never commit CPU-Z logs, hardware serial numbers, UUIDs, or `C:\Users` / `/mnt/c/Users` paths.
- **Mixing doc responsibilities:** Keep `docs/CHECKPOINT.md` concise and stateful (no long narrative history), `docs/JOURNAL.md` strictly append-only, and `docs/RUN_LOG.md` factual with exact SHA-256 checksums.
- **Treating numeric and visual QA separately:** ColabFold PDB B-factors encode pLDDT (`0–100`); verify both numeric bucket distributions and Mol* renders together.
- **Skipping the approval stop or pushing with a private email:** Always stop for review before committing, preserve mode `100755` on `*.sh`, and verify local `git config user.email` uses `<id>+<user>@users.noreply.github.com`.
