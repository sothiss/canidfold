# Folding-Batch Closeout Checklist & Gate Matrix

Reference protocol for `closeout-fold-batch`. Prerequisites for executing local folds (`scripts/fold_batch.sh`, `docs/HARDWARE.md`, `ADR-005`) are maintained in the repository and are not re-run during closeout.

## 1. Hard-Stop vs. Warning Gate Matrix

| Stage | Hard Stop (`exit 1` — fix before proceeding) | Warning / QA Flag (log & summarize) |
|---|---|---|
| **Run inspection (`inspect-run`)** | Empty run dir; missing rank-1 PDB (`*_relaxed_rank_001_*.pdb` or `*_unrelaxed_rank_001_*.pdb`); missing `*_scores_rank_001_*.json`; corrupt/unreadable PDB or JSON | `low_mean_plddt` (`mean < 70.0`); `high_disorder` (`<50` > `30.0%`); `length_mismatch` (PDB `CA` count != FASTA length); `unrelaxed_only` fallback |
| **Render assets (`check-assets`)** | Invalid PNG magic bytes; file size `> 5 MB`; missing `<target_lower>_plddt.png` (unless `--skip-images` is passed) | File size `> 1 MB` (suggest re-crop or compression); missing render under explicit `--skip-images` draft override |
| **Hygiene scan (`hygiene-scan`)** | Any local user path (`C:\Users`, `/mnt/c/Users`), hardware serial marker, raw CPU-Z marker, or UUID; CRLF (`\r`) bytes in `*.sh`; tracked `.sh` file with mode `100644` | Untracked `.sh` file (reminder to stage with `git add --chmod=+x`) |
| **Code & test gates** | `uv run ruff check .` failure; `uv run pytest` failure | — |
| **Git release gate** | Never run `git commit` or `git push` without explicit user approval | Private author email — switch to GitHub noreply email before committing |

## 2. Documentation Responsibility Matrix

| File | Update Frequency | Content Rules |
|---|---|---|
| `docs/RUN_LOG.md` | Every batch | Append-only factual register: software, commit hash, flags, rank-1 PDB filename, residue count, provenance header, `mean_plddt`, `pTM`, `>=90` / `>=70` / `<50` buckets, QA flags, SHA-256 checksum, and asset byte sizes. |
| `docs/JOURNAL.md` | Every batch | Append-only narrative entry using the **How to Append** template (`Entry NNN — YYYY-MM-DD: <Title>`). |
| `docs/CHECKPOINT.md` | Every batch | Concise live state: current milestone, active context, ledger checkmarks, Next Up priorities, benchmark metrics, and append-only Timeline line. No long narrative prose. |
| `README.md` | Featured / hero batches only (`--featured`) | Keep scannable; add side-by-side Mol* hero tables only when explicitly requested by the user. |

## 3. Safe Commit & Push Protocol (Only After Explicit User Approval)

1. Confirm local author email is a GitHub noreply address:
   ```powershell
   git config user.email
   # Expected format: <numeric-id>+<username>@users.noreply.github.com
   ```
2. Stage shell scripts with the executable bit preserved on Windows:
   ```powershell
   git add --chmod=+x scripts/<script>.sh
   git ls-files -s scripts/<script>.sh   # Verify mode 100755
   ```
3. Stage only scoped closeout artifacts (never `.jsonl`, `.parquet`, raw PDB directories, or `.tmp` files).
4. Commit and push only after reviewing `git status --short` and `git diff --stat`.
