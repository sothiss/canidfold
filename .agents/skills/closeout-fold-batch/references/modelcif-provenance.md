# ModelCIF Provenance & LocalColabFold Output Conventions

Scientific provenance rules supporting downstream **ModelArchive** and **3D-Beacons** deposition from `canidfold` folding batches.

## 1. Open-Weight Licensing Boundary (`ADR-001`)

- Permitted downstream folding models for CC BY 4.0 dataset releases:
  - **ColabFold / AlphaFold 2** (CC BY 4.0 weights)
  - **Boltz-2** (MIT)
  - **OpenFold3** (Apache 2.0)
- **Excluded:** AlphaFold Server and AlphaFold 3 outputs (non-commercial output terms prevent open public redistribution).
- Repository code uses MIT (`LICENSE`); audit manifests, documentation, and structure datasets use CC BY 4.0 (`DATA_LICENSE`).

## 2. Sequence & Database Provenance (`ADR-003`)

FASTA files exported by `canidfold export-fasta` (via `audit-canidae`) encode provenance directly in each header:

```text
><accession>|<taxon_id>|<sequence_version>|<crc64>
```

These values populate ModelCIF `_ma_target_ref_db_details` alongside:

- Live `X-UniProt-Release` header and UTC `audited_at` timestamp (recorded in manifest `*.meta.json`).
- `entryAudit.lastSequenceUpdateDate`.
- Live AlphaFold DB v6 sequence comparison result (flagging `sequence_drift_stale_afdb`).

## 3. LocalColabFold Rank-1 Output Conventions

- **Structure file:** Prefer `<target>_relaxed_rank_001_*.pdb` (AMBER-relaxed); fall back to `<target>_unrelaxed_rank_001_*.pdb` only with an explicit `unrelaxed_only` QA flag.
- **Score JSON:** `<target>_scores_rank_001_*.json` containing `ptm` (scalar float, `0.0–1.0`, optional for non-pTM models) and per-residue `plddt` list.
- **Per-residue pLDDT source of truth:** In ColabFold PDBs, the **B-factor field** (columns 61–66 of `ATOM` records) stores pLDDT on the `0–100` scale. `closeout_cli.py inspect-run` deduplicates `CA` atoms by `(chain, resseq, icode)` (taking blank or `"A"` altloc) to compute:
  - `mean_plddt` (rounded to 2 decimals)
  - `pct_ge_90` (very high confidence)
  - `pct_ge_70` (confident + very high)
  - `pct_lt_50` (very low confidence / likely disordered)
- **Visual QA:** Color rank-1 structures by B-factor/pLDDT in `biomolecular-structure-viewer` (Mol*; `pymol` fallback) and save lightweight PNG renders as `docs/assets/<target_lower>_plddt.png` (`<= 1 MB` preferred, `5 MB` hard cap).
- **Integrity checksum:** Record full lowercase hex **SHA-256** of the exact rank-1 PDB file in `docs/RUN_LOG.md`. Never mutate a checksummed PDB without re-running closeout.

## 4. WSL2 Reference Environment (`ADR-005`)

Local folds run via `scripts/fold_batch.sh` under the pinned-VRAM policy documented in `docs/HARDWARE.md`:

- `JAX_COMPILATION_CACHE_DIR="${HOME}/.cache/jax"`
- `TF_FORCE_UNIFIED_MEMORY=0`
- `XLA_PYTHON_CLIENT_PREALLOCATE=false`
- `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75`
- `--max-msa 256:512` (standard `local_rtx_3060` targets)
