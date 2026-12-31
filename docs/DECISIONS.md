# Architecture Decision Records (ADR)

This document mirrors the accepted architectural decisions governing `canidfold`.

## ADR-001: Open-Weight Licensing Only (Exclude AlphaFold Server / AF3)
- **Status:** Accepted
- **Context:** Outputs are intended for open public deposition in ModelArchive and federation via 3D-Beacons under CC BY 4.0 / CC BY-SA 4.0.
- **Decision:** Target only permissively licensed folding models: ColabFold / AlphaFold 2 (CC BY 4.0 weights), Boltz-2 (MIT), or OpenFold3 (Apache 2.0). Exclude AlphaFold Server and AlphaFold 3 due to non-commercial output restrictions. Code is licensed MIT (`LICENSE`); data, manifests, and structures are licensed CC BY 4.0 (`DATA_LICENSE`).
- **Consequences:** Ensures clean legal redistribution and compatibility with ModelArchive and AFDB Collaborator Datasets; forgoes AlphaFold Server compute for public dataset generation.

## ADR-002: Deterministic AFDB v6 Exclusion & Hardware Triage Taxonomy
- **Status:** Accepted
- **Context:** Raw UniProt Canidae queries mix genuine missing structures with AFDB policy exclusions (`< 16 aa`, `> 1,280 aa` TrEMBL, `> 2,700 aa` global), selenoproteins (`U`), fragments, and ambiguous residues (`X`, `B`, `Z`, `J`), while local folding is bounded by RTX 3060 12 GB VRAM.
- **Decision:** Enforce deterministic classification in `src/canidfold/triage.py` into 7 mutually exclusive `ComputeTier` values (`none_already_modeled`, `local_rtx_3060`, `local_rtx_3060_caution`, `cloud_burst`, `domain_split_required`, `special_selenoprotein`, `quarantine_do_not_fold`) and refuse FASTA export for quarantined targets by default. Distinguish unreviewed (`reviewed=False`) `1,281–2,700 aa` missing entries as `GapReason.EXCEEDS_TREMBL_AFDB_LENGTH` while keeping `compute_tier = cloud_burst`.
- **Consequences:** Prevents wasted GPU cycles on fragments, sub-16 aa peptides, and ambiguous sequences; cleanly separates local 12 GB workloads (`16–850 aa`) from cloud bursts (`1,001–2,700 aa`) and distinguishes TrEMBL policy exclusions from reviewed gaps.

## ADR-003: Mandatory UniProt Query Filter & Sequence-Drift Provenance
- **Status:** Accepted
- **Context:** UniProt's `xref:alphafolddb` is a silent no-op for database-level filtering, and AFDB HTTP `200` responses can serve stale pre-`2025_03` sequences. ModelArchive requires `_ma_target_ref_db_details` sequence versions and checksums.
- **Decision:** Mandate `database:alphafolddb`, full `Link`-header pagination, live AFDB sequence string comparison (`record.get("sequence") or record.get("uniprotSequence", "")`), and persistence of `sequence_version`, `sequence_crc64`, `last_sequence_update_date`, and `X-UniProt-Release`.
- **Consequences:** Adds bounded per-entry AFDB verification latency (mitigated by `asyncio.Semaphore(10)`), guaranteeing audit reproducibility and ModelCIF compliance.

## ADR-004: Git Hygiene vs. External Release Storage for Heavy Manifests
- **Status:** Accepted
- **Context:** Full proteome manifests (`UP000805418` = 10.36 MB JSONL / 7.39 MB Parquet; Red Fox estimated ~80 MB JSONL) bloat Git history and risk GitHub's 100 MB file limit.
- **Decision:** `.gitignore` all `data/manifests/*.jsonl`, `data/manifests/*.parquet`, and `*.tmp` files. Commit small `*.meta.json`, `*.report.md`, pilot FASTAs, and SHA-256 checksums in `docs/RUN_LOG.md`; distribute versioned Parquet snapshots via GitHub Releases and Zenodo.
- **Consequences:** Keeps repository clones lightweight and fast while maintaining cryptographic verifiability for every dataset release.

## ADR-005: WSL2 12 GB Consumer GPU Memory Policy
- **Status:** Accepted
- **Context:** Under WSL2 on a 12 GB consumer GPU (RTX 3060 OC, PCIe 3.0 x16), LocalColabFold/JAX's default `TF_FORCE_UNIFIED_MEMORY=1` with `--max-msa 512:1024` allows XLA allocations to spill into Windows Shared System RAM (`14.5 GB` Shared RAM spillover / `2.4 GB` VRAM observed on `P49823`, `388 aa` padded to `438 aa`), degrading per-model latency to `2,595.7s` (Model 1) and `2,380.4s` (Model 2). Without a persistent compilation cache, XLA also pays repeated compilation penalties across runs.
- **Decision:** Standardize local WSL2 folding runs on four mandatory environment exports — `JAX_COMPILATION_CACHE_DIR`, `TF_FORCE_UNIFIED_MEMORY=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, and `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75` — paired with `--max-msa 256:512` for standard `local_rtx_3060` targets and documented in `docs/HARDWARE.md`:

  ```bash
  export JAX_COMPILATION_CACHE_DIR="${HOME}/.cache/jax"
  export TF_FORCE_UNIFIED_MEMORY=0
  export XLA_PYTHON_CLIENT_PREALLOCATE=false
  export XLA_PYTHON_CLIENT_MEM_FRACTION=0.75
  ```

- **Consequences:** Keeps inference resident in dedicated GDDR6 VRAM (`6.2 GB` VRAM / `0.7 GB` Shared on `P49823`), achieving `85.5s` Model 1, `34.9s` Model 2 (`68x` speedup), and `4m26s` total 5-model + GPU AMBER wall time while preserving structural accuracy (mean pLDDT `94.17` vs `94.3`, pTM `0.900` vs `0.901`). Forces fail-fast OOM errors instead of silent PCIe host-RAM spillover when a target exceeds 12 GB headroom, reinforcing ADR-002's `local_rtx_3060` / `local_rtx_3060_caution` boundaries.
