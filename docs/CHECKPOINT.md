# Project Checkpoint: canidfold

**Project Name:** `canidfold`
**Core Objective:** Deterministic structural biology gap auditor and ModelCIF preparation pipeline for the Canidae family (`taxonomy_id:9608`), producing open-licensed, provenance-pinned datasets ready for ModelArchive and 3D-Beacons deposition[cite: 7, 8].
**Current Phase / Milestone:** `v0.2.0` live on GitHub, **Zenodo** (`10.5281/zenodo.25821298`, concept `10.5281/zenodo.25821297`), **Kaggle** (`aliceseverigoncalves/canidfold-canidae-structures`), and **Hugging Face** (`Sothiss/canidfold`, refreshed to `mmcif_ma.dic`-strict `.cif`). ModelArchive pilot **`ma-zsjq7`** (`P49823`) completed Stage 1 of 2 submission (zero validator errors/warnings; under curation review; DOI `10.5452/ma-zsjq7` registration pending accompanying publication); remaining 21-model batch queued.
**Workspace:** `canidfold` repo root (Python 3.12.13, `uv`, Antigravity workspace with `AGENTS.md`, `.agents/rules/scientific-qa.md`, `.agents/skills/audit-canidae/SKILL.md`).

---

## 1. Active Context

- **Current Focus:** Closed the Foldseek structure-to-function loop across both `v0.2.0` (`22/22` structures) and `pilot_cohort_v2` (`16/16` uncharacterized Dog + Red Fox TrEMBL targets, `38` total validated `mmcif_ma.dic` ModelCIF structures ready for `v0.3.0`). ModelArchive pilot `ma-zsjq7` (`P49823`) remains under Stage 2 curation review; combined reply template is in `docs/MODELARCHIVE_SUBMISSION.md`.
- **Working Branch / Scope:** `main` (`fbaca15` + `pilot_cohort_v2` additions). Core CLI now includes `audit` (with `--uncharacterized-only`), `check-drift`, `select-cohort` (with `--uncharacterized-only`), `export-fasta`, `package-modelcif` (repeatable `--manifest`), `annotate` (Foldseek Web API), and `export-kaggle`/`export-hf` (staging `annotations/` Parquets).
- **Active Hypotheses / Open Questions:**
  - *Canis lupus familiaris* (`UP000805418`) has `4,031` UniProtKB entries lacking `database:alphafolddb`; `246` fell into `local_rtx_3060` (`<= 850 aa`, now `245` after moving 15 aa `A0A8I3P5N5` to `below_afdb_min_length`), of which `2` (`P49823`, `P54835`) are Swiss-Prot reviewed and the remaining TrEMBL entries span `50–199 aa` (70) and `200–850 aa` (175).
  - Red Fox (`UP001652641`) accounts for `31,864` of the `40,608` Canidae entries lacking `database:alphafolddb` (~78%), indicating a post-`2025_03` proteome that missed the AFDB v6 freeze (`198/200` sampled `200–850 aa` non-fragment entries are clean `local_rtx_3060` targets).
  - Dingo (`UP000694391`, `2,945` entries) has `0` `local_rtx_3060` gaps — every non-quarantined missing entry lies above the AFDB cutoff wall (`2,607` `cloud_burst`, `335` `domain_split_required`, `3` `ambiguous_residues`).
  - Silent sequence drift among Canidae *TrEMBL* (unreviewed) entries that carry `database:alphafolddb` has not yet been sampled live (the 50-entry Swiss-Prot Dog smoke check showed `0/50` drift; full TrEMBL drift scan can now run via `canidfold check-drift`).

---

## 2. Progress Ledger

### Done
- [x] Verified live UniProtKB REST API query syntax (`database:alphafolddb` instead of silent no-op `xref:alphafolddb`) and AFDB v6 response schema.
- [x] Implemented `canidfold` Phase 1 CLI (`src/canidfold/{models,triage,uniprot,afdb,cli}.py`) with Pydantic v2 validation, `Link`-header pagination, bounded async concurrency (`asyncio.Semaphore(10)`), atomic JSONL/Parquet writes, and `acc|taxon|seq_ver|crc64` FASTA headers[cite: 7, 8].
- [x] Implemented and verified `< 16 aa` AFDB lower-length cutoff (`below_afdb_min_length` -> `quarantine_do_not_fold`) in `triage.py` and `tests/test_triage.py`.
- [x] Executed 50-entry Canidae smoke audit (`canidfold_taxon9608_20261230T185322Z.*`, UniProt `2026_04`, `X-Total-Results=40,608`) with zero API or validation errors.
- [x] Executed full Domestic Dog reference proteome audit (`UP000805418`, `canidfold_taxon9608_UP000805418_20261230T185829Z.*`): `4,031 / 4,031` rows verified in `1m32s`, `0` API errors, `0` provenance nulls.
- [x] Exported 2-target Swiss-Prot pilot smoke-test FASTA (`data/fasta/pilot_local_rtx_3060.fasta`): `>P49823|9615|2|F2DEC6B9D5370AC3` (388 aa) and `>P54835|9615|2|75A26E015DF22181` (450 aa).
- [x] Inspected local Dog (`UP000805418`) `local_rtx_3060` length buckets (`<16 aa`: 1, `16–49 aa`: 0, `50–199 aa`: 70, `200–850 aa`: 175) and identified the top 15 longest clean targets (`678–844 aa`).
- [x] Executed full Dingo reference proteome audit (`UP000694391`, `2,945 / 2,945` rows verified in `1m10s`, `0` API errors) and bounded Red Fox sample (`UP001652641`, `--min-len 200 --max-len 850 --exclude-fragments --limit 200`, `198` `local_rtx_3060` / `2` quarantined); both logged with SHA-256 hashes in `docs/RUN_LOG.md`.
- [x] Confirmed `src/canidfold/cli.py` `load_manifest` exception blocks re-raise cleanly and hardened `_atomic_write_text` / `_atomic_write_parquet` with `.tmp` cleanup on failure.
- [x] Added `exceeds_trembl_afdb_length` classification for unreviewed (`reviewed=False`) `1,281–2,700 aa` entries missing from AFDB (keeping `compute_tier=cloud_burst`).
- [x] Created root open-science & Git hygiene files: `LICENSE`, `DATA_LICENSE`, `.gitignore`, `CITATION.cff`, `docs/DECISIONS.md`, `docs/RUN_LOG.md`, and `docs/CHECKPOINT.md`.
- [x] Verified `README.md` plain `git clone` URL and relative `LICENSE`/`DATA_LICENSE` links, and checked off Phase 1 in Roadmap.
- [x] Instrumented `pytest-cov` and verified full suite: `32/32 passed in 0.59s` (`85%` total statement coverage, `100%` on `triage.py`), `0` occurrences of `xref:alphafolddb`, `0` nulls in required ModelArchive provenance columns.
- [x] Committed and pushed `v0.1.0` baseline on `main` (`f5e96c1`, `1571a8b`).
- [x] Provisioned WSL2 Ubuntu `26.04.1 LTS` folding environment (`pixi` + LocalColabFold `1.6.3` / `1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`) on RTX 3060 OC 12GB and completed Phase 3 `smoke_20261230` (`alphafold2_ptm`, 5 models, 3 recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`).
- [x] Resolved WSL2 Shared RAM spillover (`14.5 GB` Shared / `2.4 GB` VRAM -> `0.7 GB` Shared / `6.2 GB` VRAM) via `TF_FORCE_UNIFIED_MEMORY=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75`, and `--max-msa 256:512`, cutting `P49823` Model 2 from `2,380.4s` to `34.9s` (`68x` speedup; `4m26s` total wall time, mean pLDDT `94.17`, pTM `0.900`).
- [x] Completed and checksummed `smoke_20261230` for both Swiss-Prot pilot targets in `docs/RUN_LOG.md` (`P49823` / `PDHA1` mean pLDDT `94.17` / pTM `0.900`; `P54835` / `TUFM` mean pLDDT `85.26` / pTM `0.790`) and added Mol* pLDDT hero figures (`docs/assets/p49823_plddt.png`, `docs/assets/p54835_plddt.png`) to `README.md`.
- [x] Published sanitized workstation profile and benchmark in `docs/HARDWARE.md` and documented `ADR-005` in `docs/DECISIONS.md`.
- [x] Added repo-safe WSL2 batch runner `scripts/fold_batch.sh` enforcing `ADR-005` exports and `--max-msa 256:512`.
- [x] Created append-only engineering & scientific journal `docs/JOURNAL.md` (Entries `001–006`) with a reusable append template.
- [x] Implemented Phase 4 ModelCIF packager (`src/canidfold/modelcif_packager.py`), strict Pydantic v2 ModelCIF models (`src/canidfold/models.py`), `package-modelcif` CLI (`src/canidfold/cli.py`), and 12 deterministic offline tests (`tests/test_modelcif.py`) — committed as `565544c`.
- [x] Packaged live `smoke_20261230` targets (`P49823`, `P54835`) into validated `.cif` + `data/modelcif/smoke_20261230/modelcif_manifest.json` (`_atom_site.auth_comp_id` / `_atom_site.auth_atom_id` added for Mol*), verified both load cleanly in Mol* with `confidence: true`, and recorded SHA-256 checksums in `docs/RUN_LOG.md` and `docs/JOURNAL.md` (Entry `006`).
- [x] Extended ADR-004 `.gitignore` rules to ignore `data/modelcif/**/*.cif` while tracking `modelcif_manifest.json`, and updated `CITATION.cff` with the author ORCID (committed as `920296f` after integrating ImgBot PR #1 `9632c8a`).
- [x] Implemented Phase 2 `check-drift` and `select-cohort` CLIs (`src/canidfold/{uniprot,models,cohort,cli}.py`) with 5 deterministic offline tests (`tests/test_phase2.py`, `49/49` suite passing).
- [x] Ran bounded live `check-drift` smoke check (`UP000805418`, `--reviewed-only --limit 50`, UniProt `2026_04`: `50/50` exact matches, `0.00%` drift) and curated balanced 20-target `pilot_cohort_v1` (`10` Dog + `10` Red Fox, `205–617 aa`, `data/fasta/pilot_cohort_v1.fasta` + `data/manifests/pilot_cohort_v1.cohort.json`), committed as `07ea516`.
- [x] Completed Phase 3 WSL2 folding of `pilot_cohort_v1` (`20/20` AMBER-relaxed rank-1 structures, `1h49m14s`, `0` errors, mean-of-means pLDDT `81.94`, mean pTM `0.748`) and fixed `kalign 2.04` stdin EOF hang with `</dev/null` in `scripts/fold_batch.sh`.
- [x] Packaged all `20` `pilot_cohort_v1` targets into validated ModelCIF files (`data/modelcif/pilot_cohort_v1/modelcif_manifest.json`, `38,127` bytes; `.cif` files `.gitignore`d per ADR-004), spot-checked `A0A8I3MUB7.cif` (`WDR1`, `97.03` pLDDT) and `A0ABM4XVB4.cif` (`TOMT`, `95.87` pLDDT) in Mol* (`confidence: true`), and committed closeout + `</dev/null` fix as `fd77bc1`.
- [x] Added `export-kaggle` / `export-hf` CLIs and Colab exploration notebook (`fecab7c`).
- [x] Bumped version to `0.2.0`, added `.zenodo.json` + `docs/RELEASE_NOTES_v0.2.0.md`, committed & tagged annotated `v0.2.0` (`0804054`), and staged verified Kaggle, Hugging Face, and ModelArchive bundles under `dist/`.
- [x] Published `v0.2.0` live on **Zenodo** (version DOI `10.5281/zenodo.25821298`, concept DOI `10.5281/zenodo.25821297`), **Kaggle** (`aliceseverigoncalves/canidfold-canidae-structures`, `16.1 MB` compressed), and **Hugging Face** (`Sothiss/canidfold`, `commit e37648b0ab074da48e84d041b245b134efd6ac19`, `43` files).
- [x] Synced live Zenodo DOI and Kaggle/HF links into `CITATION.cff`, `.zenodo.json`, `README.md` badges, `docs/RUN_LOG.md`, and `docs/JOURNAL.md` (Entry `010`, commit `8e00722`).
- [x] Fixed 4 official `mmcif_ma.dic` strictness items in `src/canidfold/modelcif_packager.py` (`8230a23`), verified `22/22` zero-error validation via `python-modelcif` + `mmcif_ma.dic`, refreshed Kaggle + Hugging Face (`commit fa9f1fe0dc9e14f922352716ce77ab4265b367c6`), and validated ModelArchive pilot `10.5452/ma-zsjq7` (`P49823`, `8/8` tabs green, zero errors/warnings).
- [x] Implemented Foldseek Web API structural-to-functional annotation (`src/canidfold/foldseek.py`, `canidfold annotate` CLI, per-database `top_k` retention, `tests/test_foldseek.py`), wired `data/annotations/` into `export-kaggle` / `export-hf`, and annotated all `22/22` `v0.2.0` `mmcif_ma.dic` structures against `pdb100` + `afdb_swissprot` (`0` errors, `22/22` matching both databases).
- [x] Added `--uncharacterized-only` to `audit` & `select-cohort` + repeatable `--manifest` merging to `package-modelcif`, audited Red Fox uncharacterized targets (`UP001652641`, `50/50` clean `local_rtx_3060`), curated & folded `pilot_cohort_v2` (`16/16` AMBER-relaxed in `2h24m59s`, `0` errors), packaged `16/16` `mmcif_ma.dic` ModelCIFs, and ran Foldseek (`4` high-confidence `prob=1.0` rescues including twilight-zone `A0A8I3PV29` → TSPY4/SET at `39.7%` seq id, `1` suggestive `prob=0.837`, `11` dark/disordered).

### In Progress
- Awaiting ModelArchive Stage 2 curation review for pilot `ma-zsjq7` (`P49823`) and reply from `help-modelarchive@unibas.ch` on DOI eligibility (Zenodo vs. preprint) and 21-model batch transfer.

### Next Up (Prioritized)
1. **Commit `pilot_cohort_v2` & Publish `v0.3.0` Mirrors:** Commit `pilot_cohort_v2` provenance/docs + repeatable `--manifest` fix, and upload refreshed `dist/kaggle-export` + `dist/hf-export` (`38` ModelCIFs + `2` Foldseek annotation Parquets).
2. **ModelArchive Thread Reply & Batch Deposition:** Reply to `help-modelarchive@unibas.ch` on the `ma-zsjq7` thread (template in `docs/MODELARCHIVE_SUBMISSION.md`) to clarify Zenodo vs. preprint DOI eligibility and coordinate batch transfer of the remaining models.
3. **Expanded TrEMBL Drift Audit (`Debt-04`):** Run `canidfold check-drift` across unreviewed Canidae entries with `database:alphafolddb`.

### Blockers & Technical Debt
- **Debt-04:** Expanded live `check-drift` scan over unreviewed TrEMBL Canidae entries (`database:alphafolddb`) has not yet been executed (Swiss-Prot 50-entry smoke check passed with `0.00%` drift).

---

## 3. Architecture Decision Records (ADR)

### ADR-001: Open-Weight Licensing Only (Exclude AlphaFold Server / AF3)
- **Status:** Accepted
- **Context:** Outputs are intended for open public deposition in ModelArchive and federation via 3D-Beacons under CC BY 4.0 / CC BY-SA 4.0[cite: 7, 8].
- **Decision:** Target only permissively licensed folding models: ColabFold / AlphaFold 2 (CC BY 4.0 weights), Boltz-2 (MIT), or OpenFold3 (Apache 2.0). Exclude AlphaFold Server and AlphaFold 3 due to non-commercial output restrictions[cite: 7, 8]. Code is licensed MIT; data/manifests/structures are licensed CC BY 4.0[cite: 7, 8].
- **Consequences:** Ensures clean legal redistribution and compatibility with ModelArchive and AFDB Collaborator Datasets; gives up free AlphaFold Server compute for public dataset generation.

### ADR-002: Deterministic AFDB v6 Exclusion & Hardware Triage Taxonomy
- **Status:** Accepted
- **Context:** Raw UniProt Canidae queries mix genuine missing structures with AFDB policy exclusions (`<16 aa`, `>1,280 aa` TrEMBL, `>2,700 aa` global), selenoproteins (`U`), fragments, and ambiguous residues (`X`, `B`, `Z`, `J`), while local folding is bounded by RTX 3060 12 GB VRAM[cite: 7, 8].
- **Decision:** Enforce deterministic classification in `src/canidfold/triage.py` into 7 mutually exclusive `ComputeTier` values (`none_already_modeled`, `local_rtx_3060`, `local_rtx_3060_caution`, `cloud_burst`, `domain_split_required`, `special_selenoprotein`, `quarantine_do_not_fold`) and refuse FASTA export for quarantined targets by default[cite: 7, 8].
- **Consequences:** Prevents wasted GPU cycles on fragments/ambiguous sequences and cleanly separates local 12 GB workloads (`<= 850 aa`) from cloud bursts (`1,001–2,700 aa`)[cite: 7, 8].

### ADR-003: Mandatory UniProt Query Filter & Sequence-Drift Provenance
- **Status:** Accepted
- **Context:** UniProt's `xref:alphafolddb` is a silent no-op for database-level filtering, and AFDB HTTP `200` responses can serve stale pre-`2025_03` sequences. ModelArchive requires `_ma_target_ref_db_details` sequence versions and checksums[cite: 7, 8].
- **Decision:** Mandate `database:alphafolddb`, full `Link`-header pagination, live AFDB sequence string comparison (`record.get("sequence") or record.get("uniprotSequence", "")`), and persistence of `sequence_version`, `sequence_crc64`, `last_sequence_update_date`, and `X-UniProt-Release`[cite: 7, 8].
- **Consequences:** Adds ~100ms per entry in AFDB checks (mitigated by `asyncio.Semaphore(10)`), guaranteeing audit reproducibility and ModelCIF compliance[cite: 8].

### ADR-004: Git Hygiene vs. External Release Storage for Heavy Manifests
- **Status:** Accepted
- **Context:** Full proteome manifests (`UP000805418` = 10.3 MB JSONL / 7.4 MB Parquet; Red Fox estimated ~80 MB JSONL) will bloat Git history and risk GitHub's 100 MB file limit.
- **Decision:** `.gitignore` all `data/manifests/*.jsonl`, `*.parquet`, and `*.tmp` files. Commit small `*.meta.json`, `*.report.md`, pilot FASTAs, and SHA-256 checksums in `docs/RUN_LOG.md`; distribute versioned Parquet snapshots via GitHub Releases and Zenodo.
- **Consequences:** Keeps repository clones lightweight and fast while maintaining cryptographic verifiability for every dataset release.

### ADR-005: WSL2 12 GB Consumer GPU Memory Policy
- **Status:** Accepted
- **Context:** Under WSL2 on a 12 GB consumer GPU (RTX 3060 OC, PCIe 3.0 x16), LocalColabFold/JAX's default `TF_FORCE_UNIFIED_MEMORY=1` with `--max-msa 512:1024` allows XLA allocations to spill into Windows Shared System RAM (`14.5 GB` Shared RAM spillover / `2.4 GB` VRAM observed on `P49823`, `388 aa` padded to `438 aa`), degrading per-model latency to `2,595.7s` (Model 1) and `2,380.4s` (Model 2). Without a persistent compilation cache, XLA also pays repeated compilation penalties across runs.
- **Decision:** Standardize local WSL2 folding runs on `JAX_COMPILATION_CACHE_DIR`, `TF_FORCE_UNIFIED_MEMORY=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, and `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75`, paired with `--max-msa 256:512` for standard `local_rtx_3060` targets (canonical export block in `docs/DECISIONS.md` and `docs/HARDWARE.md`).
- **Consequences:** Keeps inference resident in dedicated GDDR6 VRAM (`6.2 GB` VRAM / `0.7 GB` Shared on `P49823`), achieving `85.5s` Model 1, `34.9s` Model 2 (`68x` speedup), and `4m26s` total 5-model + GPU AMBER wall time (mean pLDDT `94.17` vs `94.3`, pTM `0.900` vs `0.901`). Forces fail-fast OOM errors instead of silent PCIe host-RAM spillover when a target exceeds 12 GB headroom.

---

## 4. Test Coverage & Quality Logs

- **Test Commands:**
  - `uv run ruff check .`
  - `uv run pytest -v`
  - `uv run pytest --cov=canidfold --cov-report=term-missing`
- **Coverage Metrics (as of 2026-12-31):**
  - Unit Test Suite: **62/62 passed** (`Python 3.12.13`, `pytest 9.2.0`, `respx 0.23.1` — `test_triage.py`: 32, `test_modelcif.py`: 12, `test_phase2.py`: 6, `test_dataset_export.py`: 6, `test_foldseek.py`: 6).
  - Phase 1 Baseline Statement Coverage (`v0.1.0`, pre-Phase 4): **85% total (`675` statements, `101` missed)**
    - `src/canidfold/__init__.py`: **80%** (`5` stmts, `1` miss)
    - `src/canidfold/afdb.py`: **73%** (`93` stmts, `25` miss)
    - `src/canidfold/cli.py`: **84%** (`211` stmts, `34` miss)
    - `src/canidfold/models.py`: **95%** (`131` stmts, `6` miss)
    - `src/canidfold/triage.py`: **100%** (`58` stmts, `0` miss)
    - `src/canidfold/uniprot.py`: **80%** (`177` stmts, `35` miss)
- **Critical Paths Verified:**
  - `tests/test_triage.py`: Length boundaries (`15`, `16`, `850`, `851`, `1000`, `1001`, `2700`, `2701`), ambiguous residues (`X`, `B`, `Z`, `J`), selenoprotein (`U`) precedence, `database:alphafolddb` invariant, `Link`-header pagination + retry, reviewed vs unreviewed parsing, malformed-record exceptions, AFDB exact match / drift / 404 / retry exhaustion across all 6 pinned accessions (`P49823`, `A0ABM4Y7F2`, `P49894`, `P01874`, `Q8WMS6`, `O97592`), CLI end-to-end (`audit`, `summarize`, `export-fasta`), and empty manifest handling[cite: 8].
  - `tests/test_modelcif.py`: Parquet/JSONL manifest and FASTA-only/run-dir-only packaging, sanitized header stems, relaxed preference vs `unrelaxed_only` flagging, missing rank-1 PDB / missing `*_scores_rank_001_*.json` / rank-2-only hard fails, ADR-001 closed-model rejection (`alphafold3`, `alphafold_server`), provenance/sequence/pLDDT mismatches, malformed FASTA headers, and negative `validate_modelcif` checks.
  - `tests/test_phase2.py`: `database:alphafolddb` + `reviewed:true` query invariants, `check-drift` full and `--drift-only` workflows, cohort QA filters (`Uncharacterized`, `LOC*`, missing gene), re-triage (`<16 aa`), CRC64 and `(taxon_id, gene)` dedupe, `modelcif_manifest.json` exclusion, Dog × Red Fox length-bucket stratification, FASTA SHA-256 verification, and quarantine/conflict hard fails.
  - Live Drift Smoke Check (`UP000805418`, `--reviewed-only --limit 50`, UniProt `2026_04`): `50/50` exact matches (`0.00%` drift), `0` 404s, `0` errors.
  - Live Parquet Integrity (`UP000805418`): `4,031 / 4,031` rows, `0` nulls in all required provenance columns.
  - Live ModelCIF Packaging (`smoke_20261230`): `P49823.cif` (`6,034` atoms, `520,681` bytes, `94.17` pLDDT / `0.900` pTM) and `P54835.cif` (`7,016` atoms, `606,597` bytes, `85.26` pLDDT / `0.790` pTM), both `validated: true`, zero QA flags, loaded cleanly in Mol* (`confidence: true`).
- **Uncovered / Fragile Areas:**
  - Live HTTP `200` drift path tested only with `respx` mocks (no live drift integration test yet).
  - Error-path branches in `afdb.py` (73%) and `uniprot.py` (80%) can be expanded in Phase 2.
- **Performance / Throughput Benchmark:**
  - Live Dog full audit (`4,031` entries, `Semaphore(10)`): **`1m32s`** (~43.8 entries/sec), `0` HTTP 429/5xx failures.
  - Live Dingo full audit (`2,945` entries, `Semaphore(10)`): **`1m10s`** (~42.1 entries/sec), `0` HTTP 429/5xx failures.
  - Phase 3 WSL2 folding smoke test (`smoke_20261230`, LocalColabFold `1.6.3` / `1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`, `alphafold2_ptm`, RTX 3060 OC 12GB; see `docs/HARDWARE.md` and `docs/RUN_LOG.md`):
    - `P49823` (`388 aa` -> `438 aa` padded) default unified memory (`512:1024`): `14.5 GB` Shared / `2.4 GB` VRAM spillover, Model 1 `2,595.7s`, Model 2 `2,380.4s` (pLDDT `94.3`, pTM `0.901`).
    - `P49823` pinned VRAM (`ADR-005`, `256:512`): `6.2 GB` VRAM / `0.7 GB` Shared, Model 1 `85.5s`, Model 2 `34.9s` (**`68x` speedup**), full 5-model + GPU AMBER wall time **`4m26s`** (mean pLDDT `94.17`, pTM `0.900`).
    - `P54835` (`450 aa`) pinned VRAM (`ADR-005`, `256:512`): Rank 1 `model_3` AMBER-relaxed, mean pLDDT `85.26`, pTM `0.790` (`>=90`: `63.6%`, `>=70`: `89.6%`, `<50`: `9.8%`).
  - Live `pilot_cohort_v1` Batch (`20/20` targets, `205–617 aa`, LocalColabFold `1.6.3`, `ADR-005`, `</dev/null`): **`1h49m14s`**, `0` errors, mean-of-means pLDDT `81.94` (`66.55–97.03`), mean pTM `0.748`, `2` expected disorder flags (`HSPB1`, `DYRK2`); packaged into `20` validated ModelCIF files (`10,709,836` bytes total, `data/modelcif/pilot_cohort_v1/modelcif_manifest.json`).
  - Live `pilot_cohort_v2` Uncharacterized Batch (`16/16` targets, `63–640 aa`, LocalColabFold `1.6.3`, `ADR-005`): **`2h24m59s`**, `0` errors, packaged into `16` validated ModelCIF files (`data/modelcif/pilot_cohort_v2/modelcif_manifest.json`, `31,958` B); Foldseek `pdb100` + `afdb_swissprot` (`26s`, `0` errors) yielded `4` `prob=1.0` functional discoveries (`A0A8I3PV29` TSPY4/SET, `A0A8I3S210` Beta-defensin 130, `A0ABM5AVS3` & `A0ABM5B7N4` ZNF211), `1` suggestive match (`A0A8I3PNV0` Beta-defensin 33 `prob=0.837`), and `11` disordered/dark proteome entries.

---

## 5. Milestone Timeline

- **2026-12-30 — Phase 0 Complete:** Verified UniProtKB `database:alphafolddb` filtering, identified `40,608` Canidae entries lacking AFDB links, and cataloged real edge cases (`P49823`, `A0ABM4Y7F2`, `P49894`, `P01874`, `Q8WMS6`, `O97592`)[cite: 7, 8].
- **2026-12-30 — Phase 1 Complete (`v0.1.0` Ready):** Built and verified `canidfold` CLI (`32/32` tests passing, `85%` coverage, `100%` on `triage.py`), completed full `UP000805418` Dog (`4,031` entries) and `UP000694391` Dingo (`2,945` entries) audits plus bounded `UP001652641` Red Fox sample (`200` entries), exported 2-target Swiss-Prot pilot FASTA (`P49823`, `P54835`), and finalized open-science repo hygiene files.
- **2026-12-30 — Phase 3 Smoke Test (`smoke_20261230`) & GPU Memory Policy Validated:** Completed LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`, `alphafold2_ptm`) runs in WSL2 Ubuntu `26.04.1 LTS` on RTX 3060 OC 12GB for both Swiss-Prot pilot targets — `P49823` (mean pLDDT `94.17`, pTM `0.900`, `68x` Model 2 speedup via pinned VRAM, `4m26s` total wall time) and `P54835` (mean pLDDT `85.26`, pTM `0.790`) — with SHA-256 checksums in `docs/RUN_LOG.md`, Mol* hero figures in `docs/assets/` / `README.md`, hardware spec in `docs/HARDWARE.md`, and `ADR-005` in `docs/DECISIONS.md`.
- **2026-12-30 — Phase 4 ModelCIF Packager (`565544c`) & `smoke_20261230` Packaging:** Added `src/canidfold/modelcif_packager.py`, strict Pydantic v2 ModelCIF models, `package-modelcif` CLI, and 12 offline tests (`44/44` suite passing). Packaged `P49823` and `P54835` into validated `.cif` files + `data/modelcif/smoke_20261230/modelcif_manifest.json` (`CC-BY-4.0`, UniProt `2026_04`, zero QA flags), verified both in Mol* with `confidence: true`, extended ADR-004 to ignore `data/modelcif/**/*.cif`, and added author ORCID to `CITATION.cff` (`920296f`).
- **2026-12-30 — Phase 2 `check-drift`, `select-cohort` & `pilot_cohort_v1` Curated:** Implemented `check-drift` and `select-cohort` CLIs plus 5 offline tests (`49/49` suite passing). Verified `0/50` drift (`0.00%`) on Domestic Dog Swiss-Prot (`UP000805418`, UniProt `2026_04`) and curated balanced 20-target `pilot_cohort_v1` (`10` Dog + `10` Red Fox, `205–617 aa`, excluding `smoke_20261230`) into `data/fasta/pilot_cohort_v1.fasta` and `data/manifests/pilot_cohort_v1.cohort.json` (`07ea516`).
- **2026-12-31 — `pilot_cohort_v1` Folded (20/20), `kalign` Stdin Fix & ModelCIF Packaged:** Completed all `20/20` AMBER-relaxed rank-1 structures in `1h49m14s` (`mean-of-means pLDDT 81.94`, `mean pTM 0.748`, top model `WDR1` `97.03` / `0.930`), fixed `kalign 2.04` non-interactive stdin EOF hang via `</dev/null` in `scripts/fold_batch.sh`, packaged `20` validated ModelCIF files (`data/modelcif/pilot_cohort_v1/modelcif_manifest.json`), and spot-checked `WDR1` + `TOMT` in Mol* (`fd77bc1`).
- **2026-12-31 — `v0.2.0` Release Prep & External Bundles Staged:** Bumped version to `0.2.0`, added `.zenodo.json` + `docs/RELEASE_NOTES_v0.2.0.md`, refreshed `README.md`, tagged `v0.2.0` (`0804054`), and staged verified Kaggle, Hugging Face, and ModelArchive bundles under `dist/`.
- **2026-12-31 — `v0.2.0` Live on Zenodo, Kaggle & Hugging Face:** Minted Zenodo version DOI `10.5281/zenodo.25821298` (concept `10.5281/zenodo.25821297`), published Kaggle (`aliceseverigoncalves/canidfold-canidae-structures`) and Hugging Face (`Sothiss/canidfold`, `43` files), and synced DOI/badges across `CITATION.cff`, `.zenodo.json`, `README.md`, `docs/RUN_LOG.md`, and `docs/JOURNAL.md` (`8e00722`).
- **2026-12-31 — `mmcif_ma.dic` Zero-Error Compliance & ModelArchive Pilot `10.5452/ma-zsjq7`:** Fixed 4 official dictionary items (`8230a23`), verified `22/22` zero-error `python-modelcif` + `mmcif_ma.dic` compliance, refreshed Kaggle + Hugging Face (`fa9f1fe0`), completed Stage 1/2 submission of pilot `ma-zsjq7` (`P49823`, `0` errors/warnings; under curation review; DOI pending publication reference) on ModelArchive (`d71fc38`), and updated `docs/MODELARCHIVE_SUBMISSION.md` for the remaining 21 models.
- **2026-12-31 — Foldseek Structural-to-Functional Annotation (`canidfold annotate`):** Added async Foldseek Web API client (`src/canidfold/foldseek.py`), Pydantic v2 annotation contracts (`FoldseekHit`, `StructureAnnotation`, `AnnotationRunMetadata`), per-DB `top_k` ranking, and Kaggle/HF export wiring (`annotations/` Parquet + Dataset Card configs); verified `22/22` `v0.2.0` ModelCIF structures against `pdb100` + `afdb_swissprot` (`0` errors, `22/22` hitting both DBs) and logged SHA-256 hashes in `docs/RUN_LOG.md`.
- **2026-12-31 — `pilot_cohort_v2` Uncharacterized Canidae Discovery (`16/16`):** Added `--uncharacterized-only` to `audit` and `select-cohort` plus repeatable `--manifest` merging to `package-modelcif`; audited Red Fox uncharacterized targets (`UP001652641`, `50/50` `local_rtx_3060`), folded `16/16` uncharacterized Dog/Red Fox TrEMBL targets (`2h24m59s`, `0` errors), packaged `16` `mmcif_ma.dic` ModelCIFs (`38` total structures), and annotated via Foldseek (`4` `prob=1.0` rescues including twilight-zone `A0A8I3PV29` → TSPY4/SET at `39.7%` seq id).

---

## Session Resumption Guidance (For Antigravity / Next Session)

1. Read `AGENTS.md`, `.agents/rules/scientific-qa.md`, `docs/HARDWARE.md`, `docs/JOURNAL.md`, and this `docs/CHECKPOINT.md` before modifying any file.
2. Check Section 2 (**In Progress** and **Next Up**) and verify `git status` + `uv run pytest -v` before starting new work.
3. Enforce ADR-001 through ADR-005 (no heavy `.parquet`/`.jsonl` commits, no `xref:alphafolddb` regressions, and mandatory pinned-VRAM exports for local WSL2 folding).
4. After completing a milestone or live audit, update Section 2 (Progress Ledger), Section 4 (Coverage/Benchmarks), Section 5 (append-only Timeline), `docs/RUN_LOG.md`, and append a new entry to `docs/JOURNAL.md`.
