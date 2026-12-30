# Project Checkpoint: canidfold

**Project Name:** `canidfold`
**Core Objective:** Deterministic structural biology gap auditor and ModelCIF preparation pipeline for the Canidae family (`taxonomy_id:9608`), producing open-licensed, provenance-pinned datasets ready for ModelArchive and 3D-Beacons deposition[cite: 7, 8].
**Current Phase / Milestone:** End of Phase 1 (Deterministic Gap Auditor CLI verified; preparing clean `v0.1.0` initial GitHub commit and entering Phase 2: Sequence QA & Pilot Cohort Selection).
**Workspace:** `canidfold` repo root (Python 3.12.13, `uv`, Antigravity workspace with `AGENTS.md`, `.agents/rules/scientific-qa.md`, `.agents/skills/audit-canidae/SKILL.md`).

---

## 1. Active Context

- **Current Focus:** Ready to publish clean `v0.1.0` initial GitHub commit and transition to Phase 2 cohort curation & `check-drift`.
- **Working Branch / Scope:** `main` (pre-initial commit). Code scope is CPU-only auditing and FASTA export; local GPU folding (WSL2 / RTX 3060 12GB) is gated behind Phase 2 cohort approval.
- **Active Hypotheses / Open Questions:**
  - *Canis lupus familiaris* (`UP000805418`) has `4,031` UniProtKB entries lacking `database:alphafolddb`; `246` fell into `local_rtx_3060` (`<= 850 aa`, now `245` after moving 15 aa `A0A8I3P5N5` to `below_afdb_min_length`), of which `2` (`P49823`, `P54835`) are Swiss-Prot reviewed and the remaining TrEMBL entries span `50–199 aa` (70) and `200–850 aa` (175).
  - Red Fox (`UP001652641`) accounts for `31,864` of the `40,608` Canidae entries lacking `database:alphafolddb` (~78%), indicating a post-`2025_03` proteome that missed the AFDB v6 freeze (`198/200` sampled `200–850 aa` non-fragment entries are clean `local_rtx_3060` targets).
  - Dingo (`UP000694391`, `2,945` entries) has `0` `local_rtx_3060` gaps — every non-quarantined missing entry lies above the AFDB cutoff wall (`2,607` `cloud_burst`, `335` `domain_split_required`, `3` `ambiguous_residues`).
  - Silent sequence drift among Canidae entries that *do* have `database:alphafolddb` has not yet been sampled live (planned for Phase 2 `check-drift` subcommand).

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

### In Progress
- None (awaiting user `v0.1.0` commit, push, and tag).

### Next Up (Prioritized)
1. **Publish `v0.1.0` to GitHub:** User reviews `git status`, confirms no `.parquet`/`.jsonl` blobs are staged, commits to `main`, pushes, and tags `v0.1.0`.
2. **Phase 2 Cohort Selection & Drift Audit:** Implement `canidfold check-drift` against Canidae entries that carry `database:alphafolddb` and curate a 15–25 protein pilot cohort (`<= 850 aa`).
3. **Phase 3 Kickoff (WSL2 / RTX 3060 12GB):** Install LocalColabFold inside native WSL2 (`~/canidfold-fold`), enable `JAX_COMPILATION_CACHE_DIR`, and smoke-test folding on `P49823` and `P54835`.

### Blockers & Technical Debt
- **Debt-03:** Live sequence-drift scanning against entries that *do* carry `database:alphafolddb` is not yet implemented (`canidfold check-drift`).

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

---

## 4. Test Coverage & Quality Logs

- **Test Commands:**
  - `uv run ruff check .`
  - `uv run pytest -v`
  - `uv run pytest --cov=canidfold --cov-report=term-missing`
- **Coverage Metrics (as of 2026-12-30):**
  - Unit Test Suite: **32/32 passed in `0.59s`** (`Python 3.12.13`, `pytest 9.2.0`, `pytest-cov 7.1.0`, `respx 0.23.1`).
  - Statement Coverage: **85% total (`675` statements, `101` missed)**
    - `src/canidfold/__init__.py`: **80%** (`5` stmts, `1` miss)
    - `src/canidfold/afdb.py`: **73%** (`93` stmts, `25` miss)
    - `src/canidfold/cli.py`: **84%** (`211` stmts, `34` miss)
    - `src/canidfold/models.py`: **95%** (`131` stmts, `6` miss)
    - `src/canidfold/triage.py`: **100%** (`58` stmts, `0` miss)
    - `src/canidfold/uniprot.py`: **80%** (`177` stmts, `35` miss)
- **Critical Paths Verified:**
  - `tests/test_triage.py`: Length boundaries (`15`, `16`, `850`, `851`, `1000`, `1001`, `2700`, `2701`), ambiguous residues (`X`, `B`, `Z`, `J`), selenoprotein (`U`) precedence, `database:alphafolddb` invariant, `Link`-header pagination + retry, reviewed vs unreviewed parsing, malformed-record exceptions, AFDB exact match / drift / 404 / retry exhaustion across all 6 pinned accessions (`P49823`, `A0ABM4Y7F2`, `P49894`, `P01874`, `Q8WMS6`, `O97592`), CLI end-to-end (`audit`, `summarize`, `export-fasta`), and empty manifest handling[cite: 8].
  - Live Parquet Integrity (`UP000805418`): `4,031 / 4,031` rows, `0` nulls in all required provenance columns.
- **Uncovered / Fragile Areas:**
  - Live HTTP `200` drift path tested only with `respx` mocks (no live drift integration test yet).
  - Error-path branches in `afdb.py` (73%) and `uniprot.py` (80%) can be expanded in Phase 2.
- **Performance / Throughput Benchmark:**
  - Live Dog full audit (`4,031` entries, `Semaphore(10)`): **`1m32s`** (~43.8 entries/sec), `0` HTTP 429/5xx failures.
  - Live Dingo full audit (`2,945` entries, `Semaphore(10)`): **`1m10s`** (~42.1 entries/sec), `0` HTTP 429/5xx failures.

---

## 5. Milestone Timeline

- **2026-12-30 — Phase 0 Complete:** Verified UniProtKB `database:alphafolddb` filtering, identified `40,608` Canidae entries lacking AFDB links, and cataloged real edge cases (`P49823`, `A0ABM4Y7F2`, `P49894`, `P01874`, `Q8WMS6`, `O97592`)[cite: 7, 8].
- **2026-12-30 — Phase 1 Complete (`v0.1.0` Ready):** Built and verified `canidfold` CLI (`32/32` tests passing, `85%` coverage, `100%` on `triage.py`), completed full `UP000805418` Dog (`4,031` entries) and `UP000694391` Dingo (`2,945` entries) audits plus bounded `UP001652641` Red Fox sample (`200` entries), exported 2-target Swiss-Prot pilot FASTA (`P49823`, `P54835`), and finalized open-science repo hygiene files.

---

## Session Resumption Guidance (For Antigravity / Next Session)

1. Read `AGENTS.md`, `.agents/rules/scientific-qa.md`, and this `docs/CHECKPOINT.md` before modifying any file.
2. Check Section 2 (**In Progress** and **Next Up**) and verify `git status` + `uv run pytest -v` before starting new work.
3. Enforce ADR-001 through ADR-004 (especially no heavy `.parquet`/`.jsonl` commits and no `xref:alphafolddb` regressions).
4. After completing a milestone or live audit, update Section 2 (Progress Ledger), Section 4 (Coverage/Benchmarks), Section 5 (append-only Timeline), and `docs/RUN_LOG.md`.
