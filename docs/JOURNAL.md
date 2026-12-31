# canidfold Engineering & Scientific Journal

Append-only chronological record of engineering milestones, runtime discoveries, validation results, and scientific decisions for `canidfold` (CC BY 4.0 documentation license).

> **Hygiene rule:** Never include raw diagnostic logs, unique hardware identifiers, or host-specific filesystem paths. Record heavy manifests and structure artifacts via SHA-256 checksums in [RUN_LOG.md](RUN_LOG.md).

---

## How to Append

Copy the template below to the bottom of this file, increment the three-digit entry number, and cross-link relevant commits, ADRs, figures, and checksums:

```markdown
## Entry NNN — YYYY-MM-DD: <Concise Title>
- **Phase / Scope:** <Phase X — subsystem or batch ID>
- **Summary:** <What changed, why it mattered, and key metrics>
- **Evidence & Artifacts:** <Commits, run-log links, SHA-256 hashes, figures>
- **Decisions / Next:** <ADR references and immediate follow-up>
```

---

## Entry 001 — 2026-12-30: Phase 0 & Phase 1 Baseline (`v0.1.0`)
- **Phase / Scope:** Phase 0 (API verification) & Phase 1 (Deterministic Gap Auditor CLI, `v0.1.0`)
- **Summary:** Verified live UniProtKB `2026_04` REST filtering (`database:alphafolddb` rather than the silent no-op `xref:alphafolddb`), identifying `40,608` Canidae (`taxonomy_id:9608`) entries lacking AFDB v6 links. Built the Pydantic v2-validated CLI (`audit`, `summarize`, `export-fasta`) with `Link`-header pagination, bounded async concurrency (`asyncio.Semaphore(10)`), atomic JSONL/Parquet writes, and `32/32` `respx`-mocked unit tests passing (`85%` total statement coverage, `100%` on `triage.py`). Completed full reference proteome audits for Domestic Dog (`UP000805418`, `4,031` entries) and Dingo (`UP000694391`, `2,945` entries), plus a bounded `200`-entry Red Fox (`UP001652641`) sample, and exported the 2-target Swiss-Prot pilot FASTA (`P49823`, `P54835`).
- **Evidence & Artifacts:** Baseline commit `f5e96c16c36d6e0311da6586969d2247d569e50b` (followed by `1571a8b`); audit checksums and counts recorded in [RUN_LOG.md](RUN_LOG.md); `data/fasta/pilot_local_rtx_3060.fasta` (`SHA-256: bbc826e4c7e908187b5f1bbf0e38d5dd8ab18a0c893cad457235ae4aa9b294ba`).
- **Decisions / Next:** Ratified `ADR-001` through `ADR-004` in [DECISIONS.md](DECISIONS.md) (open-weight licensing, deterministic 7-tier triage, sequence-drift provenance, and Git hygiene for heavy manifests). Proceed to local WSL2 GPU setup.

---

## Entry 002 — 2026-12-30: WSL2 Hyper-V Unblock & RTX 3060 Passthrough
- **Phase / Scope:** Phase 3 — Local GPU environment provisioning
- **Summary:** Unblocked WSL2 Hyper-V virtualization on Windows 11 Pro x64 Build `26340.9502` and verified CUDA passthrough for the ASUS TUF Gaming NVIDIA GeForce RTX 3060 OC 12GB inside WSL2 Ubuntu `26.04.1 LTS` (`NVIDIA-SMI 620.85.01` / CUDA UMD `13.5`, Windows driver `32.0.16.2147`). Provisioned an isolated, reproducible folding stack via `pixi` + LocalColabFold `1.6.3`.
- **Evidence & Artifacts:** LocalColabFold commit `1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`; full sanitized compute specification recorded in [HARDWARE.md](HARDWARE.md).
- **Decisions / Next:** Maintains strict open-weight compliance under [ADR-001](DECISIONS.md#adr-001-open-weight-licensing-only-exclude-alphafold-server--af3). Proceed to smoke-test benchmarking on `P49823`.

---

## Entry 003 — 2026-12-30: ADR-005 & 68x WSL2 VRAM Fix
- **Phase / Scope:** Phase 3 — WSL2 memory policy & performance tuning (`P49823`)
- **Summary:** Diagnosed severe PCIe 3.0 x16 host-RAM spillover under default `TF_FORCE_UNIFIED_MEMORY=1` (`--max-msa 512:1024`) on `P49823` (`388 aa` padded to `438 aa`): `14.5 GB` Shared RAM spillover (`2.4 GB` VRAM), degrading Model 1 to `2,595.7s` and Model 2 to `2,380.4s` (pLDDT `94.3`, pTM `0.901`). Pinning allocations to dedicated GDDR6 VRAM via `TF_FORCE_UNIFIED_MEMORY=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75`, and `--max-msa 256:512` (with persistent `JAX_COMPILATION_CACHE_DIR`) reduced footprint to `6.2 GB` VRAM / `0.7 GB` Shared, cutting Model 1 to `85.5s` and Model 2 to `34.9s` (**`68x` speedup**) and finishing all 5 models + GPU AMBER relaxation in `4m26s` with near-identical accuracy (mean pLDDT `94.17`, pTM `0.900`).
- **Evidence & Artifacts:** Side-by-side benchmark table in [HARDWARE.md](HARDWARE.md); canonical WSL2 export block codified in [ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy) and enforced by [`../scripts/fold_batch.sh`](../scripts/fold_batch.sh).
- **Decisions / Next:** All subsequent local WSL2 folding runs must enforce `ADR-005` exports so oversized targets fail fast instead of silently thrashing over PCIe. Run full `smoke_20261230` batch on both Swiss-Prot pilot targets.

---

## Entry 004 — 2026-12-30: `smoke_20261230` Completion, QA Checksums & Sanitized Hardware Telemetry
- **Phase / Scope:** Phase 3 — Verified pilot batch `smoke_20261230`
- **Summary:** Completed LocalColabFold `1.6.3` (`alphafold2_ptm`, `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`) for both Swiss-Prot `local_rtx_3060` pilot targets with full SHA-256 verification and sustained load telemetry capture:
  - `P49823` (`PDHA1`, `388 aa`, `P49823|9615|2|F2DEC6B9D5370AC3`): `P49823_relaxed_rank_001_alphafold2_ptm_model_2_seed_000.pdb` — mean pLDDT `94.17`, pTM `0.900`, `>=90`: `92.5%`, `>=70`: `92.8%`, `<50`: `6.7%`.
  - `P54835` (`TUFM`, `450 aa`, `P54835|9615|2|75A26E015DF22181`): `P54835_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb` — mean pLDDT `85.26`, pTM `0.790`, `>=90`: `63.6%`, `>=70`: `89.6%`, `<50`: `9.8%`.
  - Sustained telemetry: `2,025 MHz` core / `7,501 MHz` mem, `156–159 W` draw, `64 °C` GPU (`75 °C` Hot Spot), `66 °C` CPU, `0` WHEA errors.
- **Evidence & Artifacts:** [RUN_LOG.md](RUN_LOG.md) (`P49823` SHA-256: `fc6a2472bf4638c329e21ad94f81f4dde0ca4742778ef6cb520ab0dbe19e654b`; `P54835` SHA-256: `a2fd7c2f692ab41aec500bd8cd5bb5157985398282cc2152a517e6205395a37c`); sanitized hardware profile in [HARDWARE.md](HARDWARE.md).
- **Decisions / Next:** Proceed to interactive visual QA in Mol* and document results in the public repository overview.

---

## Entry 005 — 2026-12-30: Mol* Visual QA, README Hero Figures & Phase 4 / Phase 2 Fork
- **Phase / Scope:** Phase 3 QA closeout & planning fork
- **Summary:** Inspected both AMBER-relaxed rank-1 structures in Mol* colored by pLDDT, confirming well-ordered globular cores with localized low-confidence tails matching the quantitative residue distributions (`<50` pLDDT: `6.7%` on `P49823`, `9.8%` on `P54835`). Exported lightweight hero renders (`p49823_plddt.png`, `459.1 KB`; `p54835_plddt.png`, `573.1 KB`) and embedded them in a side-by-side results table in [README.md](../README.md).
- **Evidence & Artifacts:** `docs/assets/p49823_plddt.png` (`470,168` bytes), `docs/assets/p54835_plddt.png` (`586,864` bytes), [README.md](../README.md), and [CHECKPOINT.md](CHECKPOINT.md).
- **Decisions / Next:** Pending strategic fork before scaling compute:
  - **Phase 4 track (deposition readiness):** Prototype `python-modelcif` conversion and `_ma_target_ref_db_details` provenance validation using the two verified `smoke_20261230` structures.
  - **Phase 2 track (cohort expansion):** Implement `canidfold check-drift` for Canidae entries carrying `database:alphafolddb` and curate a 15–25 protein pilot cohort (`<= 850 aa`) ahead of the reproducible Phase 3 WSL2 batch runner.

---

## Entry 006 — 2026-12-30: Phase 4 ModelCIF Packager & `smoke_20261230` Packaging
- **Phase / Scope:** Phase 4 — `package-modelcif` CLI & `smoke_20261230` ModelCIF bundle
- **Summary:** Implemented `src/canidfold/modelcif_packager.py`, strict Pydantic v2 ModelCIF models in `src/canidfold/models.py`, the `package-modelcif` Typer command in `src/canidfold/cli.py`, and 12 deterministic offline tests in `tests/test_modelcif.py` (commit `565544c`). Added `_atom_site.auth_comp_id` and `_atom_site.auth_atom_id` for full Mol* author-ID compatibility, then packaged both `smoke_20261230` targets against the UniProt `2026_04` Parquet manifest and pilot FASTA with zero QA flags and zero errors:
  - `P49823` (`ODPA_CANLF` / `PDHA1`, `388 aa`, `6,034` atoms): mean pLDDT `94.17`, pTM `0.900`, `>=90`: `92.5%`, `>=70`: `92.8%`, `<50`: `6.7%`.
  - `P54835` (`EFTU_CANLF` / `TUFM`, `450 aa`, `7,016` atoms): mean pLDDT `85.26`, pTM `0.790`, `>=90`: `63.6%`, `>=70`: `89.6%`, `<50`: `9.8%`.
  - Verified both `.cif` files load cleanly in Mol* (`Biomolecular Structure Viewer`) with the pLDDT `confidence` overlay active.
- **Evidence & Artifacts:** Commit `565544c`; [RUN_LOG.md](RUN_LOG.md); `data/modelcif/smoke_20261230/P49823.cif` (`520,681` bytes, SHA-256: `fa818fc61480926ff40897c53262810f57272317b270b907c8b3f7c646c64534`); `data/modelcif/smoke_20261230/P54835.cif` (`606,597` bytes, SHA-256: `0d4232df789a87b19bd402b5e732d98df67778f53fdf8064a659667e17a6cab6`); `data/modelcif/smoke_20261230/modelcif_manifest.json` (`4,160` bytes, SHA-256: `869b2eec4fd721494d7f6b142970aba32a39d2dc7e186ade6e09e6059e17d51e`).
- **Decisions / Next:** Compliant with [ADR-001](DECISIONS.md#adr-001-open-weight-licensing-only-exclude-alphafold-server--af3) (`CC-BY-4.0`), [ADR-003](DECISIONS.md#adr-003-mandatory-uniprot-query-filter--sequence-drift-provenance) (UniProt version/CRC64/release embedded in `_ma_target_ref_db_details` and `_ma_software_parameter`), and [ADR-004](DECISIONS.md#adr-004-git-hygiene-vs-external-release-storage-for-heavy-manifests) (`data/modelcif/**/*.cif` ignored in `.gitignore`, `modelcif_manifest.json` tracked). Release tags (`v0.2.0-pilot` / `v0.3.0-modelcif`) are deferred pending review; ready to proceed with commit approval and Phase 2 pilot cohort selection.

---

## Entry 007 — 2026-12-30: Phase 2 Sequence-Drift Audit & 20-Target Pilot Cohort (`pilot_cohort_v1`)
- **Phase / Scope:** Phase 2 — `check-drift` CLI, `select-cohort` CLI, and `pilot_cohort_v1` curation
- **Summary:** Extended `src/canidfold/uniprot.py` (`only_with_afdb_xref`, `reviewed_only`) while preserving the `database:alphafolddb` invariant, added strict Pydantic v2 cohort models in `src/canidfold/models.py`, implemented `src/canidfold/cohort.py`, wired `check-drift` and `select-cohort` in `src/canidfold/cli.py` (with `no_wrap=True` on accession columns), and added 5 deterministic offline tests in `tests/test_phase2.py` (`49/49` suite passing). A bounded live `check-drift` smoke check on `UP000805418` Swiss-Prot (`--reviewed-only --limit 50`, UniProt `2026_04`) found `50/50` exact matches (`0.00%` drift, `0` 404s, `0` errors). Running `select-cohort` across the local Dog (`UP000805418`) and Red Fox (`UP001652641`) Parquet manifests (excluding `smoke_20261230`) filtered `4,231` entries down to a balanced, length-sorted 20-target cohort (`10` Dog + `10` Red Fox, `205–617 aa` across all 3 length buckets: `200–399`: `8`, `400–599`: `6`, `600–850`: `6`).
- **Evidence & Artifacts:** [RUN_LOG.md](RUN_LOG.md); `data/manifests/canidfold_drift_taxon9608_UP000805418_20261231T012924Z.meta.json` (`486` bytes, SHA-256: `7e3384edb92ee1bce079f37580e44e29b02263bf25a9399d09a6594a5c58056c`); `data/fasta/pilot_cohort_v1.fasta` (`8,821` bytes, SHA-256: `909e0a29317bf966e31f3ecaa8523ba4a213f9e517a8b45f2554a3ad2c03750c`); `data/manifests/pilot_cohort_v1.cohort.json` (`16,125` bytes, SHA-256: `965bfac56785b5d8517a4fd738318a711d5dd754d2769c06eb3d4b7485978387`).
- **Decisions / Next:** Compliant with [ADR-002](DECISIONS.md#adr-002-deterministic-afdb-v6-exclusion--hardware-triage-taxonomy), [ADR-003](DECISIONS.md#adr-003-mandatory-uniprot-query-filter--sequence-drift-provenance), and [ADR-004](DECISIONS.md#adr-004-git-hygiene-vs-external-release-storage-for-heavy-manifests). Ready to execute Phase 3 WSL2 folding on `data/fasta/pilot_cohort_v1.fasta` via [`../scripts/fold_batch.sh`](../scripts/fold_batch.sh) under [ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy), then close out and package with `package-modelcif`.

---

## Entry 008 — 2026-12-31: `pilot_cohort_v1` Completed (20/20), `kalign` Stdin Fix & ModelCIF Packaging
- **Phase / Scope:** Phase 3 batch folding & Phase 4 ModelCIF packaging — `pilot_cohort_v1` (`10` Dog + `10` Red Fox, `205–617 aa`)
- **Summary:** Initial background launch stalled after MSA/template download (`39s`) because `kalign 2.04` blocks on `anon_pipe_read` reading `stdin` when `stdin` is an open pipe rather than a terminal or `/dev/null`. Redirecting `</dev/null` unblocked template alignment immediately (now baked into [`../scripts/fold_batch.sh`](../scripts/fold_batch.sh)). All `20/20` AMBER-relaxed rank-1 structures completed cleanly in **`1h49m14s`** (`0` errors, mean-of-means pLDDT `81.94`, range `66.55–97.03`, mean pTM `0.748`), led by `A0A8I3MUB7` (`WDR1`, Dog, `97.03` pLDDT / `0.930` pTM), `A0ABM4XVB4` (`TOMT`, Red Fox, `95.87` pLDDT / `0.900` pTM), `A0A8I3P0M9` (`PSMB9`, Dog, `92.20` pLDDT / `0.880` pTM), and `A0A8I3MVI5` (`PTGS2`, Dog, `91.96` pLDDT / `0.890` pTM). Only two expected intrinsically disordered tails triggered QA flags (`A0A8I3MMS7` / `HSPB1`: `low_mean_plddt,high_disorder`; `A0ABM4ZIA4` / `DYRK2`: `high_disorder`). All `20` targets packaged and round-trip validated into ModelCIF (`10,709,836` bytes total, `.gitignore`d per ADR-004); `A0A8I3MUB7.cif` and `A0ABM4XVB4.cif` spot-checked in Mol* (`confidence: true`).
- **Evidence & Artifacts:** [RUN_LOG.md](RUN_LOG.md); [`../scripts/fold_batch.sh`](../scripts/fold_batch.sh) (`</dev/null` fix); `data/modelcif/pilot_cohort_v1/modelcif_manifest.json` (`38,127` bytes, SHA-256: `74ab363536e7570cd30395b08338cf8afa0453c3ffdaa8ca3ff2c5481873ccc7`).
- **Decisions / Next:** Ready for review and commit of `scripts/fold_batch.sh`, `data/modelcif/pilot_cohort_v1/modelcif_manifest.json`, and updated docs. Next milestones: release tagging (`v0.2.0-pilot` / `v0.3.0-modelcif` when ready), optional ModelArchive / Zenodo upload of the `pilot_cohort_v1` bundle, and expanded TrEMBL drift scan (`canidfold check-drift`).

---

## Entry 009 — 2026-12-31: `v0.2.0` Release Prep, Kaggle/HF/ModelArchive Staging & `.zenodo.json`
- **Phase / Scope:** Phase 4 — Release preparation (`v0.2.0`), dataset exports, Zenodo & ModelArchive deposition staging
- **Summary:** Bumped package and citation metadata from `0.1.0` to `0.2.0` (`pyproject.toml`, `CITATION.cff`, `src/canidfold/__init__.py`, `models.py`, `cohort.py`, `modelcif_packager.py`, `dataset_export.py`), replaced the `pyproject.toml` description placeholder, and added `.zenodo.json` linking GitHub, Kaggle (`aliceseverigoncalves/canidfold-canidae-structures`), and Hugging Face (`sothiss/canidfold`) with author ORCID `0009-0003-0048-8982`. Staged three hygiene-checked, checksummed bundles under ignored `dist/` covering all `22` validated ModelCIF structures (`smoke_20261230` + `pilot_cohort_v1`), `5` Parquet manifests, and `2` FASTAs:
  - Kaggle (`dist/kaggle-export`): `41` files, `25,176,174` bytes (`bundle_manifest.json` SHA-256: `da7763343532a87536db9801ca27b17f87e241c02fe0a922afbe3ef863425de2`).
  - Hugging Face (`dist/hf-export`): `41` files, `25,177,993` bytes (`bundle_manifest.json` SHA-256: `80debc7a7cf54afcd1b0fc478092cc051e176b313299fbd240695da8ce4dafdd`).
  - ModelArchive (`dist/modelarchive-bundle`): `26` files (`22` verified `.cif` + `DATA_LICENSE` + `CITATION.cff` + `modelarchive_deposition_table.csv` + `SHA256SUMS.txt`), `11,852,872` bytes (`SHA256SUMS.txt` SHA-256: `ad21b24c2b3f08830695da1ad8e441357ec00391450e77500465886d09028f02`).
- **Evidence & Artifacts:** [RELEASE_NOTES_v0.2.0.md](RELEASE_NOTES_v0.2.0.md), [`.zenodo.json`](../.zenodo.json), [`../CITATION.cff`](../CITATION.cff), [`../README.md`](../README.md).
- **Decisions / Next:** Ready for review and approval to commit, tag annotated `v0.2.0`, push to GitHub, and execute external uploads to Kaggle, Hugging Face, Zenodo, and ModelArchive.

---

## Entry 010 — 2026-12-31: `v0.2.0` Live on Zenodo, Kaggle & Hugging Face
- **Phase / Scope:** Phase 4 — Public release publication (`v0.2.0`, commit `0804054`)
- **Summary:** Published `canidfold v0.2.0` publicly across three permanent/open repositories (all `CC-BY-4.0` data, `MIT` code, `22` validated ModelCIF structures across `smoke_20261230` and `pilot_cohort_v1`, UniProt `2026_04`):
  - **Zenodo:** GitHub Release on `v0.2.0` minted version DOI `10.5281/zenodo.25821298` (record `25821298`) and concept DOI `10.5281/zenodo.25821297`.
  - **Kaggle:** `aliceseverigoncalves/canidfold-canidae-structures` (`16,146,543` bytes compressed, `.parquet` preserved with `-t`).
  - **Hugging Face:** `Sothiss/canidfold` (exact-case namespace, commit `e37648b0ab074da48e84d041b245b134efd6ac19`, `43` verified remote files).
- **Evidence & Artifacts:** [RUN_LOG.md](RUN_LOG.md), [`../CITATION.cff`](../CITATION.cff) (DOI + concept DOI), [`.zenodo.json`](../.zenodo.json) (exact-case HF URL), [`../README.md`](../README.md) (DOI, HF, and Kaggle badges).
- **Decisions / Next:** Only ModelArchive web deposition (`dist/modelarchive-bundle`, `22` `.cif` structures, `SHA256SUMS.txt` verified) remains from Phase 4, alongside expanded TrEMBL drift auditing (`canidfold check-drift`) and `pilot_cohort_v2`.

---

## Entry 011 — 2026-12-31: Official `mmcif_ma.dic` Zero-Error Compliance, Mirror Refresh & ModelArchive Pilot `10.5452/ma-zsjq7`
- **Phase / Scope:** Phase 4 — ModelCIF schema compliance & ModelArchive pilot deposition (`8230a23`)
- **Summary:** Official `ihm.dictionary` validation against `mmcif_ma.dic` surfaced 4 dictionary-strictness items (`_ma_software_parameter.parameter_id`, `_atom_type.symbol`, unquoted `?`/`.` tokens, and non-dictionary items removed + `is_primary=YES`). Fixed `src/canidfold/modelcif_packager.py`, re-packaged all `22/22` structures with zero errors in both `python-modelcif` and official `mmcif_ma.dic` (`54/54` tests passing), and refreshed Kaggle and Hugging Face (`commit fa9f1fe0dc9e14f922352716ce77ab4265b367c6`). Uploaded `P49823.cif` to ModelArchive as pilot **`10.5452/ma-zsjq7`** (`1 peptide, 1 chain, 6034 atoms, 0 HETATMs`; zero errors/warnings; auto-populated `Project Name`, `Citations`, and `Materials & Modelling Protocol`). Attached `p49823_plddt.png` to `Project Overview`; all `8/8` tabs green/checked.
- **Evidence & Artifacts:** Commit `8230a23`; [MODELARCHIVE_SUBMISSION.md](MODELARCHIVE_SUBMISSION.md); [RUN_LOG.md](RUN_LOG.md); `dist/canidfold_modelarchive_v0.2.0.zip` (`2,767,830` bytes, SHA-256: `8644c64aaf721c4585f22d581fb51b83e46abde4cf92f7611fbb85e8c8a7efb3`); ModelArchive pilot `https://modelarchive.org/doi/10.5452/ma-zsjq7`.
- **Decisions / Next:** Coordinate batch deposition of the remaining 21 models (`P54835` + `pilot_cohort_v1`) via `help-modelarchive@unibas.ch` referencing `10.5452/ma-zsjq7`, then proceed to expanded TrEMBL drift audit (`canidfold check-drift`) or `pilot_cohort_v2`.

---

## Entry 012 — 2026-12-31: Foldseek Structure-to-Function Loop & `pilot_cohort_v2` Dark Proteome Discovery (`16/16`)
- **Phase / Scope:** Phase 4/5 — Foldseek Web API annotation (`canidfold annotate`), export wiring, and `pilot_cohort_v2` uncharacterized TrEMBL folding & functional rescue
- **Summary:** Built `canidfold annotate` (`src/canidfold/foldseek.py`, `FoldseekHit` / `StructureAnnotation` / `AnnotationRunMetadata` in `models.py`, per-database `top_k` retention, `tests/test_foldseek.py`) and wired `data/annotations/` into `export-kaggle` and `export-hf`. Annotated all `22/22` `v0.2.0` models against `pdb100` + `afdb_swissprot` (`0` errors, `22/22` hitting both DBs). Added `--uncharacterized-only` to `audit` and `select-cohort`, audited Red Fox uncharacterized targets (`UP001652641`, `50/50` clean `local_rtx_3060`), and curated `pilot_cohort_v2` (`16` uncharacterized TrEMBL targets: `6` Dog `63–272 aa` + `10` Red Fox `206–640 aa`). Folded all `16/16` in WSL2 (`2h24m59s`, `ADR-005`), added repeatable `--manifest` merging to `package-modelcif`, packaged `16/16` `mmcif_ma.dic` ModelCIFs, and ran Foldseek: `4` targets gained `prob=1.0` functional rescues—including `A0A8I3PV29` (Dog, `272 aa`, pLDDT `74.72`) → TSPY4 / SET core at `39.7%` sequence identity, `A0A8I3S210` (Dog, `79 aa`, pLDDT `78.82`) → Beta-defensin 130, and Red Fox `A0ABM5AVS3` + `A0ABM5B7N4` → ZNF211 (`5wjq_D`), plus suggestive `A0A8I3PNV0` → Beta-defensin 33 (`prob=0.837`) and `11` disordered/dark proteome entries.
- **Evidence & Artifacts:** Commit `fbaca15`; [RUN_LOG.md](RUN_LOG.md); `data/fasta/pilot_cohort_v2.fasta`; `data/manifests/pilot_cohort_v2.cohort.json`; `data/modelcif/pilot_cohort_v2/modelcif_manifest.json`; `data/annotations/{v0.2.0,pilot_cohort_v2}_foldseek_pdb100_swissprot.meta.json`.
- **Decisions / Next:** Stage refreshed `v0.3.0` Kaggle and Hugging Face bundles in `dist/` (now `38` ModelCIF structures across `3` batches + `2` Foldseek annotation Parquets), commit `pilot_cohort_v2` metadata/docs, and push updates to Kaggle/HF.
