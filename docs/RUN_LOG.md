# canidfold Run Log

Append-only register of live UniProtKB / AlphaFold DB v6 audits, exported FASTA artifacts, and ModelCIF packaging runs, with exact disk byte sizes and SHA-256 checksums. Heavy `.jsonl`/`.parquet` manifests and `.cif` structure files (`data/modelcif/**/*.cif`) are excluded from Git (see ADR-004); `*.meta.json`, `modelcif_manifest.json`, and checksums remain tracked for GitHub Release / Zenodo archival.

---

## 2026-12-30 — Canidae 50-Entry Smoke Audit (`taxonomy_id:9608`)

- **Command:** `uv run canidfold audit --limit 50`
- **Timestamp (UTC):** `2026-12-30T18:53:22.851269+00:00`
- **UniProt Release:** `2026_04`
- **Query:** `(taxonomy_id:9608) AND NOT (database:alphafolddb)`
- **Counts:** `X-Total-Results = 40,608` | `exported_count = 50` (limited) | `afdb_errors = 0` | `drift = 0`
- **Breakdown:** `fragment`: 24, `ambiguous_residues`: 15, `exceeds_afdb_length`: 6, `missing_in_afdb`: 4, `selenoprotein`: 1 (`local_rtx_3060`: 2 — `P49823`, `P54835`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_taxon9608_20261230T185322Z.jsonl` | 70,693 | `8a01137714e413a2e977024ff4c4049747c54d02caa686fa802c3507302e2e46` |
| `data/manifests/canidfold_taxon9608_20261230T185322Z.parquet` | 48,425 | `1ea4c330e7ef282d16ff36f6b4ac34489eec27154089bc96338e970eef512216` |
| `data/manifests/canidfold_taxon9608_20261230T185322Z.meta.json` | 405 | `c42c1743599dc7eea576fe04c8b223d181f0d450da3a07a632e0b05ec2b35687` |

---

## 2026-12-30 — Pilot Swiss-Prot FASTA Export (`local_rtx_3060`)

- **Command:** `uv run canidfold export-fasta data/manifests/canidfold_taxon9608_20261230T185322Z.jsonl --tier local_rtx_3060 --limit 25 --out data/fasta/pilot_local_rtx_3060.fasta`
- **Entries (2):**
  - `>P49823|9615|2|F2DEC6B9D5370AC3` (388 aa)
  - `>P54835|9615|2|75A26E015DF22181` (450 aa)

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/fasta/pilot_local_rtx_3060.fasta` | 926 | `bbc826e4c7e908187b5f1bbf0e38d5dd8ab18a0c893cad457235ae4aa9b294ba` |

---

## 2026-12-30 — Full Domestic Dog Reference Proteome Audit (`UP000805418`)

- **Command:** `uv run canidfold audit --proteome UP000805418`
- **Duration:** `1m32s`
- **Timestamp (UTC):** `2026-12-30T18:58:29.420700+00:00`
- **UniProt Release:** `2026_04`
- **Query:** `(taxonomy_id:9608) AND NOT (database:alphafolddb) AND (proteome:UP000805418)`
- **Counts:** `X-Total-Results = 4,031` | `exported_count = 4,031` | `afdb_errors = 0` | `drift = 0`
- **Triage (pre-`below_afdb_min_length` / `exceeds_trembl_afdb_length`):** `cloud_burst`: 3,302, `domain_split_required`: 439, `local_rtx_3060`: 246 (1 entry `< 16 aa`: `A0A8I3P5N5`, 15 aa), `quarantine_do_not_fold`: 40, `local_rtx_3060_caution`: 3, `special_selenoprotein`: 1.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.jsonl` | 10,358,694 | `a2abff920674f90c2f4b2225a33be11b1abfcde60b3120d6111b5b123101b623` |
| `data/manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.parquet` | 7,391,053 | `a5e93769d1d91b29e474a4804ac0bdfb48b47d0828e7720518cf5e9096930ce5` |
| `data/manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.meta.json` | 444 | `0031e2985e1595a5d6d8fcf9817477711fc9729ec5f288cb47cd1b8c3a2a9acd` |

---

## 2026-12-30 — Bounded Red Fox Sample Audit (`UP001652641`, limit 200)

- **Command:** `uv run canidfold audit --proteome UP001652641 --min-len 200 --max-len 850 --exclude-fragments --limit 200 --out-dir data/manifests`
- **Timestamp (UTC):** `2026-12-30T19:07:43.497049+00:00`
- **UniProt Release:** `2026_04`
- **Query:** `(taxonomy_id:9608) AND NOT (database:alphafolddb) AND (proteome:UP001652641) AND (length:[200 TO 850]) AND (fragment:false)`
- **Counts:** `X-Total-Results = 16,629` | `exported_count = 200` (limited) | `afdb_errors = 0` | `drift = 0`
- **Triage:** `local_rtx_3060`: 198 (`missing_in_afdb`), `quarantine_do_not_fold`: 2 (`ambiguous_residues`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_taxon9608_UP001652641_20261230T190743Z.jsonl` | 254,514 | `8343a117949bb8b23aeb0c431a554227daa732acf1dafd7eed2a07b38973d795` |
| `data/manifests/canidfold_taxon9608_UP001652641_20261230T190743Z.parquet` | 105,237 | `47f78563c9fd096f9000235667759471cfa14f446a2f8479d72701f454654a6e` |
| `data/manifests/canidfold_taxon9608_UP001652641_20261230T190743Z.meta.json` | 518 | `af2b026f8caa3a5df07c293fec290932555f468c7cb9b9df6b70f1b01b1a928a` |

---

## 2026-12-30 — Full Dingo Reference Proteome Audit (`UP000694391`)

- **Command:** `uv run canidfold audit --proteome UP000694391 --out-dir data/manifests`
- **Duration:** `1m10s`
- **Timestamp (UTC):** `2026-12-30T19:07:51.321589+00:00`
- **UniProt Release:** `2026_04`
- **Query:** `(taxonomy_id:9608) AND NOT (database:alphafolddb) AND (proteome:UP000694391)`
- **Counts:** `X-Total-Results = 2,945` | `exported_count = 2,945` | `afdb_errors = 0` | `drift = 0`
- **Triage (pre-`exceeds_trembl_afdb_length`):** `cloud_burst`: 2,607, `domain_split_required`: 335, `quarantine_do_not_fold`: 3 (`ambiguous_residues`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_taxon9608_UP000694391_20261230T190751Z.jsonl` | 7,826,961 | `d4571e1a082b8e1893d8a3d24c1453136b6afb3675e3ea2b6ddfe3f63e227bb4` |
| `data/manifests/canidfold_taxon9608_UP000694391_20261230T190751Z.parquet` | 5,677,390 | `d7d49d8603fed6427191f75501124da6f040e901b945ded6afb84482bdab8200` |
| `data/manifests/canidfold_taxon9608_UP000694391_20261230T190751Z.meta.json` | 475 | `af6ba442b9e09b6664097d4e00ea6813e46267179eac3154ca362a99fb298f42` |

---

## 2026-12-30 — Phase 3 WSL2 Folding Smoke Test (`smoke_20261230`)

- **Software:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`), `alphafold2_ptm`
- **Parameters:** `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`
- **Hardware & Memory Policy:** RTX 3060 OC 12GB in WSL2 Ubuntu `26.04.1 LTS` under [ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy) (see [HARDWARE.md](HARDWARE.md))
- **Input FASTA:** `data/fasta/pilot_local_rtx_3060.fasta` (`2` Swiss-Prot reviewed `local_rtx_3060` targets)

| Target | Length | Provenance Header | Rank 1 Structure | Mean pLDDT | pTM | `>=90` | `>=70` | `<50` | SHA-256 |
|---|---:|---|---|---:|---:|---:|---:|---:|---|
| `P49823` (`PDHA1`) | `388 aa` | `P49823\|9615\|2\|F2DEC6B9D5370AC3` | `P49823_relaxed_rank_001_alphafold2_ptm_model_2_seed_000.pdb` | `94.17` | `0.900` | `92.5%` | `92.8%` | `6.7%` | `fc6a2472bf4638c329e21ad94f81f4dde0ca4742778ef6cb520ab0dbe19e654b` |
| `P54835` (`TUFM`) | `450 aa` | `P54835\|9615\|2\|75A26E015DF22181` | `P54835_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb` | `85.26` | `0.790` | `63.6%` | `89.6%` | `9.8%` | `a2fd7c2f692ab41aec500bd8cd5bb5157985398282cc2152a517e6205395a37c` |

- **Mol* pLDDT Visualization Figures (committed):**
  - `docs/assets/p49823_plddt.png` (`470,168` bytes)
  - `docs/assets/p54835_plddt.png` (`586,864` bytes)

---

## 2026-12-30 — Phase 4 ModelCIF Packaging (`smoke_20261230`)

- **Packager Commit:** `565544c` (`feat(phase4): add ModelCIF packager CLI, provenance validation, and offline tests`, plus `_atom_site.auth_comp_id` / `_atom_site.auth_atom_id` addition for Mol* compatibility)
- **Command:** `uv run canidfold package-modelcif --run-dir runs/smoke_20261230 --out-dir data/modelcif/smoke_20261230 --manifest data/manifests/canidfold_taxon9608_20261230T185322Z.parquet --fasta data/fasta/pilot_local_rtx_3060.fasta`
- **Packaged Timestamp (UTC):** `2026-12-31T01:00:47.317167Z`
- **Provenance & Licensing:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`), `alphafold2_ptm`, UniProt `2026_04` (`last_sequence_update_date: 2026-01-28`, `taxon_id: 9615`, `UP000805418`), license `CC-BY-4.0` (ADR-001).

| Target | Length | Atoms | Provenance Header | Model | Mean pLDDT | pTM | `>=90` | `>=70` | `<50` | QA Flags | Validated |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---|---|
| `P49823` (`ODPA_CANLF` / `PDHA1`) | `388 aa` | `6,034` | `P49823\|9615\|2\|F2DEC6B9D5370AC3` | `model_2` (relaxed, seed `0`) | `94.17` | `0.900` | `92.5%` | `92.8%` | `6.7%` | none | yes |
| `P54835` (`EFTU_CANLF` / `TUFM`) | `450 aa` | `7,016` | `P54835\|9615\|2\|75A26E015DF22181` | `model_3` (relaxed, seed `0`) | `85.26` | `0.790` | `63.6%` | `89.6%` | `9.8%` | none | yes |

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/modelcif/smoke_20261230/P49823.cif` | 520,681 | `fa818fc61480926ff40897c53262810f57272317b270b907c8b3f7c646c64534` |
| `data/modelcif/smoke_20261230/P54835.cif` | 606,597 | `0d4232df789a87b19bd402b5e732d98df67778f53fdf8064a659667e17a6cab6` |
| `data/modelcif/smoke_20261230/modelcif_manifest.json` | 4,160 | `869b2eec4fd721494d7f6b142970aba32a39d2dc7e186ade6e09e6059e17d51e` |

- **Mol* Sidecar Check:** Both `P49823.cif` and `P54835.cif` loaded in the Biomolecular Structure Viewer (Mol*) with `confidence: true` and zero load errors.
- **Git Policy (ADR-004):** `data/modelcif/**/*.cif` files are `.gitignore`d; `data/modelcif/smoke_20261230/modelcif_manifest.json` stays tracked in Git.

---

## 2026-12-30 — Phase 2 Sequence-Drift Smoke Check (`UP000805418`, Swiss-Prot, limit 50)

- **Command:** `uv run canidfold check-drift --proteome UP000805418 --reviewed-only --limit 50 --out-dir data/manifests`
- **Timestamp (UTC):** `2026-12-31T01:29:24.289440Z`
- **UniProt Release:** `2026_04`
- **Query:** `(taxonomy_id:9608) AND (database:alphafolddb) AND (proteome:UP000805418) AND (reviewed:true)`
- **Counts:** `X-Total-Results = 809` | `checked = 50` (limited) | `already_modeled = 50` | `drifted = 0` (`0.00%`) | `missing_despite_xref = 0` | `afdb_errors = 0`

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_drift_taxon9608_UP000805418_20261231T012924Z.jsonl` | 64,032 | `22cb4d1fa6b60e59d859afdee31c117c6ac946dacfc7778feb41075085401224` |
| `data/manifests/canidfold_drift_taxon9608_UP000805418_20261231T012924Z.parquet` | 42,463 | `227115c03d48394691b59f273df5c8087abb046085f4e8fb4c1574c3790a5ef9` |
| `data/manifests/canidfold_drift_taxon9608_UP000805418_20261231T012924Z.meta.json` | 486 | `7e3384edb92ee1bce079f37580e44e29b02263bf25a9399d09a6594a5c58056c` |

---

## 2026-12-30 — Phase 2 Pilot Cohort Selection (`pilot_cohort_v1`, 20 targets)

- **Command:** `uv run canidfold select-cohort --manifest data/manifests/canidfold_taxon9608_UP000805418_20261230T185829Z.parquet --manifest data/manifests/canidfold_taxon9608_UP001652641_20261230T190743Z.parquet --exclude-modelcif data/modelcif/smoke_20261230/modelcif_manifest.json --count 20 --min-len 200 --max-len 850 --out-fasta data/fasta/pilot_cohort_v1.fasta --out-cohort data/manifests/pilot_cohort_v1.cohort.json`
- **Funnel:** `4,231` loaded → `443` `local_rtx_3060` (reclassified) → `373` (`200–850 aa`) → `371` (excluding `P49823`, `P54835`) → `356` (annotation QA) → `355` (CRC64 dedupe) → `276` (gene dedupe) → `20` selected.
- **Composition:** `10` Domestic Dog (`9615`) + `10` Red Fox (`9627`), length `205–617 aa` (`200–399`: `8`, `400–599`: `6`, `600–850`: `6`), length-sorted ascending (`NME3`, `HSPB1`, `PSMB9`, `IFNK`, `FXN`, `LRAT`, `NOG`, `TOMT`, `MAP2K2`, `MAP2K4`, `OPRM1`, `MLNR`, `DRD2`, `ENTPD5`, `DYRK2`, `PTGS2`, `WDR1`, `XRCC6`, `RYK`, `SLC6A2`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/fasta/pilot_cohort_v1.fasta` | 8,821 | `909e0a29317bf966e31f3ecaa8523ba4a213f9e517a8b45f2554a3ad2c03750c` |
| `data/manifests/pilot_cohort_v1.cohort.json` | 16,125 | `965bfac56785b5d8517a4fd738318a711d5dd754d2769c06eb3d4b7485978387` |

---

## 2026-12-31 — Phase 3 Folding & Phase 4 ModelCIF Packaging (`pilot_cohort_v1`, 20 targets)

- **Software & Commit:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`), `alphafold2_ptm`, license `CC-BY-4.0` (ADR-001).
- **Parameters & Policy:** `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`, `--sort-queries-by length`, `--recompile-padding 50`, `--random-seed 0`, `</dev/null` (prevents `kalign 2.04` stdin EOF hang in non-interactive runs; see [JOURNAL.md](JOURNAL.md) Entry `008`), RTX 3060 OC 12GB WSL2 under [ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy).
- **Wall Time:** `1h49m14s` (`20/20` relaxed rank-1 completions, `0` errors; mean-of-means pLDDT `81.94`, range `66.55–97.03`, mean pTM `0.748`).
- **Packaged Bundle:** `data/modelcif/pilot_cohort_v1/modelcif_manifest.json` (`38,127` bytes, SHA-256 `74ab363536e7570cd30395b08338cf8afa0453c3ffdaa8ca3ff2c5481873ccc7`; `20` validated `.cif` files totaling `10,709,836` bytes, `.gitignore`d per ADR-004).
- **QA Flags (expected intrinsic disorder):** `A0A8I3MMS7` (`HSPB1`: `low_mean_plddt,high_disorder`), `A0ABM4ZIA4` (`DYRK2`: `high_disorder`). All other `18` targets: `none`.
- **Mol* Spot-Check:** `A0A8I3MUB7.cif` (`WDR1`, `97.03` pLDDT) and `A0ABM4XVB4.cif` (`TOMT`, `95.87` pLDDT) loaded cleanly in Biomolecular Structure Viewer (Mol*) with `confidence: true`.

| Target (Gene, Taxon) | Length | Provenance Header | Model | Mean pLDDT | pTM | `>=90` | `>=70` | `<50` | QA Flags | Source PDB SHA-256 | ModelCIF SHA-256 |
|---|---:|---|---|---:|---:|---:|---:|---:|---|---|---|
| `A0A3Q7S1C0` (`NOG`, 9627) | `256 aa` | `A0A3Q7S1C0\|9627\|2\|FFD30ACCC7CF058E` | `1` | `81.54` | `0.700` | `62.1%` | `75.8%` | `13.7%` | none | `c9575302abc0b758aeae4dff075e0a1f583d520c641d9e0805fb07905a271a07` | `6f7e0cdc7b266a8675c8b536bfd39ce8ea0df54761a56916475b005c69ca1e12` |
| `A0A3Q7UIY7` (`XRCC6`, 9627) | `608 aa` | `A0A3Q7UIY7\|9627\|2\|2FF73B06FFEC503A` | `2` | `84.05` | `0.770` | `57.1%` | `87.2%` | `8.9%` | none | `e7e62a5b58af9aeb85286c7ba46cd48ee43bb45857a841edd494856e7a4fb077` | `74f1076f8845f41e80dafe00ffc6794cbba16aff7e7d6c2d973538198ffb47dc` |
| `A0A8I3MI46` (`FXN`, 9615) | `211 aa` | `A0A8I3MI46\|9615\|1\|8DD7617C3874F6BF` | `1` | `73.29` | `0.580` | `43.1%` | `56.4%` | `22.3%` | none | `cd58c15c1320b1c8c31fb2a4980d9c2a713755aaad9030e564ebea0e7d81eae5` | `e0cf3be8a56c05f3a9859c7404099496ae6f0af38a22eca7df137cbceb0ca09b` |
| `A0A8I3MLX3` (`SLC6A2`, 9615) | `617 aa` | `A0A8I3MLX3\|9615\|1\|04DE2C8BDCB409B7` | `4` | `85.78` | `0.860` | `66.6%` | `87.7%` | `8.9%` | none | `d7718f4e5e1a1f9d9e936d2299c84f6a439dfb39e3765dc8180521473d105f1c` | `b0b42f8671e9be7895601f7e0b48db2686b864bc310d5707d40a204de57fd568` |
| `A0A8I3MMS7` (`HSPB1`, 9615) | `206 aa` | `A0A8I3MMS7\|9615\|1\|CEB98EC6F3B01190` | `4` | `66.55` | `0.500` | `35.4%` | `47.1%` | `41.7%` | `low_mean_plddt,high_disorder` | `27d4cfcaba97b6a052c58c75adb7c738170955a09a62683da87be46f2cbbf25d` | `40420be96b1bb40f65d588c314cb64e3394b4a7e3cf2e5166c2e7163aee25ac8` |
| `A0A8I3MUB7` (`WDR1`, 9615) | `606 aa` | `A0A8I3MUB7\|9615\|1\|F87A20940A849FC3` | `5` | `97.03` | `0.930` | `97.4%` | `99.8%` | `0.0%` | none | `26297f5b3caf8f6156e433792e1ea59a4669b667d390c3da64f58e1a35cc3e8a` | `2d70de92e30785e7a3783cbd50f7a51ee7ba33816b3f4a52f8e7f73e82ea3278` |
| `A0A8I3MVI5` (`PTGS2`, 9615) | `604 aa` | `A0A8I3MVI5\|9615\|1\|42C9FEE30D2B3928` | `2` | `91.96` | `0.890` | `90.2%` | `91.4%` | `7.1%` | none | `fc4df23e445224ac660755959cb677c659b70b1712c64c38ac235bf132552098` | `b0c9cc1ac664354d237427353345fcce8264b13d3db1a8916a0c398b9bac855b` |
| `A0A8I3P0M9` (`PSMB9`, 9615) | `209 aa` | `A0A8I3P0M9\|9615\|1\|1BCDDFB44570E0F2` | `5` | `92.20` | `0.880` | `80.4%` | `95.2%` | `1.4%` | none | `4c4b8891d5aeb73192d99460f0326e2f8f4d854cae2ec8c90689f61639373d4f` | `265122733475f012fd2ab459be208715e14c45c66a29d074b3f28b380c00c5c4` |
| `A0A8I3PCD9` (`IFNK`, 9615) | `209 aa` | `A0A8I3PCD9\|9615\|1\|754040F02FE1987E` | `3` | `81.41` | `0.750` | `49.8%` | `73.7%` | `6.7%` | none | `b5b2e35125e8789c5088f309aa9f91c07e789c26b35540b959b28725a316c9b6` | `06f589ae740cfeb877de3b3f06f701ff6a2db4174e61e731215f2c400d475999` |
| `A0A8I3RQN3` (`OPRM1`, 9615) | `401 aa` | `A0A8I3RQN3\|9615\|1\|C83E0717E1C44893` | `5` | `76.12` | `0.700` | `48.4%` | `71.6%` | `22.4%` | none | `f3a6569a8e6f0a142413c1136e29fb834d0c977c22196f370cff47b95aa2ae67` | `2e679f2842d099e48fa7608a4e0fa7f6f8caa7dcdf3b268b0bf52b7c68819792` |
| `A0A8I3RR03` (`DRD2`, 9615) | `414 aa` | `A0A8I3RR03\|9615\|1\|4E330ADCA00FCB5C` | `3` | `74.47` | `0.690` | `38.4%` | `69.6%` | `20.3%` | none | `0c4931a8ef00f3b3826293659b341b4573e19ce975801b268218403ae6847477` | `c15060a57afd1d28eef7815865b57894fc0e09c5ad6be8d88bae5f9d7372c2fa` |
| `A0A8I3S8M4` (`MLNR`, 9615) | `401 aa` | `A0A8I3S8M4\|9615\|1\|A8D9160874425BA1` | `3` | `76.39` | `0.730` | `43.1%` | `72.3%` | `21.2%` | none | `15b957738a38499e27bfe3bd24f68ff6530d0fb008546450f575d0773865e95a` | `308e954c65b0ae5ca0c77d4409d02cd5b3dce9c5db4cfb1a3ad9d0c3b09c6073` |
| `A0ABM4XII9` (`MAP2K2`, 9627) | `400 aa` | `A0ABM4XII9\|9627\|1\|E792B6CAF8861B44` | `2` | `80.94` | `0.800` | `58.0%` | `75.5%` | `17.2%` | none | `ac4d2dfa4ea52d10e6df81e4a11886980d83fad6ce391f3122b7568104d4eb45` | `0544a9ba70a54420584e6f173553b884f23c91b4d4b3d9256dccf7f672e6e3ae` |
| `A0ABM4XSI5` (`LRAT`, 9627) | `230 aa` | `A0ABM4XSI5\|9627\|1\|19AA66555EF03C77` | `3` | `87.30` | `0.810` | `53.9%` | `90.9%` | `4.8%` | none | `4c0e2bcafb5502c61f066e56d6929b675ada7b1dafd60b02527f6ee66e224476` | `33ee178d17bffb4ed4d5ab2a18a568130d0d9047bc050ed46d9c301e62360ba2` |
| `A0ABM4XVB4` (`TOMT`, 9627) | `258 aa` | `A0ABM4XVB4\|9627\|1\|DF5E2EB07AC9DBCA` | `5` | `95.87` | `0.900` | `92.6%` | `99.2%` | `0.0%` | none | `4bc4cd5f1f38665574edb21777bd73c4358e6ee96f77706aaa8c5e0227929c89` | `8a23dc8c7142e3e7a71a4a8a8cee4308ea321f747b63ab79567465c91282ab05` |
| `A0ABM4XY94` (`RYK`, 9627) | `612 aa` | `A0ABM4XY94\|9627\|1\|33035DA12F6829FE` | `2` | `78.32` | `0.540` | `56.2%` | `73.0%` | `22.2%` | none | `c2b986b77af4ec86191017abdc40e50218c9525d40c62c735c3b2da26699d098` | `bc98accbdbe391b6d258ee9b4a31bf6500e2c8c528181bbfaae1bfe08c3dd8f6` |
| `A0ABM4Y859` (`MAP2K4`, 9627) | `400 aa` | `A0ABM4Y859\|9627\|1\|0E975FCFC325A489` | `2` | `78.51` | `0.750` | `50.5%` | `73.2%` | `21.5%` | none | `80774aa3b5ef2accdff38e336584bea645d15ac5ea73a9c02ae265b111574138` | `9cd95c558306c9484fdf090801d77b1c90f4cccad0adc80473ad1b59891c7178` |
| `A0ABM4ZIA4` (`DYRK2`, 9627) | `601 aa` | `A0ABM4ZIA4\|9627\|1\|1D3B8C80AA941674` | `2` | `74.60` | `0.670` | `62.9%` | `64.2%` | `32.8%` | `high_disorder` | `411d67a0844c528229baa3b20924e97848a8b16c2ec6f795ba3d88ecd9640e3b` | `13d23d76102d629bfb2d537ed35e395a6286791e2c9af687861569b24870b207` |
| `A0ABM5A5Y1` (`NME3`, 9627) | `205 aa` | `A0ABM5A5Y1\|9627\|1\|DCA15092E1165EDD` | `1` | `83.98` | `0.750` | `68.8%` | `72.2%` | `12.2%` | none | `9af51965d43e22e28bbde728d8175e639385dc4106d82ccd7ee4674dd79f350e` | `96b8f6510569f9635d1981d8084ad261bfb7b57f66849876213e2fde44708739` |
| `A0ABM5ATK4` (`ENTPD5`, 9627) | `417 aa` | `A0ABM5ATK4\|9627\|1\|A6D31513824D2544` | `3` | `78.40` | `0.760` | `50.8%` | `74.8%` | `17.0%` | none | `028ec30b341c8bc4f36c43ee258259b20e817c1c8f80008c6ab88bba373ccf90` | `8cb05ea6e31c77d84e3de798c60d173a547a3df916567158bd0d79c486c307e9` |

---

## 2026-12-31 — `v0.2.0` Open-Science Publication (Zenodo, Kaggle, Hugging Face)

- **GitHub Release / Tag:** `v0.2.0` (`0804054` — `chore(release): prepare v0.2.0 with .zenodo.json, release notes, and export metadata`)
- **UniProt Baseline:** `2026_04` · **License:** `MIT` (code) / `CC-BY-4.0` (data & ModelCIF structures)

| Platform | Live URL / Identifier | Release Details & Bundle SHA-256 |
|---|---|---|
| **Zenodo (version `0.2.0`)** | https://doi.org/10.5281/zenodo.25821298 | Record `25821298` (`https://zenodo.org/records/25821298`), minted via GitHub Release on `v0.2.0` |
| **Zenodo (concept, all versions)** | https://doi.org/10.5281/zenodo.25821297 | Concept record `25821297` |
| **Kaggle** | https://www.kaggle.com/datasets/aliceseverigoncalves/canidfold-canidae-structures | `41` files (`25,176,174` B staged / `16,146,543` B compressed), `bundle_manifest.json` SHA-256 `da7763343532a87536db9801ca27b17f87e241c02fe0a922afbe3ef863425de2` |
| **Hugging Face** | https://huggingface.co/datasets/Sothiss/canidfold | Commit `e37648b0ab074da48e84d041b245b134efd6ac19`, `43` remote files (`25,177,993` B staged), `bundle_manifest.json` SHA-256 `80debc7a7cf54afcd1b0fc478092cc051e176b313299fbd240695da8ce4dafdd` |
| **ModelArchive** | *pending web deposition* | Staged locally (`26` files, `22` `.cif`, `11,852,872` B), `SHA256SUMS.txt` SHA-256 `ad21b24c2b3f08830695da1ad8e441357ec00391450e77500465886d09028f02` |

---

## 2026-12-31 — ModelCIF `mmcif_ma.dic` Strict Compliance, Mirror Refresh & ModelArchive Pilot (`10.5452/ma-zsjq7`)

- **Fix Commit:** `8230a23` (`fix(modelcif): achieve zero-error official mmcif_ma.dic compliance and add ModelArchive guide`)
- **Official Validation:** All **`22/22`** `.cif` files (`smoke_20261230` [2] + `pilot_cohort_v1` [20]) passed both `python-modelcif` (`modelcif.reader.read`) and official `mmcif_ma.dic` (`ihm.dictionary.validate`) with **zero errors**.
- **Mirror Refreshes:**
  - **Kaggle:** Updated `aliceseverigoncalves/canidfold-canidae-structures` (`41` files, `24,628,916` B staged, `.parquet` preserved with `-t`).
  - **Hugging Face:** Updated `Sothiss/canidfold` (`commit fa9f1fe0dc9e14f922352716ce77ab4265b367c6`, `41` files, `24,630,735` B staged).
- **ModelArchive Pilot Entry:** [`ma-zsjq7`](https://modelarchive.org/doi/10.5452/ma-zsjq7) (`P49823` / `ODPA_CANLF` / `PDHA1`, `388 aa`, `6,034` atoms, chain `A`, `de novo`, mean pLDDT `94.17`, pTM `0.900`; server validator passed with `0` errors / `0` warnings; all `8/8` tabs green/checked). Stage 1 of 2 submission confirmed by `help-modelarchive@unibas.ch`, queued for Stage 2 curation review; formal DOI `10.5452/ma-zsjq7` registration pending accompanying publication reference.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/modelcif/smoke_20261230/modelcif_manifest.json` | 4,160 | `9328f6cca1fb80f0195660dd3d7c42e97d8123076f5be023a15ab02d10a55468` |
| `data/modelcif/pilot_cohort_v1/modelcif_manifest.json` | 38,127 | `402121f3241bb75014ad8e33097289beb1a59f08a1af7fd06a06d70474cb4dcd` |
| `dist/modelarchive-bundle/SHA256SUMS.txt` | 2,649 | `6f0076dbdd0fc4eabcbaa4c376639639d8835ebc5803998be7fd04e059261ad7` |
| `dist/canidfold_modelarchive_v0.2.0.zip` | 2,767,830 | `8644c64aaf721c4585f22d581fb51b83e46abde4cf92f7611fbb85e8c8a7efb3` |

---

## 2026-12-31 — Foldseek Structural-to-Functional Annotation (`v0.2.0`, `22/22` Models)

- **Command:** `uv run canidfold annotate --input data/modelcif/smoke_20261230 --input data/modelcif/pilot_cohort_v1 --out-dir data/annotations --stem v0.2.0_foldseek_pdb100_swissprot --db pdb100 --db afdb_swissprot --top-k 5 --concurrency 2`
- **Databases & Retention:** `pdb100`, `afdb_swissprot` (`3diaa` mode, `top_k = 5` hits retained per database, `10` hits/target total)
- **Results:** **`22/22`** `mmcif_ma.dic` ModelCIF structures queried directly with **`0` errors**; **`22/22`** targets matched both `afdb_swissprot` (reviewed Swiss-Prot orthologs, `prob = 1.0`, `q_cov = 94.5%–100.0%`, `E-value = 0.0–1.9e-17`) and `pdb100` (experimental PDB homologs, `prob = 1.0`, `q_cov = 48.7%–100.0%`, `E-value = 4.1e-94–3.3e-08`).
- **Quality Flag:** `A0A8I3MMS7` (`HSPB1`, mean pLDDT `66.55`) flagged with `low_plddt_warning = True`; remaining `21/22` targets have mean pLDDT `73.29–97.03`.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/annotations/v0.2.0_foldseek_pdb100_swissprot.jsonl` | 110,163 | `6c017000958f2bb858339a21d90aab34d920e2ab8101e613cab7dd990d0f714d` |
| `data/annotations/v0.2.0_foldseek_pdb100_swissprot.parquet` | 39,729 | `a7a308c728523a93e3ebfb19a71dec6d5413f89d9d5841cee2618d691b1b942b` |
| `data/annotations/v0.2.0_foldseek_pdb100_swissprot.meta.json` | 335 | `480dc0f55557b7dc73fd94cbd26985db59fdfb981b638ed93516ba8f32a914c0` |

---

## 2026-12-31 — `pilot_cohort_v2` Uncharacterized Canidae Batch (`16/16` Folded, ModelCIF Packaged & Foldseek Annotated)

- **Red Fox Uncharacterized Audit (`UP001652641`):** `uv run canidfold audit --proteome UP001652641 --min-len 200 --max-len 650 --exclude-fragments --uncharacterized-only --limit 50 --out-dir data/manifests` — UniProt `2026_04`, `X-Total-Results=311`, `50/50` clean `local_rtx_3060` (`missing_in_afdb`).
- **Cohort Curation (`pilot_cohort_v2`):** `16` unreviewed TrEMBL uncharacterized targets (`6` Domestic Dog `9615` in `63–272 aa` + `10` Red Fox `9627` in `206–640 aa`), `0` overlap with `smoke_20261230` or `pilot_cohort_v1`.
- **Folding Run:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`, `alphafold2_ptm`, `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`, `ADR-005` pinned VRAM) in WSL2 Ubuntu `26.04.1 LTS` — **`16/16` AMBER-relaxed rank-1 structures** in **`2h24m59s`**, `0` errors.
- **ModelCIF Packaging:** `16/16` validated `mmcif_ma.dic` `.cif` files with merged Dog (`UP000805418`) + Red Fox (`UP001652641`) UniProt provenance (`data/modelcif/pilot_cohort_v2/modelcif_manifest.json`).
- **Foldseek Annotation (`pdb100` + `afdb_swissprot`, `--top-k 5`):** `16/16` queried (`0` errors):
  - **High-confidence discoveries (`4` targets, `prob = 1.0`, `q_cov = 87.5%–100.0%`):** `A0A8I3PV29` (Dog, `272 aa`, pLDDT `74.72` / pTM `0.650`) → `AF-P0CV99-F1` Testis-specific Y-encoded protein 4 (`E=1.36e-22`, `39.7%` seq id) + `7mto_A-2` SET/I2PP2A/TAF-1Beta core (`E=1.39e-12`); `A0A8I3S210` (Dog, `79 aa`, pLDDT `78.82` / pTM `0.530`) → `AF-Q30KJ9-F1` Beta-defensin 130 (`E=4.41e-11`, `74.6%` seq id) + `7lzl_A`; `A0ABM5AVS3` (Red Fox, `640 aa`, pLDDT `65.14` / pTM `0.410`) → `AF-Q13398-F1` Zinc finger protein 211 (`E=3.00e-68`, `87.5%` qcov) + `5wjq_D`; `A0ABM5B7N4` (Red Fox, `438 aa`, pLDDT `59.01` / pTM `0.430`) → `AF-Q13398-F1` ZNF211 (`E=1.47e-36`, `97.3%` qcov) + `5wjq_D`.
  - **Suggestive twilight-zone match (`1` target):** `A0A8I3PNV0` (Dog, `63 aa`, pLDDT `69.70`) → `AF-Q30KN3-F1` Beta-defensin 33 (`prob=0.837`, `E=1.21e-01`, `q_cov=98.4%`, `22.5%` seq id).
  - **Disordered / dark proteome (`11` targets):** Mean pLDDT `26.12–65.93` (`pTM = 0.120–0.390`), `8` with zero Foldseek hits and `3` with noise-level hits (`prob <= 0.15`, `E >= 1.63`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `data/manifests/canidfold_taxon9608_UP001652641_20261231T154228Z.meta.json` | 549 | `29841b3318cbde7d3759d399d4388d9909ee17b6e3243ce8294495d88e6f4832` |
| `data/manifests/canidfold_taxon9608_UP001652641_20261231T154228Z.parquet` | 27,429 | `fbbd8c837d3b3cf5e27f61a484bf522bd00f54c6a41962fceb0a9c26d638dc46` |
| `data/fasta/pilot_cohort_v2.fasta` | 4,953 | `cc0e2c799257bf217a6ac7dcc176b0f02d8fb6365b4836afd807c0f633b76d08` |
| `data/manifests/pilot_cohort_v2.cohort.json` | 13,557 | `c57e3fcf1fd2507243aed26c2290bdf5fd90ae8c8c4db384b01ea6d6f3f95159` |
| `data/modelcif/pilot_cohort_v2/modelcif_manifest.json` | 31,958 | `be18823ae12c8cc40f8032809e76612c40ab5e585f64b9a44ef789d204779042` |
| `data/annotations/pilot_cohort_v2_foldseek_pdb100_swissprot.jsonl` | 37,819 | `32079a1b43cf2903107c4c2e045b0c30f604bb01985e2ab93e7981d9ca3e4a67` |
| `data/annotations/pilot_cohort_v2_foldseek_pdb100_swissprot.parquet` | 24,674 | `fbbc4bb4f0f686697b4a865475741a244b28cff39c3fa12cd293fd434cf56a99` |
| `data/annotations/pilot_cohort_v2_foldseek_pdb100_swissprot.meta.json` | 335 | `8e8bbf7491ad41b223e1ff49ed5944dad3f1ce7555f915315c1fdef5cc7991f2` |
