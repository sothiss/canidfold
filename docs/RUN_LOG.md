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
