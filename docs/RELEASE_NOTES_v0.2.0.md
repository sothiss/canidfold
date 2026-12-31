# canidfold `v0.2.0` Release Notes

**Release Date:** 2026-12-31  
**Code License:** MIT (`LICENSE`) · **Data & Structures License:** CC BY 4.0 (`DATA_LICENSE`)  
**UniProt Baseline:** `2026_04` · **Structure Engine:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`, `alphafold2_ptm`)  
**Author ORCID:** https://orcid.org/0009-0003-0048-8982

---

## Highlights

- **Phase 2 — Sequence-Drift Audit & Cohort Curation (`07ea516`):**
  - Added `canidfold check-drift` (live AFDB v6 verification across entries carrying `database:alphafolddb`; `0/50` drift on Domestic Dog Swiss-Prot `UP000805418`).
  - Added `canidfold select-cohort` (re-triage, annotation QA, CRC64 + gene deduplication, species × length-bucket stratification, and `modelcif_manifest.json` exclusion).
  - Curated balanced 20-target `pilot_cohort_v1` (`10` Domestic Dog `9615` + `10` Red Fox `9627`, `205–617 aa`).
- **Phase 3 — Local WSL2 Folding (`fd77bc1`, `5b57d6a`):**
  - Completed **`22/22` AMBER-relaxed rank-1 structures** across `smoke_20261230` (`2` Swiss-Prot Dog targets) and `pilot_cohort_v1` (`20` Dog + Red Fox targets, **`1h49m14s`**, `0` errors, mean-of-means pLDDT `81.94`, range `66.55–97.03`, mean pTM `0.748`).
  - Standardized WSL2 pinned-VRAM policy ([ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy), `68x` warm-model speedup) and fixed `kalign 2.04` non-interactive stdin EOF hang via `</dev/null` in `scripts/fold_batch.sh`.
- **Phase 4 — ModelCIF Packaging & Open-Science Export (`565544c`, `920296f`, `fecab7c`):**
  - Added `canidfold package-modelcif` with strict Pydantic v2 validation, ADR-001 open-weight enforcement, UniProt provenance embedding, and Mol*-verified `_atom_site` records.
  - Added `canidfold export-kaggle`, `canidfold export-hf`, and Colab exploration notebook (`notebooks/explore_canidfold.ipynb`).
  - Extended [ADR-004](DECISIONS.md#adr-004-git-hygiene-vs-external-release-storage-for-heavy-manifests) to ignore `data/modelcif/**/*.cif` while tracking `modelcif_manifest.json`, and added `.zenodo.json` + ORCID in `CITATION.cff`.

---

## Staged Release Bundles (Local `dist/`, Ignored from Git)

| Platform | Local Staging Dir | Target ID | Files | Total Bytes | Index Checksum (SHA-256) |
|---|---|---|---:|---:|---|
| **Kaggle** | `dist/kaggle-export` | `aliceseverigoncalves/canidfold-canidae-structures` | 41 | 25,176,174 | `bundle_manifest.json`: `da7763343532a87536db9801ca27b17f87e241c02fe0a922afbe3ef863425de2` |
| **Hugging Face** | `dist/hf-export` | `sothiss/canidfold` | 41 | 25,177,993 | `bundle_manifest.json`: `80debc7a7cf54afcd1b0fc478092cc051e176b313299fbd240695da8ce4dafdd` |
| **ModelArchive** | `dist/modelarchive-bundle` | 22 validated `CC-BY-4.0` `.cif` structures | 26 | 11,852,872 | `SHA256SUMS.txt`: `ad21b24c2b3f08830695da1ad8e441357ec00391450e77500465886d09028f02` |

Both Kaggle and Hugging Face bundles include `5` Parquet audit/drift manifests, `2` provenance-pinned FASTA files, and all `22` validated ModelCIF structures (`smoke_20261230` + `pilot_cohort_v1`).

---

## External Upload & Deposition Checklist

### 1. Kaggle Dataset (`aliceseverigoncalves/canidfold-canidae-structures`)
```bash
kaggle datasets create -p dist/kaggle-export --dir-mode zip
```
*(For subsequent updates, use `kaggle datasets version -p dist/kaggle-export -m "v0.2.0" --dir-mode zip`.)*

### 2. Hugging Face Dataset (`sothiss/canidfold`)
```bash
hf upload sothiss/canidfold dist/hf-export . --repo-type dataset
```
*(Ensure the dataset repo `sothiss/canidfold` exists and `hf auth login` is configured.)*

### 3. Zenodo DOI (via GitHub Release on `v0.2.0`)
1. Enable `sothiss/canidfold` at https://zenodo.org/account/settings/github/.
2. Create a GitHub Release targeting annotated tag `v0.2.0` pasting these release notes.
3. Zenodo automatically archives the release tarball and mints a DOI using `.zenodo.json` and `CITATION.cff` (`orcid: 0009-0003-0048-8982`).
4. Optionally add the minted Zenodo DOI badge to `README.md` and `CITATION.cff`.

### 4. ModelArchive Deposition (22 Validated `CC-BY-4.0` Structures)
1. Upload `dist/modelarchive-bundle/structures/` (`smoke_20261230/` and `pilot_cohort_v1/`) and reference `dist/modelarchive-bundle/modelarchive_deposition_table.csv` for accession, CRC64, sequence version, pLDDT/pTM, and QA flag metadata.
2. Confirm `CC-BY-4.0` licensing and software provenance (`LocalColabFold 1.6.3`, `alphafold2_ptm`, commit `1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`).
3. Verify uploaded checksums match `dist/modelarchive-bundle/SHA256SUMS.txt`.
