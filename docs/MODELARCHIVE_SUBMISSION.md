# ModelArchive Deposition Guide (`canidfold v0.2.0`)

All **22** Canidae ModelCIF structures (`smoke_20261230` [2] + `pilot_cohort_v1` [20]) have been validated against both:
- **`python-modelcif`** (`modelcif.reader.read` — `22/22` parsed cleanly, single system, UniProt ref, QA metrics, and coordinates verified)
- **Official `mmcif_ma.dic` dictionary** (`ihm.dictionary.validate` against `https://raw.githubusercontent.com/ihmwg/ModelCIF/master/dist/mmcif_ma.dic` — **`22/22` passed with zero errors**)

## Staged Deposition Archive (Local `dist/`, Ignored from Git)

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `dist/canidfold_modelarchive_v0.2.0.zip` | 2,767,830 | `8644c64aaf721c4585f22d581fb51b83e46abde4cf92f7611fbb85e8c8a7efb3` |
| `dist/modelarchive-bundle/SHA256SUMS.txt` | 2,649 | `6f0076dbdd0fc4eabcbaa4c376639639d8835ebc5803998be7fd04e059261ad7` |
| `data/modelcif/smoke_20261230/modelcif_manifest.json` | 4,160 | `9328f6cca1fb80f0195660dd3d7c42e97d8123076f5be023a15ab02d10a55468` |
| `data/modelcif/pilot_cohort_v1/modelcif_manifest.json` | 38,127 | `402121f3241bb75014ad8e33097289beb1a59f08a1af7fd06a06d70474cb4dcd` |

## Pilot Deposition (`10.5452/ma-zsjq7`)

- **Entry / DOI:** [`10.5452/ma-zsjq7`](https://modelarchive.org/doi/10.5452/ma-zsjq7) (`P49823` / `ODPA_CANLF` / `PDHA1`, 388 aa, 6,034 atoms, chain `A`, `de novo`, mean pLDDT `94.17`, pTM `0.900`)
- **Server-side validation:** Passed ModelArchive's automated ModelCIF validator with **zero errors and zero warnings** (`1 peptide, 1 chain, 6034 atoms, 0 HETATMs`).
- **Submission status:** **Stage 1 of 2 completed** (confirmed via `help-modelarchive@unibas.ch`; all `8/8` tabs green/checked, `Release immediately`, `Abstract*` + `p49823_plddt.png` overview image). Queued for ModelArchive Stage 2 curation review.
- **DOI registration note:** Accepted entries are publicly visible at `https://modelarchive.org/doi/10.5452/ma-zsjq7`, but formal DOI registration requires emailing an accompanying publication reference to `help-modelarchive@unibas.ch`.

## Option A — Thread Reply (DOI Eligibility & Remaining 21-Model Batch)

Reply directly on the `ma-zsjq7` confirmation thread at **`help-modelarchive@unibas.ch`** to clarify Zenodo vs. preprint eligibility for DOI registration and coordinate batch transfer/prefix assignment for the remaining 21 models:

> **To:** `help-modelarchive@unibas.ch`  
> **Subject:** Re: Project ma-zsjq7 — accompanying release DOI & 21-model batch deposition (`canidfold v0.2.0`)  
>
> Dear ModelArchive Team,
>
> Thank you for the Stage 1 confirmation for `ma-zsjq7` (`P49823` / `PDHA1`).
>
> 1. **Accompanying reference / DOI registration:** This model is part of the open-science dataset `canidfold v0.2.0`, archived on Zenodo at `https://doi.org/10.5281/zenodo.25821298` (concept DOI `https://doi.org/10.5281/zenodo.25821297`; source repository `https://github.com/sothiss/canidfold`). Could you confirm whether a Zenodo dataset/software DOI qualifies for ModelArchive DOI registration, or if a preprint (e.g., bioRxiv) / journal manuscript is required? If a preprint is needed, I will email that citation as soon as it is posted.
> 2. **Batch deposition of the remaining 21 models:** `ma-zsjq7` is the pilot entry for a 22-structure set covering UniProtKB Canidae (`NCBI taxonomy_id:9608`) gaps missing from AlphaFold DB v6 (remaining 21 models: `P54835` plus 20 targets from `pilot_cohort_v1` across *Canis lupus familiaris* and *Vulpes vulpes*, 205–617 aa). All 22 `.cif` files pass `python-modelcif` and official `mmcif_ma.dic` validation (`ihm.dictionary.validate`) with zero errors, use open-weight LocalColabFold `1.6.3` (`alphafold2_ptm`, GPU AMBER relaxation), and are released under CC BY 4.0. I have a single archive ready (`canidfold_modelarchive_v0.2.0.zip`, `2,767,830` bytes, SHA-256 `8644c64aaf721c4585f22d581fb51b83e46abde4cf92f7611fbb85e8c8a7efb3`).
>
> Please let me know the preferred transfer method (and whether a unified accession prefix is appropriate) for submitting the remaining 21 models once `ma-zsjq7` passes review.
>
> Best regards,  
> Alice Severi Gonçalves  
> ORCID: `https://orcid.org/0009-0003-0048-8982`

## Option B — Direct Web Portal Test Deposition

To test-deposit a single representative model first at https://modelarchive.org/deposit/:

1. Sign in or create a ModelArchive account (linked to ORCID `0009-0003-0048-8982`).
2. Start a new deposition and upload either:
   - `dist/modelarchive-bundle/structures/smoke_20261230/P49823.cif` (`PDHA1`, 388 aa, Swiss-Prot reviewed, mean pLDDT `94.17`, pTM `0.900`), or
   - `dist/modelarchive-bundle/structures/pilot_cohort_v1/A0A8I3MUB7.cif` (`WDR1`, 606 aa, mean pLDDT `97.03`, pTM `0.930`).
3. Confirm license `CC BY 4.0`, attach Zenodo DOI `10.5281/zenodo.25821298`, and verify ModelArchive's automated validator accepts all metadata fields.

## Mirror Sync Status

Both public mirrors have already been refreshed to match the `mmcif_ma.dic`-strict `.cif` files (commit `8230a23`):
- **Kaggle:** `aliceseverigoncalves/canidfold-canidae-structures` (`41` files, `.parquet` preserved with `-t`).
- **Hugging Face:** `Sothiss/canidfold` (commit `fa9f1fe0dc9e14f922352716ce77ab4265b367c6`, `41` files).
