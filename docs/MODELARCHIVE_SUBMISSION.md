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
- **Draft state:** All 8/8 section tabs green/checked (`Release immediately`, `Abstract*` + `p49823_plddt.png` overview image).

## Option A — Batch Model Set Coordination Email (Remaining 21 Models)

ModelArchive recommends emailing **`help-modelarchive@unibas.ch`** in advance for batch ModelCIF sets so the curation team can assign a unified accession prefix (for example `ma-canid-...`):

> **To:** `help-modelarchive@unibas.ch`  
> **Subject:** Batch ModelCIF deposition request — `canidfold v0.2.0` (remaining 21 Canidae open-weight models, pilot `10.5452/ma-zsjq7`)  
>
> Hello ModelArchive Team,
>
> I have prepared and validated a pilot entry (`10.5452/ma-zsjq7`, UniProtKB `P49823` / `PDHA1`, 388 aa, zero validator errors/warnings) and would like to coordinate a batch ModelCIF deposition for the remaining **21** models in **`canidfold v0.2.0`**, an open-science structural dataset covering UniProtKB Canidae (`NCBI taxonomy_id:9608`) gaps missing from AlphaFold DB v6:
>
> - **Remaining models (21):** `P54835` (`smoke_20261230`, Swiss-Prot reviewed *Canis lupus familiaris*, 450 aa) plus all 20 targets from `pilot_cohort_v1` (10 *Canis lupus familiaris* + 10 *Vulpes vulpes*, 205–617 aa).
> - **Pilot reference:** `https://modelarchive.org/doi/10.5452/ma-zsjq7` (`P49823`, already validated via ModelArchive's web portal).
> - **Format & validation:** ModelCIF (`.cif`), passing `python-modelcif` (`modelcif.reader.read`) and official `mmcif_ma.dic` validation (`ihm.dictionary.validate`) with zero errors across all 22/22 files.
> - **Open-weight engine & provenance:** LocalColabFold `1.6.3` (`1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`), `alphafold2_ptm`, `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, GPU AMBER relaxation on rank-1 (`_ma_target_ref_db_details` includes UniProt `2026_04` accession, taxon ID, gene name, `seq_db_sequence_version_date`, and CRC64 checksum). No AlphaFold Server / AlphaFold 3 outputs are included.
> - **Data license:** CC BY 4.0 (`DATA_LICENSE`).
> - **Author / ORCID:** Alice Severi Gonçalves (`https://orcid.org/0009-0003-0048-8982`).
> - **Archival & companion links:**
>   - Zenodo DOI (`v0.2.0`): `https://doi.org/10.5281/zenodo.25821298` (concept: `https://doi.org/10.5281/zenodo.25821297`)
>   - GitHub repository: `https://github.com/sothiss/canidfold`
>   - Hugging Face dataset: `https://huggingface.co/datasets/Sothiss/canidfold`
>   - Kaggle dataset: `https://www.kaggle.com/datasets/aliceseverigoncalves/canidfold-canidae-structures`
> - **Deposition archive (all 22 files + metadata):** `canidfold_modelarchive_v0.2.0.zip` (`2,767,830` bytes, SHA-256 `8644c64aaf721c4585f22d581fb51b83e46abde4cf92f7611fbb85e8c8a7efb3`), containing all 22 `.cif` files, `modelarchive_deposition_table.csv`, `DATA_LICENSE`, `CITATION.cff`, and `SHA256SUMS.txt`.
>
> Could you please advise on the preferred transfer method and accession prefix for registering the remaining 21 models?
>
> Best regards,  
> Alice Severi Gonçalves

## Option B — Direct Web Portal Test Deposition

To test-deposit a single representative model first at https://modelarchive.org/deposit/:

1. Sign in or create a ModelArchive account (linked to ORCID `0009-0003-0048-8982`).
2. Start a new deposition and upload either:
   - `dist/modelarchive-bundle/structures/smoke_20261230/P49823.cif` (`PDHA1`, 388 aa, Swiss-Prot reviewed, mean pLDDT `94.17`, pTM `0.900`), or
   - `dist/modelarchive-bundle/structures/pilot_cohort_v1/A0A8I3MUB7.cif` (`WDR1`, 606 aa, mean pLDDT `97.03`, pTM `0.930`).
3. Confirm license `CC BY 4.0`, attach Zenodo DOI `10.5281/zenodo.25821298`, and verify ModelArchive's automated validator accepts all metadata fields.

## Note on Earlier `v0.2.0` Exports

The `mmcif_ma.dic` strictness fixes updated the serialized `.cif` files (coordinates, sequences, pLDDT/pTM values, and provenance data are unchanged; only schema keywords `_ma_software_parameter.parameter_id`, `_atom_type.symbol`, `_ma_target_ref_db_details.is_primary`, and unquoted `?`/`.` tokens changed). If you'd like Kaggle and Hugging Face mirrors to match the `mmcif_ma.dic`-strict `.cif` bytes, re-run `export-kaggle` / `export-hf` and push a dataset version update.
