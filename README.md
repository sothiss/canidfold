# canidfold

**Deterministic structural biology gap auditor and ModelCIF preparation pipeline for the Canidae family (`taxonomy_id:9608`).**

[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue.svg)](https://www.python.org/)
[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-green.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](DATA_LICENSE)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sothiss/canidfold/blob/main/notebooks/explore_canidfold.ipynb)

`canidfold` audits live UniProtKB proteomes across domestic dogs and wild canids against the AlphaFold Protein Structure Database (AFDB v6), classifies every missing or drifted sequence by root cause, and triages validated targets for reproducible structure prediction and **ModelArchive / 3D-Beacons** deposition.

---

## Why This Project Exists

AlphaFold DB v6 provides broad single-chain coverage for UniProt entries present in its `2025_03` baseline, yet significant structural gaps remain across Canidae:

* **Cutoff walls:** Non-model unreviewed (TrEMBL) proteins longer than 1,280 amino acids and all proteins longer than 2,700 amino acids are excluded from AFDB (leaving out major veterinary and biomedical targets such as dystrophin, von Willebrand factor, fibrocystin, and ryanodine receptor 2).
* **Sequence drift and newly minted proteomes:** UniProt updates and new wild-canid entries added after the AFDB v6 sync either return HTTP `404` or silently serve stale models whose sequences no longer match current canonical records.
* **Annotation artifacts and edge cases:** Legacy sequences with unresolved ambiguous residues (`X`, `B`, `Z`, `J`), truncated fragments, and true selenoproteins containing selenocysteine (`U`) are mixed into raw queries and must be isolated before spending GPU compute.

`canidfold` separates deterministic data auditing (CPU-only) from structure prediction so every folded model has pinned sequence provenance and clean open-science licensing.

---

## Deterministic Compute Triage

Every audited accession is validated with Pydantic v2 and assigned to a single `ComputeTier` based on live AFDB v6 verification, sequence integrity, and length:

| Compute Tier | Criteria | Downstream Action |
|---|---|---|
| `none_already_modeled` | AFDB HTTP `200` with exact sequence match | Skip (already covered) |
| `local_rtx_3060` | Clean standard 20 AA, full-length, `16-850` aa | Priority local folding (12 GB VRAM) |
| `local_rtx_3060_caution` | Clean standard 20 AA, full-length, `851-1000` aa | Local folding with capped `--max-msa` |
| `cloud_burst` | Clean standard 20 AA, full-length, `1001-2700` aa | Queued for high-VRAM cloud GPU (L4/A100) |
| `domain_split_required` | Clean standard 20 AA, full-length, `> 2700` aa | Requires domain boundary segmentation |
| `special_selenoprotein` | Non-standard residue set is strictly `{"U"}` | Separate specialized handling |
| `quarantine_do_not_fold` | Fragment (`is_fragment=True`), `< 16` aa (`below_afdb_min_length`), or ambiguous residues (`X`, `B`, `Z`, `J`) | Excluded from FASTA export by default |

---

## Pilot Folding Results (`smoke_20261230`)

Both Swiss-Prot reviewed `local_rtx_3060` pilot targets were folded locally on an RTX 3060 OC 12GB in WSL2 Ubuntu `26.04.1 LTS` using LocalColabFold `1.6.3` (`alphafold2_ptm`, `5` models, `3` recycles, `--templates`, `--max-msa 256:512`, `--amber --num-relax 1 --use-gpu-relax`). See [`docs/HARDWARE.md`](docs/HARDWARE.md) for the sanitized workstation specification and benchmark (`68x` warm-model speedup via pinned VRAM), [`ADR-005`](docs/DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy) for the WSL2 memory policy, [`scripts/fold_batch.sh`](scripts/fold_batch.sh) for the batch runner, [`docs/RUN_LOG.md`](docs/RUN_LOG.md) for SHA-256 checksums, and [`docs/JOURNAL.md`](docs/JOURNAL.md) for the append-only engineering journal.

| **`P49823` (`PDHA1`, 388 aa)** — `P49823\|9615\|2\|F2DEC6B9D5370AC3` | **`P54835` (`TUFM`, 450 aa)** — `P54835\|9615\|2\|75A26E015DF22181` |
| :---: | :---: |
| ![P49823 pLDDT](docs/assets/p49823_plddt.png) | ![P54835 pLDDT](docs/assets/p54835_plddt.png) |
| Rank 1 (`model_2`, AMBER-relaxed) · mean pLDDT **`94.17`** · pTM **`0.900`**<br>`>=90`: `92.5%` · `>=70`: `92.8%` · `<50`: `6.7%` | Rank 1 (`model_3`, AMBER-relaxed) · mean pLDDT **`85.26`** · pTM **`0.790`**<br>`>=90`: `63.6%` · `>=70`: `89.6%` · `<50`: `9.8%` |

---

## Quick Start

Requires Python 3.12+ and [`uv`](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/sothiss/canidfold.git
cd canidfold
uv sync

```

### 1. Run a Live Gap Audit

Audit a bounded sample across all of Canidae (`taxonomy_id:9608`) or target a specific proteome (such as Domestic Dog `UP000805418`, Dingo `UP000694391`, or Red Fox `UP001652641`):

```bash
# Quick 50-entry sample in the local 12 GB GPU sweet spot
uv run canidfold audit --taxon 9608 --min-len 200 --max-len 850 --limit 50 --out-dir data/manifests

# Audit the Domestic Dog >1,280 aa cutoff wall
uv run canidfold audit --proteome UP000805418 --min-len 1281 --max-len 2700 --out-dir data/manifests

```

Manifests are written atomically in both `.jsonl` (human-inspectable) and `.parquet` (analytics-ready), recording the live `X-UniProt-Release` header, UTC audit timestamp, sequence version, and CRC64 checksum for every record.

### 2. Inspect Audit Breakdown

```bash
uv run canidfold summarize data/manifests/<manifest-file>.parquet

```

### 3. Export Clean FASTA Targets

Export only verified, non-quarantined targets with provenance embedded directly in the FASTA header (`acc|taxon|seq_ver|crc64`):

```bash
uv run canidfold export-fasta data/manifests/<manifest-file>.parquet --tier local_rtx_3060 --limit 25

```

### 4. Run Tests & Linting

```bash
uv run ruff check .
uv run pytest

```

---

## Scientific Provenance & Model Licensing Policy

To keep all outputs eligible for public federation via **ModelArchive** and the **3D-Beacons Network**, `canidfold` enforces two strict rules:

1. **Unrestricted open weights only:** Downstream folding pipelines target permissively licensed models, specifically **ColabFold / AlphaFold 2** (CC BY 4.0 weights), **Boltz-2** (MIT), or **OpenFold3** (Apache 2.0). Outputs from AlphaFold Server or AlphaFold 3 are excluded from public releases due to their non-commercial output restrictions.
2. **Audit-trail completeness:** Every target manifest pins UniProt `sequence.version`, `sequence.crc64`, `entryAudit.lastSequenceUpdateDate`, and live AFDB v6 sequence-comparison results so downstream **ModelCIF** (`mmCIF`) files carry full `_ma_target_ref_db_details` provenance.

---

## Roadmap

* [x] **Phase 0 - Live API Verification:** Verified UniProtKB `database:alphafolddb` filtering, AFDB v6 sequence-drift checks, and Canidae edge-case taxonomy (`U`, `X`, `B/Z`, post-sync drift, and cutoff walls).
* [x] **Phase 1 - Deterministic Gap Auditor CLI:** Paginated async UniProtKB + AFDB v6 clients, Pydantic v2 triage engine, atomic JSONL/Parquet manifests, and `respx` unit test suite.
* [ ] **Phase 2 - Sequence QA & Pilot Cohort Selection:** Full Canidae baseline snapshot (`taxonomy_id:9608`), ortholog sanity checks to filter assembly frameshifts, and selection of a 15-25 protein pilot cohort (`<= 850` aa).
* [ ] **Phase 3 - Local Structure Prediction (WSL2 / RTX 3060 12GB):** Reproducible LocalColabFold batch runner with JAX compilation caching, length-sorted batching, and automated pLDDT/PAE metric capture.
* [ ] **Phase 4 - ModelCIF Packaging & Open Release:** `python-modelcif` conversion and validation pipeline, initial pilot deposition to **ModelArchive** (federated to 3D-Beacons), and versioned **Zenodo** DOI release for the auditor and baseline manifests.

---

## Repository Layout

```text
canidfold/
├── AGENTS.md                 # Workspace engineering and scientific contract
├── LICENSE                   # MIT License (source code)
├── DATA_LICENSE              # CC BY 4.0 License (manifests, datasets, structures)
├── pyproject.toml
├── src/canidfold/
│   ├── models.py             # Pydantic v2 contracts and provenance schemas
│   ├── triage.py             # Pure deterministic GapReason & ComputeTier logic
│   ├── uniprot.py            # Async UniProtKB client with Link-header pagination
│   ├── afdb.py               # Async AFDB v6 client with bounded concurrency & drift checks
│   └── cli.py                # Typer CLI (audit, summarize, export-fasta)
├── tests/
│   └── test_triage.py        # Deterministic tests pinned to verified Canidae accessions
├── scripts/
│   └── fold_batch.sh         # WSL2 ADR-005 LocalColabFold batch runner
├── notebooks/
│   └── explore_canidfold.ipynb  # Interactive Colab explorer (live audit + py3Dmol)
├── docs/
│   ├── HARDWARE.md           # Sanitized workstation spec & WSL2 folding benchmark
│   ├── DECISIONS.md          # Architecture Decision Records (ADR-001 to ADR-005)
│   ├── RUN_LOG.md            # Append-only audit & folding run log with SHA-256 hashes
│   ├── JOURNAL.md            # Append-only engineering & scientific journal
│   ├── CHECKPOINT.md         # Live milestone and session resumption tracker
│   └── assets/               # Mol* pLDDT hero renders (smoke_20261230)
└── data/manifests/           # Versioned audit outputs (.jsonl / .parquet)

```

---

## License

This repository uses a dual-license structure to separate software from scientific data:

* **Source code** (`src/`, `tests/`, scripts): Licensed under the **MIT License**. See [`LICENSE`](LICENSE).
* **Audit manifests, documentation, and generated structural datasets** (`data/`, ModelCIF bundles): Licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`DATA_LICENSE`](DATA_LICENSE).

