# canidfold Workspace Contract

## Mission & Licensing
- `canidfold` is an open-science structural biology gap auditor and ModelCIF preparation pipeline for the Canidae family (`taxonomy_id:9608`).
- Code license: MIT. Data/manifest/structure license: CC-BY-4.0.
- Never route open dataset outputs through AlphaFold Server or AlphaFold 3 (non-commercial output terms). Target ColabFold / AlphaFold 2 (CC-BY-4.0), Boltz-2 (MIT), or OpenFold3 (Apache-2.0) for downstream folding.

## Verified API Rules (Do Not Violate)
- **UniProtKB REST API (`https://rest.uniprot.org/uniprotkb/search`):**
  - Always filter AlphaFold DB presence with `database:alphafolddb` (NEVER `xref:alphafolddb`, which is a silent no-op for database-only filters).
  - Always paginate via the `Link` response header (`rel="next"`). Never truncate silently.
  - Always extract and persist `sequence.value`, `sequence.length`, `sequence.version`, `sequence.crc64`, and `entryAudit.lastSequenceUpdateDate` (required provenance for ModelArchive / 3D-Beacons).
- **AlphaFold DB v6 API (`https://alphafold.ebi.ac.uk/api/prediction/{accession}`):**
  - Never assume HTTP `200` means up-to-date. Compare live UniProt sequence against `record.get("sequence") or record.get("uniprotSequence", "")` to flag `sequence_drift_stale_afdb`.
  - Use bounded async concurrency (`asyncio.Semaphore(10)`) with exponential backoff on HTTP 429/5xx.

## Deterministic Triage & Hardware Boundaries
- Standard amino acids: `ACDEFGHIKLMNPQRSTVWY`.
- Classify every audited entry into one deterministic `ComputeTier`:
  - `none_already_modeled`: AFDB returns HTTP 200 AND exact sequence match.
  - `quarantine_do_not_fold`: `is_fragment == True` OR `sequence_length < 16` (`below_afdb_min_length`) OR sequence contains ambiguous residues (`X`, `B`, `Z`, `J`).
  - `special_selenoprotein`: non-standard residue set is strictly `{"U"}` (selenocysteine).
  - `local_rtx_3060`: clean standard AA, full-length, `16..850` aa.
  - `local_rtx_3060_caution`: clean standard AA, full-length, `851..1000` aa (requires `--max-msa`).
  - `cloud_burst`: clean standard AA, full-length, `1001..2700` aa (`gap_reason = exceeds_trembl_afdb_length` for unreviewed `reviewed == False` entries in `1281..2700` aa; `missing_in_afdb` for `reviewed == True` or `<= 1280` aa).
  - `domain_split_required`: clean standard AA, full-length, `> 2700` aa (`gap_reason = exceeds_afdb_length`).

## Engineering & Verification Standards
- Validate all external API payloads and manifests with Pydantic v2 (`src/canidfold/models.py`).
- Never silently drop malformed records; log and surface validation errors explicitly.
- Keep unit tests deterministic using mocked HTTP fixtures (`respx`) pinned to real verified Canidae accessions (`P49823`, `A0ABM4Y7F2`, `P49894`, `P01874`, `Q8WMS6`, `O97592`).
- Run `uv run ruff check .` and `uv run pytest` before reporting any code task complete.

<!-- gitbook-agent-instructions:start -->

## GitBook Documentation Editing

This repository contains documentation synced with GitBook via Git Sync.

Before editing GitBook-synced Markdown, YAML, or asset files, make sure the GitBook skill is available and up to date in your local agent environment. Prefer installing or updating it with:

```bash
npx skills add gitbookio/gitbook-skills
```

This command may add or update local agent skill files. Use them only as local agent instructions; do not commit those installed skill files or any tool-generated agent configuration unless the user explicitly asks for it.

If `npx` is unavailable, load the skill from:

https://gitbook.com/docs/skill.md

When making changes, preserve GitBook sync metadata such as frontmatter, `SUMMARY.md`, `gitbook-docs.yaml`, `.gitbook/`, and asset links unless the requested edit explicitly requires changing them.

<!-- gitbook-agent-instructions:end -->
