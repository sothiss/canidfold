---
trigger: glob
globs: "src/**/*.py, tests/**/*.py"
description: "Strict Pydantic v2, scientific provenance, and rate-limit rules for canidfold Python modules."
---

# Scientific Python QA Rules

1. **No hardcoded snapshot dates:** Record UTC `audited_at` timestamps and live `X-UniProt-Release` response headers in manifest metadata so every audit run is reproducible.
2. **Idempotent outputs:** Write manifests atomically (write to `.tmp` then rename) in both `.jsonl` (human-inspectable) and `.parquet` (analytics/filtering).
3. **FASTA export discipline:** The `export-fasta` command must refuse to export `quarantine_do_not_fold` entries unless an explicit `--include-quarantined` flag is passed, and must embed `acc|taxon|seq_ver|crc64` in FASTA headers.
4. **Zero silent catches:** Never use bare `except Exception: pass` around network or parsing calls. Capture HTTP status codes explicitly in the Pydantic model.