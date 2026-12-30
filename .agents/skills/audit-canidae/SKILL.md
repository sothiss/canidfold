---
name: audit-canidae
description: Runs a Canidae UniProtKB vs AlphaFold DB v6 structural gap audit, verifies sequence checksums, and summarizes RTX 3060 vs cloud folding tiers. Use when auditing canid proteomes, updating gap manifests, or selecting pilot folding targets.
---

# Audit Canidae Structural Gaps

Follow this procedure when running or refreshing a `canidfold` gap audit:

1. **Confirm scope:** Verify whether the user wants a quick sample (`--limit 50`), a specific proteome (e.g., `UP000805418` Dog, `UP000694391` Dingo, `UP001652641` Red Fox), or full `taxonomy_id:9608`.
2. **Execute CLI:** Run the `canidfold audit` command via `uv run canidfold audit ...` and write outputs to `data/manifests/`.
3. **Verify counts:** Cross-check total exported rows against UniProt's `X-Total-Results` header so no pagination pages were missed.
4. **Report summary:** Output a concise Markdown table breaking down counts by `gap_reason`, `compute_tier`, and top 5 species, highlighting the cleanest `< 850 aa` pilot candidates first.
5. **No premature folding:** Do not invoke local folding tools or generate FASTA batches until the user approves the selected pilot accessions.