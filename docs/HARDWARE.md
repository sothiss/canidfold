# Reference Workstation Hardware Profile & Phase 3 Benchmark

This document records the sanitized local folding reference workstation specification, sustained load telemetry, and Phase 3 WSL2 LocalColabFold benchmark for `canidfold` (CC BY 4.0 data and documentation license). Raw hardware diagnostic logs, unique hardware identifiers, and host-specific filesystem paths are intentionally omitted.

---

## Compute & Platform Specification

| Component | Specification |
|---|---|
| **GPU** | ASUS TUF Gaming NVIDIA GeForce RTX 3060 OC 12GB (`GA106-302`, 3,584 CUDA / 112 Tensor Cores, 12 GB Samsung GDDR6, PCIe 3.0 x16, Resizable BAR, 170 W TDP) |
| **CPU** | AMD Ryzen 7 5700G (8C/16T) |
| **Memory** | 32 GB DDR4-3600 (2x16 GB Corsair `CMW32GX4M2D3600C18`) |
| **Motherboard / BIOS** | ASUS TUF GAMING B550M-PLUS (WI-FI), BIOS `3641` |
| **Host OS** | Windows 11 Pro x64 Build `26340.9502` |
| **GPU Driver** | NVIDIA driver `32.0.16.2147` (WSL2 `NVIDIA-SMI` `620.85.01` / CUDA UMD `13.5`) |
| **WSL2 Runtime** | WSL2 Ubuntu `26.04.1 LTS` |
| **Folding Stack** | `pixi` + LocalColabFold `1.6.3` (commit `1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9`) |

---

## Live Load Telemetry (Sustained Folding Workload)

| Metric | Observed Value |
|---|---|
| **Core / Memory Clocks** | `2,025 MHz` core / `7,501 MHz` mem |
| **Board Power Draw** | `156–159 W` |
| **Thermals** | `64 °C` GPU (`75 °C` Hot Spot), `66 °C` CPU |
| **Platform Stability** | `0` WHEA errors |

---

## Canonical WSL2 Environment Exports

Per [ADR-005](DECISIONS.md#adr-005-wsl2-12-gb-consumer-gpu-memory-policy), all local WSL2 folding runs must set the following environment variables before invoking LocalColabFold (paired with `--max-msa 256:512` for standard `local_rtx_3060` targets) to prevent XLA unified-memory spillover into Windows Shared System RAM and reuse compiled kernels:

```bash
export JAX_COMPILATION_CACHE_DIR="${HOME}/.cache/jax"
export TF_FORCE_UNIFIED_MEMORY=0
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.75
```

Use [`../scripts/fold_batch.sh`](../scripts/fold_batch.sh) as the repo-safe WSL2 runner enforcing these exports alongside `--max-msa 256:512`, `--templates`, `--amber --num-relax 1 --use-gpu-relax`, `--num-recycle 3`, `--sort-queries-by length`, and `--recompile-padding 50`.

---

## WSL2 Memory Policy Benchmark (`P49823`)

- **Target:** UniProt `P49823` (`388 aa`, padded to `438 aa`)
- **Common Flags:** `5` models, `3` recycles, `--templates`, `--amber --num-relax 1 --use-gpu-relax`

| Configuration | Memory Footprint | Model 1 | Model 2 | Total Wall Time (5 models + AMBER) | Top Accuracy |
|---|---|---:|---:|---:|---|
| **Default `TF_FORCE_UNIFIED_MEMORY=1`** (`--max-msa 512:1024`) | `14.5 GB` Shared RAM spillover (`2.4 GB` VRAM) | `2,595.7s` | `2,380.4s` | N/A (severely PCIe-throttled) | pLDDT `94.3`, pTM `0.901` |
| **Pinned VRAM** (`TF_FORCE_UNIFIED_MEMORY=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `XLA_PYTHON_CLIENT_MEM_FRACTION=0.75`, `--max-msa 256:512`) | `6.2 GB` VRAM / `0.7 GB` Shared | `85.5s` | `34.9s` (**`68x` speedup**) | `4m26s` | mean pLDDT `94.17`, pTM `0.900` |

### Key Takeaway

Disabling JAX unified memory and capping MSA depth to `256:512` eliminates `14.5 GB` of PCIe 3.0 x16 host-RAM thrashing, yielding a **68x warm-model speedup** (`2,380.4s` -> `34.9s` on Model 2) and a `4m26s` end-to-end 5-model + GPU AMBER run with negligible accuracy difference (mean pLDDT `94.17` vs `94.3`, pTM `0.900` vs `0.901`).
