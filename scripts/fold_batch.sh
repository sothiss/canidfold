#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <fasta_path> <out_dir> [extra_colabfold_args...]" >&2
  exit 1
fi

FASTA_PATH="$1"
OUT_DIR="$2"
shift 2

if [[ ! -f "${FASTA_PATH}" ]]; then
  echo "Error: FASTA file not found: ${FASTA_PATH}" >&2
  exit 1
fi

# ADR-005: WSL2 12 GB Consumer GPU Memory Policy
export JAX_COMPILATION_CACHE_DIR="${JAX_COMPILATION_CACHE_DIR:-${HOME}/.cache/jax}"
export TF_FORCE_UNIFIED_MEMORY=0
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.75

mkdir -p "${JAX_COMPILATION_CACHE_DIR}" "${OUT_DIR}"

exec pixi run colabfold_batch \
  --amber \
  --num-relax 1 \
  --use-gpu-relax \
  --templates \
  --max-msa 256:512 \
  --num-recycle 3 \
  --sort-queries-by length \
  --recompile-padding 50 \
  "$@" \
  "${FASTA_PATH}" \
  "${OUT_DIR}" \
  </dev/null
