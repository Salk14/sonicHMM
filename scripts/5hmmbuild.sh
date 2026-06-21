#!/bin/bash --login
#SBATCH --job-name=step05_hmmbuild
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --output=logs/hmmbuild_%A_%a.out
#SBATCH --error=logs/hmmbuild_%A_%a.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID non definito}"

mkdir -p "$LOG_DIR"

CHUNK_DIR="${CHUNKS_DIR}/chunk_${SLURM_ARRAY_TASK_ID}"
OUT_DIR="${CHUNK_DIR}/hmms"

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

mkdir -p "$OUT_DIR"

shopt -s nullglob
aln_files=("$CHUNK_DIR"/*.aln)

if [[ ${#aln_files[@]} -eq 0 ]]; then
  echo "[ERROR] Nessun file .aln trovato in $CHUNK_DIR" >&2
  exit 1
fi

for aln in "${aln_files[@]}"; do
    base=$(basename "$aln" .aln)
    out_hmm="$OUT_DIR/${base}.hmm"
    echo "[INFO] hmmbuild: $aln -> $out_hmm"
    hmmbuild "$out_hmm" "$aln"
done

echo "[DONE] hmmbuild completato per chunk ${SLURM_ARRAY_TASK_ID}"
