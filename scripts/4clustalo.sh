#!/bin/bash --login
#SBATCH --job-name=step04_clustalo
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
#SBATCH --mem=16G
#SBATCH --output=logs/clustalo_%A_%a.out
#SBATCH --error=logs/clustalo_%A_%a.err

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

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

shopt -s nullglob
fastas=("$CHUNK_DIR"/*.fasta)

if [[ ${#fastas[@]} -eq 0 ]]; then
  echo "[ERROR] Nessun file .fasta trovato in $CHUNK_DIR" >&2
  exit 1
fi

for fasta in "${fastas[@]}"; do
    out="${fasta%.fasta}.aln"
    echo "[INFO] Clustal Omega: $fasta -> $out"
    clustalo -i "$fasta" -o "$out" --threads "$CLUSTALO_THREADS" --force
done

echo "[DONE] Clustal Omega completato per chunk ${SLURM_ARRAY_TASK_ID}"
