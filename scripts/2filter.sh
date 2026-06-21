#!/bin/bash --login
#SBATCH --job-name=step02_filter
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --output=logs/step02_%j.out
#SBATCH --error=logs/step02_%j.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

mkdir -p "$FILTERED_FASTAS_DIR" "$LOG_DIR"

module load seqkit || true

shopt -s nullglob
files=("$ORTHOGROUP_FASTAS_DIR"/*.fasta)

if [[ ${#files[@]} -eq 0 ]]; then
  echo "[ERROR] Nessun file .fasta trovato in $ORTHOGROUP_FASTAS_DIR" >&2
  exit 1
fi

for f in "${files[@]}"; do
    base=$(basename "$f" .fasta)
    out="$FILTERED_FASTAS_DIR/${base}.filtered.fasta"

    echo "[INFO] Filtering $f -> $out"

    seqkit seq "$f" -M "$MAX_SEQ_LEN" \
        | seqkit sort -lr \
        | seqkit rmdup --id-regexp "_(\\S+)" -w 0 \
        > "$out"
done

echo "[DONE] Filtering completato"
