#!/bin/bash --login
#SBATCH --job-name=iter02_filter
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --output=logs/iter02_filter_%j.out
#SBATCH --error=logs/iter02_filter_%j.err

set -euo pipefail
shopt -s nullglob

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config file not found: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

source scripts/iter_common.sh

RAW_DIR="${CURRENT_ITER_DIR}/staging/raw_fastas"
FILTERED_DIR="${CURRENT_ITER_DIR}/staging/filtered_fastas"

mkdir -p "$FILTERED_DIR" "$LOG_DIR"

echo "[INFO] ITER=$ITER"
echo "[INFO] Filtering started at $(date)"
echo "[INFO] Host: $(hostname)"
echo "[INFO] Input raw FASTA dir:      $RAW_DIR"
echo "[INFO] Output filtered FASTA dir: $FILTERED_DIR"

if [[ ! -d "$RAW_DIR" ]]; then
  echo "[ERROR] Raw FASTA directory not found: $RAW_DIR" >&2
  exit 1
fi

command -v seqkit >/dev/null 2>&1 && seqkit version || true

T="${SLURM_CPUS_PER_TASK:-4}"

raw_fastas=( "$RAW_DIR"/OG*.iteration${ITER}.fasta.gz )

if (( ${#raw_fastas[@]} == 0 )); then
  echo "[ERROR] No raw FASTA files found in $RAW_DIR" >&2
  exit 1
fi

n_total=0
n_ok=0
n_empty=0

for fasta in "${raw_fastas[@]}"; do
  [[ -f "$fasta" ]] || continue
  ((n_total+=1))

  base=$(basename "$fasta" .fasta.gz)
  out="${FILTERED_DIR}/${base}.filtered.fasta.gz"
  tmp="${out}.tmp"

  rm -f "$out" "$tmp"

  echo "[INFO] Filtering $base"

  seqkit seq "$fasta" -M "$MAX_SEQ_LEN" \
    | seqkit sort -lr --threads "$T" \
    | seqkit rmdup --id-regexp "^([0-9]+_[0-9]+)" -w 0 --threads "$T" \
    | gzip -c > "$tmp"

  if [[ -s "$tmp" ]] && gzip -t "$tmp" 2>/dev/null && zgrep -qm1 '^>' "$tmp"; then
    mv "$tmp" "$out"
    rm -f "$fasta"
    ((n_ok+=1))
  else
    echo "[WARN] Filtered output is empty or invalid for $base"
    rm -f "$tmp" "$out"
    rm -f "$fasta"
    ((n_empty+=1))
  fi
done

echo "[INFO] Filtering summary:"
echo "[INFO]   raw FASTA files processed: $n_total"
echo "[INFO]   valid filtered FASTA:       $n_ok"
echo "[INFO]   empty/invalid outputs:      $n_empty"

if (( n_ok == 0 )); then
  echo "[ERROR] No valid filtered FASTA files were produced." >&2
  exit 1
fi

echo "[DONE] Filtering completed for iteration${ITER}"
echo "[INFO] Finished at $(date)"
