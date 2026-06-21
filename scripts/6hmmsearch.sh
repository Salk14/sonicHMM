#!/bin/bash --login
#SBATCH --job-name=step06_hmmsearch
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=32
#SBATCH --time=3-00:00:00
#SBATCH --mem=48G
#SBATCH --output=logs/hmmsearch_%A_%a.out
#SBATCH --error=logs/hmmsearch_%A_%a.err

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

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

CHUNK_DIR="${CHUNKS_DIR}/chunk_${SLURM_ARRAY_TASK_ID}"
HMM_DIR="${CHUNK_DIR}/hmms"

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

if [[ ! -d "$HMM_DIR" ]]; then
  echo "[ERROR] Directory HMM non trovata: $HMM_DIR" >&2
  exit 1
fi

if [[ ! -f "$TARGET_DB" ]]; then
  echo "[ERROR] Database target non trovato: $TARGET_DB" >&2
  exit 1
fi

shopt -s nullglob
hmm_files=("$HMM_DIR"/*.hmm)

if [[ ${#hmm_files[@]} -eq 0 ]]; then
  echo "[ERROR] Nessun file .hmm trovato in $HMM_DIR" >&2
  exit 1
fi

printf '%s\n' "${hmm_files[@]}" | \
parallel --jobs "$HMMSEARCH_JOBS" \
'hmmsearch --cpu '"$HMMSEARCH_CPU"' --noali -E '"$EVALUE_THRESHOLD"' \
--tblout {}.res.tab \
{} '"$TARGET_DB"' > /dev/null'

echo "[DONE] hmmsearch completato per chunk ${SLURM_ARRAY_TASK_ID}"
