#!/bin/bash --login
#SBATCH --job-name=iter07_hmmbuild
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --output=logs/iter07_hmmbuild_%A_%a.out
#SBATCH --error=logs/iter07_hmmbuild_%A_%a.err

set -euo pipefail
shopt -s nullglob

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID non definito}"
: "${ITER:?ITER non definita}"

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

source scripts/iter_common.sh

module load hmmer/3.4 2>/dev/null || true

CHUNK_DIR="${CHUNKS_DIR}/chunk_${SLURM_ARRAY_TASK_ID}"
HMM_DIR="${CHUNK_DIR}/hmms"

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

mkdir -p "$HMM_DIR"

input_alns=( "${CHUNK_DIR}"/OG*.iteration${ITER}.hhf.aln )

if (( ${#input_alns[@]} == 0 )); then
  echo "[ERROR] No hhfilter alignments found in $CHUNK_DIR" >&2
  echo "[ERROR] iter_06_hhfilter.sh probably produced no output." >&2
  exit 1
fi

echo "[INFO] ITER=$ITER"
echo "[INFO] CHUNK_DIR=$CHUNK_DIR"
echo "[INFO] HMM_DIR=$HMM_DIR"
echo "[INFO] input alignments: ${#input_alns[@]}"
echo "[INFO] HOST=$(hostname)"

for aln in "${input_alns[@]}"; do
  [[ -f "$aln" ]] || continue

  og="$(basename "$aln" .iteration${ITER}.hhf.aln)"
  out="${HMM_DIR}/${og}.iteration${ITER}.hmm"

  rm -f "$out"

  echo "[INFO] hmmbuild ${og}"

  if ! hmmbuild --cpu "${SLURM_CPUS_PER_TASK}" "$out" "$aln"; then
    echo "[WARN] hmmbuild failed for ${og}" >&2
    rm -f "$out"
    continue
  fi

  if [[ ! -s "$out" ]]; then
    echo "[WARN] hmmbuild produced empty HMM for ${og}" >&2
    rm -f "$out"
  fi
done

n_hmm=$(find "$HMM_DIR" -maxdepth 1 -name "OG*.iteration${ITER}.hmm" -type f -size +0c | wc -l)

echo "[INFO] HMMs built: $n_hmm"

if (( n_hmm == 0 )); then
  echo "[ERROR] No HMMs were built." >&2
  exit 1
fi

echo "[DONE] hmmbuild iteration${ITER} completed for chunk ${SLURM_ARRAY_TASK_ID}"
