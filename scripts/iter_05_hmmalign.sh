#!/bin/bash --login
#SBATCH --job-name=iter05_hmmalign
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --mem=16G
#SBATCH --output=logs/iter05_hmmalign_%A_%a.out
#SBATCH --error=logs/iter05_hmmalign_%A_%a.err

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

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

trimmed_fastas=( "${CHUNK_DIR}"/OG*.iteration${ITER}.trimmed.fasta.gz )

if (( ${#trimmed_fastas[@]} == 0 )); then
  echo "[ERROR] No trimmed FASTA files found in $CHUNK_DIR" >&2
  echo "[ERROR] iter_04_trim.sh probably failed or produced no usable output." >&2
  exit 1
fi

TMPDIR="${CHUNK_DIR}/tmp_hmmalign_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

echo "[INFO] ITER=$ITER"
echo "[INFO] CHUNK_DIR=$CHUNK_DIR"
echo "[INFO] input trimmed FASTA: ${#trimmed_fastas[@]}"
echo "[INFO] TMPDIR=$TMPDIR"
echo "[INFO] HOST=$(hostname)"

for FASTA in "${trimmed_fastas[@]}"; do
  [[ -f "$FASTA" ]] || continue

  OG="$(basename "$FASTA" .iteration${ITER}.trimmed.fasta.gz)"
  HMM="$(get_prev_hmm "$OG" || true)"
  SEED_ALN="$(get_prev_aln "$OG" || true)"
  OUT_KEEP="${CHUNK_DIR}/${OG}.iteration${ITER}.aln"

  rm -f "$OUT_KEEP"

  if [[ -z "$HMM" || ! -f "$HMM" ]]; then
    echo "[WARN] Skip ${OG}: previous HMM not found (${HMM})"
    continue
  fi

  if [[ -z "$SEED_ALN" || ! -f "$SEED_ALN" ]]; then
    echo "[WARN] Skip ${OG}: seed alignment not found (${SEED_ALN})"
    continue
  fi

  if ! gzip -t "$FASTA" 2>/dev/null || ! zgrep -qm1 '^>' "$FASTA"; then
    echo "[WARN] Drop ${OG}: bad or empty trimmed input"
    rm -f "$FASTA"
    continue
  fi

  zcat "$FASTA" > "${TMPDIR}/${OG}.fa"

  if ! hmmalign --amino --outformat afa \
        --mapali "$SEED_ALN" \
        "$HMM" "${TMPDIR}/${OG}.fa" \
        > "${TMPDIR}/${OG}.raw.aln"; then
    echo "[WARN] Fail hmmalign ${OG}"
    rm -f "${TMPDIR}/${OG}.fa" "${TMPDIR}/${OG}.raw.aln"
    continue
  fi

  python3 - "${TMPDIR}/${OG}.raw.aln" "${TMPDIR}/${OG}.raw.norm.aln" <<'PY'
import sys

inp, outp = sys.argv[1], sys.argv[2]

def parse_fasta(p):
    h = None
    s = []
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(s)
                h = line.rstrip("\n")[1:]
                s = []
            else:
                s.append(line.strip().replace(".", "-"))
        if h is not None:
            yield h, "".join(s)

recs = list(parse_fasta(inp))
if not recs:
    open(outp, "w").close()
    sys.exit(0)

maxlen = max(len(seq) for _, seq in recs)

with open(outp, "w") as o:
    for h, seq in recs:
        if len(seq) < maxlen:
            seq = seq + ("-" * (maxlen - len(seq)))
        elif len(seq) > maxlen:
            seq = seq[:maxlen]
        o.write(f">{h}\n{seq}\n")
PY

  if [[ -s "${TMPDIR}/${OG}.raw.norm.aln" ]] && grep -qm1 '^>' "${TMPDIR}/${OG}.raw.norm.aln"; then
    mv "${TMPDIR}/${OG}.raw.norm.aln" "$OUT_KEEP"
    echo "[INFO] OK ${OG}"
  else
    echo "[WARN] ${OG}: hmmalign produced empty normalized alignment"
    rm -f "${TMPDIR}/${OG}.raw.norm.aln"
  fi

  rm -f "${TMPDIR}/${OG}.fa" "${TMPDIR}/${OG}.raw.aln"
done

N_ALN=$(find "$CHUNK_DIR" -maxdepth 1 -name "OG*.iteration${ITER}.aln" -type f -size +0c | wc -l)

echo "[INFO] hmmalign summary:"
echo "[INFO]   input trimmed FASTA: ${#trimmed_fastas[@]}"
echo "[INFO]   output alignments:   $N_ALN"

if (( N_ALN == 0 )); then
  echo "[ERROR] No alignments were produced by hmmalign." >&2
  exit 1
fi

echo "[DONE] hmmalign iteration${ITER} completed for chunk ${SLURM_ARRAY_TASK_ID}"
