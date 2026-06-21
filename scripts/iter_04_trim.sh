#!/bin/bash --login
#SBATCH --job-name=iter04_trim
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=10
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --output=logs/iter04_trim_%A_%a.out
#SBATCH --error=logs/iter04_trim_%A_%a.err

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

CPU_PER_OG=1
PROCS=$(( SLURM_CPUS_PER_TASK / CPU_PER_OG ))
(( PROCS < 1 )) && PROCS=1

TMPDIR="${CHUNK_DIR}/tmp_trim_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

echo "[INFO] ITER=$ITER"
echo "[INFO] CHUNK_DIR=$CHUNK_DIR"
echo "[INFO] PREV_ITER=$PREV_ITER"
echo "[INFO] PROCS=$PROCS"
echo "[INFO] TMPDIR=$TMPDIR"
echo "[INFO] HOST=$(hostname)"

run_one() {
  local FASTA_IN="$1"
  [[ -f "$FASTA_IN" ]] || return 0

  local OG
  OG="$(basename "$FASTA_IN" .iteration${ITER}.filtered.fasta.gz)"

  local HMM
  HMM="$(get_prev_hmm "$OG" || true)"

  local FASTA_OUT TMP_FASTA DOMTBL HMMERR HMMSTATERR
  FASTA_OUT="${CHUNK_DIR}/${OG}.iteration${ITER}.trimmed.fasta.gz"
  TMP_FASTA="${TMPDIR}/${OG}.tmp.fasta"
  DOMTBL="${TMPDIR}/${OG}.domtblout"
  HMMERR="${TMPDIR}/${OG}.hmmsearch.err"
  HMMSTATERR="${TMPDIR}/${OG}.hmmstat.err"

  rm -f "$FASTA_OUT" "$TMP_FASTA" "$DOMTBL" "$HMMERR" "$HMMSTATERR"

  if [[ -z "$HMM" || ! -f "$HMM" ]]; then
    echo "[WARN] Skip ${OG}: previous HMM not found (${HMM})"
    return 0
  fi

  if ! gzip -t "$FASTA_IN" 2>/dev/null || ! zgrep -qm1 '^>' "$FASTA_IN"; then
    echo "[WARN] Drop ${OG}: input FASTA corrupted or empty"
    return 0
  fi

  if ! hmmstat "$HMM" >/dev/null 2>"$HMMSTATERR"; then
    echo "[WARN] Skip ${OG}: invalid HMM file"
    echo "[WARN] HMM: $HMM"
    echo "[WARN] hmmstat stderr:"
    tail -20 "$HMMSTATERR" || true
    return 0
  fi

  zcat "$FASTA_IN" > "$TMP_FASTA"

  if [[ ! -s "$TMP_FASTA" ]] || ! grep -qm1 '^>' "$TMP_FASTA"; then
    echo "[WARN] Skip ${OG}: temporary FASTA is empty after decompression"
    return 0
  fi

  if ! hmmsearch --cpu "${CPU_PER_OG}" \
        --domtblout "$DOMTBL" \
        "$HMM" \
        "$TMP_FASTA" \
        >/dev/null \
        2>"$HMMERR"; then
    echo "[WARN] Fail hmmsearch ${OG}"
    echo "[WARN] HMM:   $HMM"
    echo "[WARN] FASTA: $FASTA_IN"
    echo "[WARN] hmmsearch stderr:"
    tail -20 "$HMMERR" || true
    return 0
  fi

  python3 - "$DOMTBL" "$TMP_FASTA" "$FASTA_OUT" <<'PY'
import sys
import os
import gzip

def parse_domtbl_best_domain(domtbl_path):
    best = {}

    with open(domtbl_path, "r") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue

            parts = line.strip().split()
            if len(parts) < 19:
                continue

            target = parts[0]

            try:
                i_eval = float(parts[12])
                ali_from = int(parts[17])
                ali_to = int(parts[18])
            except Exception:
                continue

            prev = best.get(target)
            if prev is None or i_eval < prev[2]:
                best[target] = (ali_from, ali_to, i_eval)

    return {target: (ali_from, ali_to) for target, (ali_from, ali_to, _i_eval) in best.items()}

def trim_fasta(domtbl_path, fasta_path, out_path):
    coords = parse_domtbl_best_domain(domtbl_path)

    n_in = 0
    n_trimmed = 0

    with gzip.open(out_path, "wt") as out_f:
        if not coords:
            return n_in, n_trimmed

        header = None
        sid = None
        chunks = []

        def flush():
            nonlocal header, sid, chunks, n_in, n_trimmed

            if header is None:
                return

            n_in += 1

            if sid not in coords:
                return

            ali_from, ali_to = coords[sid]
            seq = "".join(chunks)
            n = len(seq)

            if ali_from < 1 or ali_to > n or ali_from > ali_to:
                return

            trimmed = seq[ali_from - 1:ali_to]
            if not trimmed:
                return

            out_f.write(header + "\n")
            for i in range(0, len(trimmed), 80):
                out_f.write(trimmed[i:i+80] + "\n")

            n_trimmed += 1

        with open(fasta_path, "rt") as f:
            for line in f:
                line = line.rstrip()
                if not line:
                    continue

                if line.startswith(">"):
                    flush()
                    header = line
                    sid = line[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line.strip())

            flush()

    return n_in, n_trimmed

def main():
    if len(sys.argv) != 4:
        raise SystemExit("[ERROR] Expected: domtbl fasta out_fasta_gz")

    domtbl, fasta, out = sys.argv[1], sys.argv[2], sys.argv[3]

    if not os.path.isfile(domtbl):
        raise SystemExit(f"[ERROR] domtblout not found: {domtbl}")

    if not os.path.isfile(fasta):
        raise SystemExit(f"[ERROR] FASTA not found: {fasta}")

    n_in, n_trimmed = trim_fasta(domtbl, fasta, out)
    print(f"[INFO] trim_fasta input_sequences={n_in} trimmed_sequences={n_trimmed}")

if __name__ == "__main__":
    main()
PY

  if [[ -s "$FASTA_OUT" ]] && gzip -t "$FASTA_OUT" 2>/dev/null && zgrep -qm1 '^>' "$FASTA_OUT"; then
    echo "[INFO] OK ${OG}"
  else
    echo "[WARN] ${OG}: trimming produced empty or invalid output"
    rm -f "$FASTA_OUT"
  fi
}

export -f run_one
export -f get_prev_hmm
export ITER CHUNK_DIR TMPDIR CPU_PER_OG

FASTAS=( "${CHUNK_DIR}"/OG*.iteration${ITER}.filtered.fasta.gz )

if (( ${#FASTAS[@]} == 0 )); then
  echo "[ERROR] No filtered FASTA files found in ${CHUNK_DIR}" >&2
  exit 1
fi

printf "%s\n" "${FASTAS[@]}" | xargs -n 1 -P "${PROCS}" bash -lc 'run_one "$0"'

N_INPUT=${#FASTAS[@]}
N_OK=$(find "$CHUNK_DIR" -maxdepth 1 -name "OG*.iteration${ITER}.trimmed.fasta.gz" -type f -size +0c | wc -l)

echo "[INFO] Trimming summary:"
echo "[INFO]   input FASTA files:  $N_INPUT"
echo "[INFO]   valid trimmed FASTA: $N_OK"

if (( N_OK == 0 )); then
  echo "[ERROR] No valid trimmed FASTA files were produced in $CHUNK_DIR" >&2
  echo "[ERROR] The iteration cannot continue." >&2
  exit 1
fi

echo "[DONE] Trimming iteration${ITER} completed for chunk ${SLURM_ARRAY_TASK_ID}"
