#!/bin/bash --login
#SBATCH --job-name=iter09_parse
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=03:00:00
#SBATCH --mem=16G
#SBATCH --output=logs/iter09_parse_%j.out
#SBATCH --error=logs/iter09_parse_%j.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config file not found: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

: "${ITER:?ITER is not defined}"

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

source scripts/iter_common.sh

mkdir -p "$RESULTS_DIR" "$LOG_DIR"

OUT_GZ="$CURRENT_ITER_HITS"
FILE_LIST="${RESULTS_DIR}/iteration${ITER}_res_tab_files.list"

find "$CHUNKS_DIR" -name "*.res.tab" | sort > "$FILE_LIST"

if [[ ! -s "$FILE_LIST" ]]; then
  echo "[ERROR] No .res.tab files found in $CHUNKS_DIR" >&2
  exit 1
fi

echo "[INFO] ITER=$ITER"
echo "[INFO] CHUNKS_DIR=$CHUNKS_DIR"
echo "[INFO] File list: $FILE_LIST"
echo "[INFO] Number of .res.tab files: $(wc -l < "$FILE_LIST")"
echo "[INFO] Output current iteration hits: $OUT_GZ"
echo "[INFO] EVALUE_THRESHOLD=$EVALUE_THRESHOLD"
echo "[INFO] HOST=$(hostname)"
echo "[INFO] Started at $(date)"

export FILE_LIST
export OUT_GZ
export EVALUE_THRESHOLD

python3 - <<'PY'
import gzip
import os
from pathlib import Path

file_list = Path(os.environ["FILE_LIST"])
out_gz = Path(os.environ["OUT_GZ"])
threshold = float(os.environ["EVALUE_THRESHOLD"])

# Best assignment per target:
# target -> (score, evalue, og)
best = {}

n_files = 0
n_lines = 0
n_pass = 0
n_bad = 0

with open(file_list) as fl:
    for path in fl:
        path = path.strip()
        if not path:
            continue

        n_files += 1

        with open(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue

                n_lines += 1
                parts = line.strip().split()

                # HMMER tblout expected fields:
                # target name = parts[0]
                # query name  = parts[2]
                # full evalue = parts[4]
                # full score  = parts[5]
                if len(parts) < 6:
                    n_bad += 1
                    continue

                target = parts[0]

                # Query names are expected to be:
                # OGxxxx.iterationN
                # or OGxxxx.filtered
                # We keep only the OG prefix.
                query = parts[2].split(".", 1)[0]

                try:
                    evalue = float(parts[4])
                    score = float(parts[5])
                except ValueError:
                    n_bad += 1
                    continue

                if evalue >= threshold:
                    continue

                n_pass += 1

                prev = best.get(target)
                if (
                    prev is None
                    or score > prev[0]
                    or (score == prev[0] and evalue < prev[1])
                ):
                    best[target] = (score, evalue, query)

out_gz.parent.mkdir(parents=True, exist_ok=True)

# This file stores current-iteration hits only.
# Columns:
#   OG    target    evalue    score
with gzip.open(out_gz, "wt") as out:
    for target in sorted(best):
        score, evalue, og = best[target]
        out.write(f"{og}\t{target}\t{evalue:.3g}\t{score:.3f}\n")

print(f"[INFO] Parsed .res.tab files:      {n_files:,}")
print(f"[INFO] Parsed hit lines:          {n_lines:,}")
print(f"[INFO] Hits passing threshold:    {n_pass:,}")
print(f"[INFO] Malformed lines skipped:   {n_bad:,}")
print(f"[INFO] Best target assignments:   {len(best):,}")
print(f"[DONE] Current iteration hits written: {out_gz}")
PY

if [[ ! -s "$OUT_GZ" ]]; then
  echo "[ERROR] Current iteration hits file is empty: $OUT_GZ" >&2
  exit 1
fi

echo "[DONE] iter_09_parse_tblout completed for iteration${ITER}"
echo "[INFO] Finished at $(date)"
