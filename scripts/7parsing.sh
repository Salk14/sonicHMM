#!/bin/bash --login
#SBATCH --job-name=step07_final_assign
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/step07_%j.out
#SBATCH --error=logs/step07_%j.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config not found: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

mkdir -p "$RESULTS_DIR" "$LOG_DIR"

OUT_GZ="$RESULTS_DIR/sonicHMM_OG2genes.tab.gz"
FILE_LIST="$RESULTS_DIR/res_tab_files.list"

find "$CHUNKS_DIR" -name "*.res.tab" | sort > "$FILE_LIST"

if [[ ! -s "$FILE_LIST" ]]; then
  echo "[ERROR] No .res.tab files found in $CHUNKS_DIR" >&2
  exit 1
fi

echo "[INFO] Found $(wc -l < "$FILE_LIST") .res.tab files"
echo "[INFO] Parsing HMMER hits..."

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

best = {}
n_files = 0
n_lines = 0
n_hits = 0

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

                if len(parts) < 6:
                    continue

                target = parts[0]
                query = parts[2].split(".", 1)[0]

                try:
                    evalue = float(parts[4])
                    score = float(parts[5])
                except ValueError:
                    continue

                if evalue >= threshold:
                    continue

                n_hits += 1

                prev = best.get(target)
                if prev is None or score > prev[0] or (score == prev[0] and evalue < prev[1]):
                    best[target] = (score, evalue, query)

out_gz.parent.mkdir(parents=True, exist_ok=True)

with gzip.open(out_gz, "wt") as out:
    for target in sorted(best):
        score, evalue, og = best[target]
        out.write(f"{og}\t{target}\n")

print(f"[INFO] Parsed files: {n_files:,}")
print(f"[INFO] Parsed hit lines: {n_lines:,}")
print(f"[INFO] Hits passing threshold: {n_hits:,}")
print(f"[INFO] Best target assignments: {len(best):,}")
print(f"[DONE] Wrote: {out_gz}")
PY

echo "[DONE] Final parsing completed"
echo "[DONE] Output: $OUT_GZ"
