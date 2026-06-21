#!/bin/bash --login
#SBATCH --job-name=iter10_newseq
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/iter10_newseq_%j.out
#SBATCH --error=logs/iter10_newseq_%j.err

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

echo "[INFO] ITER=$ITER"
echo "[INFO] PREV_OG2GENES=$PREV_OG2GENES"
echo "[INFO] CURRENT_ITER_HITS=$CURRENT_ITER_HITS"
echo "[INFO] CURRENT_NEW_ONLY=$CURRENT_NEW_ONLY"
echo "[INFO] CURRENT_OG2GENES=$CURRENT_OG2GENES"
echo "[INFO] HOST=$(hostname)"
echo "[INFO] Started at $(date)"

if [[ ! -f "$PREV_OG2GENES" ]]; then
  echo "[ERROR] Previous cumulative OG2genes file not found: $PREV_OG2GENES" >&2
  exit 1
fi

if [[ ! -f "$CURRENT_ITER_HITS" ]]; then
  echo "[ERROR] Current iteration hits file not found: $CURRENT_ITER_HITS" >&2
  exit 1
fi

export PREV_OG2GENES
export CURRENT_ITER_HITS
export CURRENT_NEW_ONLY
export CURRENT_OG2GENES

python3 - <<'PY'
import gzip
import os
from pathlib import Path

prev_file = Path(os.environ["PREV_OG2GENES"])
hits_file = Path(os.environ["CURRENT_ITER_HITS"])
new_only_file = Path(os.environ["CURRENT_NEW_ONLY"])
cumulative_file = Path(os.environ["CURRENT_OG2GENES"])

def read_mapping_first_two_columns(path):
    """
    Read a gzipped OG2genes-like file.
    Uses only the first two columns:
      OG<TAB>target

    Extra columns, such as evalue and score, are ignored.
    """
    rows = []
    malformed = 0

    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 2:
                malformed += 1
                continue

            og = parts[0].strip()
            target = parts[1].strip()

            if not og or not target:
                malformed += 1
                continue

            rows.append((og, target))

    return rows, malformed

# ------------------------------------------------------------
# Load previous cumulative mapping
# ------------------------------------------------------------
print(f"[INFO] Reading previous cumulative mapping: {prev_file}")
prev_rows, prev_malformed = read_mapping_first_two_columns(prev_file)

old_targets = set()
prev_dedup_rows = []
seen_prev_targets = set()

for og, target in prev_rows:
    old_targets.add(target)

    # Keep one assignment per target in the cumulative mapping.
    # If duplicates exist, keep the first encountered assignment.
    if target not in seen_prev_targets:
        prev_dedup_rows.append((og, target))
        seen_prev_targets.add(target)

print(f"[INFO] Previous rows read:              {len(prev_rows):,}")
print(f"[INFO] Previous malformed rows:         {prev_malformed:,}")
print(f"[INFO] Previous unique targets:         {len(old_targets):,}")
print(f"[INFO] Previous deduplicated rows:      {len(prev_dedup_rows):,}")

# ------------------------------------------------------------
# Load current iteration hits and keep only truly new targets
# ------------------------------------------------------------
print(f"[INFO] Reading current iteration hits: {hits_file}")
hit_rows, hit_malformed = read_mapping_first_two_columns(hits_file)

new_rows = []
seen_new_targets = set()

skipped_known_targets = 0
skipped_duplicate_new_targets = 0

for og, target in hit_rows:
    if target in old_targets:
        skipped_known_targets += 1
        continue

    # Keep only one OG assignment per newly discovered target.
    if target in seen_new_targets:
        skipped_duplicate_new_targets += 1
        continue

    new_rows.append((og, target))
    seen_new_targets.add(target)

print(f"[INFO] Current hit rows read:           {len(hit_rows):,}")
print(f"[INFO] Current malformed rows:          {hit_malformed:,}")
print(f"[INFO] Known targets skipped:           {skipped_known_targets:,}")
print(f"[INFO] Duplicate new targets skipped:   {skipped_duplicate_new_targets:,}")
print(f"[INFO] New-only rows kept:              {len(new_rows):,}")

new_only_file.parent.mkdir(parents=True, exist_ok=True)
cumulative_file.parent.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# Write current new-only mapping
# ------------------------------------------------------------
with gzip.open(new_only_file, "wt") as out:
    for og, target in new_rows:
        out.write(f"{og}\t{target}\n")

# ------------------------------------------------------------
# Write updated cumulative mapping
#
# cumulative_N = cumulative_(N-1) + new_only_N
# ------------------------------------------------------------
with gzip.open(cumulative_file, "wt") as out:
    for og, target in prev_dedup_rows:
        out.write(f"{og}\t{target}\n")

    for og, target in new_rows:
        out.write(f"{og}\t{target}\n")

print(f"[DONE] New-only mapping written:      {new_only_file}")
print(f"[DONE] Cumulative mapping written:    {cumulative_file}")
print(f"[INFO] Final cumulative rows:         {len(prev_dedup_rows) + len(new_rows):,}")
PY

echo "[DONE] iter_10_newseq completed for iteration${ITER}"
echo "[INFO] Finished at $(date)"
