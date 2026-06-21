#!/bin/bash --login
#SBATCH --job-name=iter01_fastas
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --output=logs/iter01_fastas_%j.out
#SBATCH --error=logs/iter01_fastas_%j.err

set -euo pipefail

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

mkdir -p "$CURRENT_ITER_DIR" "$LOG_DIR"

RAW_DIR="${CURRENT_ITER_DIR}/staging/raw_fastas"
FILTERED_STAGE_DIR="${CURRENT_ITER_DIR}/staging/filtered_fastas"

# Clean previous staging and old root-level FASTA leftovers.
rm -rf "$RAW_DIR" "$FILTERED_STAGE_DIR"
mkdir -p "$RAW_DIR" "$FILTERED_STAGE_DIR"

find "$CURRENT_ITER_DIR" -maxdepth 1 -type f -name "OG*.iteration${ITER}.fasta.gz" -delete
find "$CURRENT_ITER_DIR" -maxdepth 1 -type f -name "OG*.iteration${ITER}.filtered.fasta.gz" -delete

export MAPPING="${PREV_FASTA_MAPPING}"
export OUTDIR="$RAW_DIR"

if [[ ! -f "$MAPPING" ]]; then
  echo "[ERROR] Input mapping not found: $MAPPING" >&2
  exit 1
fi

if [[ ! -f "$TARGET_DB" ]]; then
  echo "[ERROR] TARGET_DB not found: $TARGET_DB" >&2
  exit 1
fi

echo "[INFO] ITER=$ITER"
echo "[INFO] PREV_ITER=$PREV_ITER"
echo "[INFO] MAPPING=$MAPPING"
echo "[INFO] TARGET_DB=$TARGET_DB"
echo "[INFO] RAW_DIR=$RAW_DIR"
echo "[INFO] HOST=$(hostname)"

python3 - <<'PY'
import gzip
import os
from pathlib import Path
from collections import OrderedDict
from Bio import SeqIO

mapping_path = Path(os.environ["MAPPING"])
db_path = Path(os.environ["TARGET_DB"])
out_dir = Path(os.environ["OUTDIR"])
iter_n = os.environ["ITER"]

out_dir.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# Read mapping: target_id -> OG
# Only the first two columns are used.
# This supports both:
#   OG target
# and:
#   OG target evalue score
# ------------------------------------------------------------

target_to_og = {}
n_map_lines = 0
n_malformed = 0
n_duplicate_targets = 0

with gzip.open(mapping_path, "rt") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue

        parts = line.split("\t")
        if len(parts) < 2:
            n_malformed += 1
            continue

        og, target = parts[0].strip(), parts[1].strip()
        if not og or not target:
            n_malformed += 1
            continue

        if target in target_to_og:
            n_duplicate_targets += 1
            continue

        target_to_og[target] = og
        n_map_lines += 1

if not target_to_og:
    raise SystemExit(f"[ERROR] No valid target IDs found in mapping: {mapping_path}")

print(f"[INFO] Valid mapping rows: {n_map_lines:,}")
print(f"[INFO] Unique target IDs:   {len(target_to_og):,}")
print(f"[INFO] Malformed rows:      {n_malformed:,}")
print(f"[INFO] Duplicate targets:   {n_duplicate_targets:,}")

# ------------------------------------------------------------
# Stream TARGET_DB once and write OG-specific FASTAs directly.
# No mega-FASTA is created and no large sequence dictionary is
# loaded in RAM.
# ------------------------------------------------------------

MAX_OPEN = 200
handles = OrderedDict()
written_per_og = {}
written_total = 0

def get_handle(og: str):
    if og in handles:
        handles.move_to_end(og)
        return handles[og]

    if len(handles) >= MAX_OPEN:
        _, old_handle = handles.popitem(last=False)
        old_handle.close()

    fp = out_dir / f"{og}.iteration{iter_n}.fasta"
    handle = open(fp, "a")
    handles[og] = handle
    return handle

for record in SeqIO.parse(str(db_path), "fasta"):
    og = target_to_og.get(record.id)
    if og is None:
        continue

    handle = get_handle(og)
    SeqIO.write(record, handle, "fasta")

    written_per_og[og] = written_per_og.get(og, 0) + 1
    written_total += 1

for handle in handles.values():
    handle.close()

print(f"[INFO] Total sequences written: {written_total:,}")
print(f"[INFO] OG FASTA files written:  {len(written_per_og):,}")

if written_total == 0:
    raise SystemExit("[ERROR] No sequences were extracted from TARGET_DB. Check mapping IDs vs TARGET_DB headers.")

# ------------------------------------------------------------
# Compress raw OG FASTAs.
# ------------------------------------------------------------

compressed = 0

for fp in sorted(out_dir.glob(f"OG*.iteration{iter_n}.fasta")):
    gz = fp.with_suffix(fp.suffix + ".gz")

    with open(fp, "rb") as fin, gzip.open(gz, "wb") as fout:
        fout.writelines(fin)

    fp.unlink()
    compressed += 1

print(f"[INFO] Compressed raw FASTA files: {compressed:,}")

if compressed == 0:
    raise SystemExit("[ERROR] No compressed raw FASTA files were produced.")
PY

echo "[DONE] FASTA generation completed for iteration${ITER}"
