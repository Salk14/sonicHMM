#!/bin/bash --login
#SBATCH --job-name=iter03_chunks
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/iter03_chunks_%j.out
#SBATCH --error=logs/iter03_chunks_%j.err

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

STAGING_DIR="${CURRENT_ITER_DIR}/staging"
FILTERED_DIR="${STAGING_DIR}/filtered_fastas"
CHUNKS_DIR="${CURRENT_ITER_DIR}/chunks"

mkdir -p "$CHUNKS_DIR" "$LOG_DIR"

echo "[INFO] ITER=$ITER"
echo "[INFO] CURRENT_ITER_DIR=$CURRENT_ITER_DIR"
echo "[INFO] FILTERED_DIR=$FILTERED_DIR"
echo "[INFO] CHUNKS_DIR=$CHUNKS_DIR"
echo "[INFO] NCHUNKS=$NCHUNKS"
echo "[INFO] Host=$(hostname)"

if [[ ! -d "$FILTERED_DIR" ]]; then
  echo "[ERROR] Filtered FASTA staging directory not found: $FILTERED_DIR" >&2
  exit 1
fi

# Remove old chunk directories from previous runs.
for d in "$CHUNKS_DIR"/chunk_*; do
  [[ -d "$d" ]] || continue
  rm -rf "$d"
done

# Remove old root-level FASTA leftovers from previous pipeline versions.
find "$CURRENT_ITER_DIR" -maxdepth 1 -type f -name "OG*.iteration${ITER}.fasta.gz" -delete
find "$CURRENT_ITER_DIR" -maxdepth 1 -type f -name "OG*.iteration${ITER}.filtered.fasta.gz" -delete

export FILTERED_DIR CHUNKS_DIR NCHUNKS ITER STAGING_DIR

python3 - <<'PY'
import os
import shutil
from pathlib import Path
import numpy as np

filtered_dir = Path(os.environ["FILTERED_DIR"])
chunks_dir = Path(os.environ["CHUNKS_DIR"])
staging_dir = Path(os.environ["STAGING_DIR"])
nchunks = int(os.environ["NCHUNKS"])
iter_n = os.environ["ITER"]

files = sorted(filtered_dir.glob(f"OG*.iteration{iter_n}.filtered.fasta.gz"))

print(f"[INFO] Filtered FASTA files found: {len(files)}")

if not files:
    raise SystemExit("[ERROR] No filtered FASTA files found")

if nchunks < 1:
    raise SystemExit("[ERROR] NCHUNKS must be >= 1")

# Create all chunk directories expected by the SLURM array.
for i in range(nchunks):
    (chunks_dir / f"chunk_{i}").mkdir(parents=True, exist_ok=True)

splits = np.array_split(files, nchunks)

moved = 0

for i, group in enumerate(splits):
    chunk_dir = chunks_dir / f"chunk_{i}"
    count = 0

    for fp in group:
        dst = chunk_dir / fp.name
        shutil.move(str(fp), str(dst))
        count += 1
        moved += 1

    print(f"[INFO] chunk_{i}: {count} files")

print(f"[INFO] Total FASTA files moved into chunks: {moved}")

if moved == 0:
    raise SystemExit("[ERROR] No FASTA files were moved into chunks")

# Remove staging once filtered FASTAs have been moved.
if staging_dir.exists():
    shutil.rmtree(staging_dir)

print("[DONE] Chunking completed")
print("[DONE] Staging directory removed")
PY

echo "[DONE] Chunk creation completed for iteration${ITER}"
