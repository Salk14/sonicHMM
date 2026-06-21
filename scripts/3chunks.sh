#!/bin/bash --login
#SBATCH --job-name=step03_chunks
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/step03_%j.out
#SBATCH --error=logs/step03_%j.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

mkdir -p "$CHUNKS_DIR" "$LOG_DIR"

python3 - <<'PY'
import glob
import os
import shutil
from pathlib import Path

import numpy as np

input_dir = Path(os.environ["FILTERED_FASTAS_DIR"])
chunks_dir = Path(os.environ["CHUNKS_DIR"])
nchunks = int(os.environ["NCHUNKS"])

if not input_dir.exists():
    raise SystemExit(f"[ERROR] Input directory non trovata: {input_dir}")

fasta_files = sorted(glob.glob(str(input_dir / "*.fa*")))

if not fasta_files:
    raise SystemExit(f"[ERROR] Nessun FASTA trovato in {input_dir}")

chunks = np.array_split(fasta_files, nchunks)

for i, chunk in enumerate(chunks):
    chunk_dir = chunks_dir / f"chunk_{i}"
    chunk_dir.mkdir(parents=True, exist_ok=True)

    # pulizia dei vecchi file fasta nel chunk
    for old in chunk_dir.glob("*.fa*"):
        old.unlink()

    for fasta in chunk:
        shutil.copy(fasta, chunk_dir)

    print(f"[INFO] Created chunk_{i} with {len(chunk)} FASTA files")

print(f"[DONE] Created {nchunks} chunks in {chunks_dir}")
PY
