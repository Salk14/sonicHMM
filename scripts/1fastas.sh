#!/bin/bash --login
#SBATCH --job-name=step01_fastas
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --output=logs/step01_%j.out
#SBATCH --error=logs/step01_%j.err

set -euo pipefail

CONFIG="${PIPELINE_CONFIG:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

source /hpc/share/tools/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

mkdir -p "$ORTHOGROUP_FASTAS_DIR" "$LOG_DIR"

python3 - <<'PY'
import gzip
import os
from pathlib import Path

import pandas as pd
from Bio import SeqIO

tsv_path = Path(os.environ["ORTHOLOG_GROUPS_TSV"])
fasta_dir = Path(os.environ["PROTEOMES_DIR"])
out_dir = Path(os.environ["ORTHOGROUP_FASTAS_DIR"])
out_dir.mkdir(parents=True, exist_ok=True)

print("[INFO] Reading ortholog groups...")
df = pd.read_csv(tsv_path, sep="\t")
species_cols = df.columns[4:]

def collect(row):
    proteins = []
    for col in species_cols:
        val = row[col]
        if pd.notna(val) and val != "*":
            proteins.extend(x.strip() for x in str(val).split(",") if x.strip())
    return proteins

df["protein_names"] = df.apply(collect, axis=1)

print("[INFO] Loading sequences from proteomes...")
seq_dict = {}

for f in fasta_dir.glob("*"):
    name = f.name
    if f.suffix in [".fa", ".fasta"]:
        opener = open
        mode = "rt"
    elif name.endswith((".fa.gz", ".fasta.gz")):
        opener = gzip.open
        mode = "rt"
    else:
        continue

    try:
        with opener(f, mode) as handle:
            for rec in SeqIO.parse(handle, "fasta"):
                seq_dict[rec.id] = rec
    except Exception as e:
        print(f"[WARN] Could not read {f}: {e}")

print(f"[INFO] Loaded {len(seq_dict)} sequences")

missing = 0

for _, row in df.iterrows():
    og = str(row["group_id"])
    out_name = og if og.startswith("OG") else f"OG{og}"
    out_fasta = out_dir / f"{out_name}.fasta"

    with open(out_fasta, "w") as handle:
        for prot in row["protein_names"]:
            rec = seq_dict.get(prot)
            if rec is not None:
                SeqIO.write(rec, handle, "fasta")
            else:
                missing += 1
                print(f"[WARN] Missing protein: {prot}")

print(f"[DONE] Created {len(df)} FASTA files in {out_dir}")
print(f"[INFO] Total missing proteins: {missing}")
PY
