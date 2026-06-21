#!/bin/bash --login
#SBATCH --job-name=sonicHMM_pipeline
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=./run_pipeline_%j.out
#SBATCH --error=./run_pipeline_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL

set -euo pipefail

CONFIG="${1:-config/pipeline.conf}"
if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

export PIPELINE_CONFIG="$CONFIG"

mkdir -p "$LOG_DIR" "$RESULTS_DIR"

ARRAY_RANGE="0-$((NCHUNKS - 1))"

echo "[INFO] Pipeline start"
echo "[INFO] Config: $CONFIG"
echo "[INFO] NCHUNKS: $NCHUNKS"
echo "[INFO] Array range: $ARRAY_RANGE"

echo "[INFO] Step 1: FASTA generation"
jid1=$(sbatch --wait scripts/1fastas.sh | awk '{print $4}')
echo "[INFO] Step 1 done: $jid1"

echo "[INFO] Step 2: filtering"
jid2=$(sbatch --wait scripts/2filter.sh | awk '{print $4}')
echo "[INFO] Step 2 done: $jid2"

echo "[INFO] Step 3: chunking"
jid3=$(sbatch --wait scripts/3chunks.sh | awk '{print $4}')
echo "[INFO] Step 3 done: $jid3"

echo "[INFO] Step 4: clustalo array"
jid4=$(sbatch --wait --array="$ARRAY_RANGE" scripts/4clustalo.sh | awk '{print $4}')
echo "[INFO] Step 4 done: $jid4"

echo "[INFO] Step 5: hmmbuild array"
jid5=$(sbatch --wait --array="$ARRAY_RANGE" scripts/5hmmbuild.sh | awk '{print $4}')
echo "[INFO] Step 5 done: $jid5"

echo "[INFO] Step 6: hmmsearch array"
jid6=$(sbatch --wait --array="$ARRAY_RANGE" scripts/6hmmsearch.sh | awk '{print $4}')
echo "[INFO] Step 6 done: $jid6"

echo "[INFO] Step 7: final parsing"
jid7=$(sbatch --wait scripts/7parsing.sh | awk '{print $4}')
echo "[INFO] Step 7 done: $jid7"

echo "[DONE] Pipeline completed successfully"
echo "[DONE] HMM assignment output: $RESULTS_DIR/sonicHMM_OG2genes.tab.gz"

