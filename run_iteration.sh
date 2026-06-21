#!/bin/bash --login
#SBATCH --job-name=sonicHMM_pipeline
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=./run_pipeline_%j.out
#SBATCH --error=./run_pipeline_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL#!/bin/bash --login
set -euo pipefail

CONFIG="${1:-config/pipeline.conf}"
ITER="${2:-}"

if [[ ! -f "$CONFIG" ]]; then
  echo "[ERROR] Config non trovato: $CONFIG" >&2
  exit 1
fi

if [[ -z "$ITER" ]]; then
  echo "[ERROR] Uso: bash run_iteration.sh <config> <iter>" >&2
  exit 1
fi

if ! [[ "$ITER" =~ ^[0-9]+$ ]]; then
  echo "[ERROR] ITER deve essere un intero >= 1" >&2
  exit 1
fi

if (( ITER < 1 )); then
  echo "[ERROR] ITER deve essere >= 1" >&2
  exit 1
fi

set -a
source "$CONFIG"
set +a

export PIPELINE_CONFIG="$CONFIG"
export ITER="$ITER"

mkdir -p "$LOG_DIR" "$RESULTS_DIR"

ARRAY_RANGE="0-$((NCHUNKS - 1))"

echo "[INFO] Iteration pipeline start"
echo "[INFO] Config: $CONFIG"
echo "[INFO] ITER: $ITER"
echo "[INFO] NCHUNKS: $NCHUNKS"
echo "[INFO] Array range: $ARRAY_RANGE"

# =========================================================
# Step 0: prepare iteration 1 mapping
# =========================================================
if (( ITER == 1 )); then
  echo "[INFO] Step 0: filter seed species from iteration0 mapping"
  jid0=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_00_filter_seed_species.sh | awk '{print $4}')
  echo "[INFO] Step 0 done: $jid0"
else
  echo "[INFO] Step 0: skipped for ITER=$ITER"
fi

echo "[INFO] Step 1: FASTA generation"
jid1=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_01_fastas.sh | awk '{print $4}')
echo "[INFO] Step 1 done: $jid1"

echo "[INFO] Step 2: filtering"
jid2=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_02_filter.sh | awk '{print $4}')
echo "[INFO] Step 2 done: $jid2"

echo "[INFO] Step 3: chunking"
jid3=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_03_chunks.sh | awk '{print $4}')
echo "[INFO] Step 3 done: $jid3"

echo "[INFO] Step 4: trimming array"
jid4=$(sbatch --wait --array="$ARRAY_RANGE" --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_04_trim.sh | awk '{print $4}')
echo "[INFO] Step 4 done: $jid4"

echo "[INFO] Step 5: hmmalign array"
jid5=$(sbatch --wait --array="$ARRAY_RANGE" --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_05_hmmalign.sh | awk '{print $4}')
echo "[INFO] Step 5 done: $jid5"

echo "[INFO] Step 6: hhfilter array"
jid6=$(sbatch --wait --array="$ARRAY_RANGE" --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_06_hhfilter.sh | awk '{print $4}')
echo "[INFO] Step 6 done: $jid6"

echo "[INFO] Step 7: hmmbuild array"
jid7=$(sbatch --wait --array="$ARRAY_RANGE" --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_07_hmmbuild.sh | awk '{print $4}')
echo "[INFO] Step 7 done: $jid7"

echo "[INFO] Step 8: hmmsearch array"
jid8=$(sbatch --wait --array="$ARRAY_RANGE" --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_08_hmmsearch.sh | awk '{print $4}')
echo "[INFO] Step 8 done: $jid8"

echo "[INFO] Step 9: parse tblout"
jid9=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_09_parse_tblout.sh | awk '{print $4}')
echo "[INFO] Step 9 done: $jid9"

echo "[INFO] Step 10: newseq"
jid10=$(sbatch --wait --export=ALL,PIPELINE_CONFIG="$PIPELINE_CONFIG",ITER="$ITER" scripts/iter_10_newseq.sh | awk '{print $4}')
echo "[INFO] Step 10 done: $jid10"

echo "[DONE] Iteration ${ITER} completata con successo"
echo "[DONE] Complete iteration mapping: $RESULTS_DIR/sonicHMM_OG2genes_iteration${ITER}.tab.gz"
echo "[DONE] New-only mapping: $RESULTS_DIR/OG2genes_iteration${ITER}_new_only.tab.gz"
