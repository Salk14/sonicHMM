#!/bin/bash --login
#SBATCH --job-name=iter06_hhfilter
#SBATCH --partition=cpu
#SBATCH --qos=cpu
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
#SBATCH --mem=12G
#SBATCH --output=logs/iter06_hhfilter_%A_%a.out
#SBATCH --error=logs/iter06_hhfilter_%A_%a.err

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

module load hh-suite 2>/dev/null || true

CHUNK_DIR="${CHUNKS_DIR}/chunk_${SLURM_ARRAY_TASK_ID}"

if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[ERROR] Chunk directory non trovata: $CHUNK_DIR" >&2
  exit 1
fi

input_alns=( "${CHUNK_DIR}"/OG*.iteration${ITER}.aln )

if (( ${#input_alns[@]} == 0 )); then
  echo "[ERROR] No iteration alignments found in $CHUNK_DIR" >&2
  echo "[ERROR] iter_05_hmmalign.sh probably produced no output." >&2
  exit 1
fi

TMPDIR="${CHUNK_DIR}/tmp_hhfilter_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

ID="${HHFILTER_ID:-75}"
COV="${HHFILTER_COV:-25}"

ts(){ date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] [INFO] $*"; }
warn(){ echo "[$(ts)] [WARN] $*" >&2; }

sanitize_and_pad () {
  local inp="$1"
  local outp="$2"

  python3 - "$inp" "$outp" <<'PY'
import sys

inp, outp = sys.argv[1], sys.argv[2]

def parse_fasta(p):
    h = None
    s = []

    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(s)
                h = line.rstrip("\r\n")[1:]
                s = []
            else:
                s.append(line.rstrip("\r\n"))

        if h is not None:
            yield h, "".join(s)

recs = list(parse_fasta(inp))

if not recs:
    open(outp, "w").close()
    raise SystemExit(0)

clean = []
bad = 0

for h, seq in recs:
    seq = seq.replace(".", "-").upper()
    out = []

    for c in seq:
        if c == "-" or ("A" <= c <= "Z"):
            out.append(c)
        else:
            out.append("-")
            bad += 1

    clean.append((h, "".join(out)))

maxlen = max(len(s) for _, s in clean)

with open(outp, "w") as o:
    for h, s in clean:
        if len(s) < maxlen:
            s = s + ("-" * (maxlen - len(s)))
        elif len(s) > maxlen:
            s = s[:maxlen]
        o.write(f">{h}\n{s}\n")

print(f"PYLOG sanitize nseq={len(clean)} alen={maxlen} replaced_nonAZdash={bad}")
PY
}

log "==== JOB START ===="
log "ITER=$ITER"
log "CHUNK_DIR=$CHUNK_DIR"
log "Input alignments: ${#input_alns[@]}"
log "Params: ID=$ID COV=$COV"
log "TMPDIR=$TMPDIR"
log "HOST=$(hostname)"

n_total=0
n_ok=0
n_skip=0
n_copy=0

for aln in "${input_alns[@]}"; do
  [[ -f "$aln" ]] || continue
  ((n_total+=1))

  og="$(basename "$aln" .iteration${ITER}.aln)"
  seed_aln="$(get_prev_aln "$og" || true)"
  out="${CHUNK_DIR}/${og}.iteration${ITER}.hhf.aln"

  tmp_new="${TMPDIR}/${og}.new.aln"
  tmp_all="${TMPDIR}/${og}.all.aln"
  tmp_all_san="${TMPDIR}/${og}.all.san.aln"
  tmp_a2m="${TMPDIR}/${og}.all.a2m"
  tmp_filt_a2m="${TMPDIR}/${og}.all.filt.a2m"
  tmp_keep_ids="${TMPDIR}/${og}.keep.ids"
  tmp_err="${TMPDIR}/${og}.stderr"

  rm -f "$out" "$tmp_new" "$tmp_all" "$tmp_all_san" "$tmp_a2m" "$tmp_filt_a2m" "$tmp_keep_ids" "$tmp_err"

  log "---- OG=$og"

  if [[ -z "$seed_aln" || ! -f "$seed_aln" ]]; then
    warn "Missing seed alignment -> SKIP ($og)"
    ((n_skip+=1))
    continue
  fi

  python3 - "$seed_aln" "$aln" "$tmp_new" <<'PY'
import sys

seed_aln, inp_aln, out_new = sys.argv[1], sys.argv[2], sys.argv[3]

def clean_id(h):
    return h.split()[0].split("/")[0]

def parse_fasta(path):
    h = None
    s = []

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(s)
                h = line.rstrip("\r\n")[1:]
                s = []
            else:
                s.append(line.rstrip("\r\n"))

        if h is not None:
            yield h, "".join(s)

seed = set(clean_id(h) for h, _ in parse_fasta(seed_aln))

new_rows = []
for h, seq in parse_fasta(inp_aln):
    if clean_id(h) not in seed:
        new_rows.append((h, seq))

with open(out_new, "w") as o:
    for h, seq in new_rows:
        o.write(f">{h}\n{seq}\n")

print(f"PYLOG seed_ids={len(seed)} new_in_msa={len(new_rows)}")
PY

  if [[ ! -s "$tmp_new" ]]; then
    warn "No NEW sequences -> copy original alignment to output"
    cp "$aln" "$out"
    ((n_ok+=1))
    continue
  fi

  cat "$seed_aln" "$tmp_new" > "$tmp_all"

  sanitize_and_pad "$tmp_all" "$tmp_all_san"

  if ! reformat.pl fas a2m "$tmp_all_san" "$tmp_a2m" >/dev/null 2>"$tmp_err"; then
    warn "reformat fas->a2m failed -> COPY original"
    tail -20 "$tmp_err" || true
    cp "$aln" "$out"
    ((n_copy+=1))
    continue
  fi

  if ! hhfilter -i "$tmp_a2m" -o "$tmp_filt_a2m" -id "$ID" -cov "$COV" >/dev/null 2>"$tmp_err"; then
    warn "hhfilter failed -> COPY original"
    tail -20 "$tmp_err" || true
    cp "$aln" "$out"
    ((n_copy+=1))
    continue
  fi

  python3 - "$tmp_filt_a2m" "$tmp_keep_ids" <<'PY'
import sys

inp, outp = sys.argv[1], sys.argv[2]

def clean_id(h):
    return h.split()[0].split("/")[0]

keep = set()

with open(inp) as f:
    for line in f:
        if line.startswith(">"):
            keep.add(clean_id(line[1:].strip()))

with open(outp, "w") as o:
    for k in sorted(keep):
        o.write(k + "\n")

print(f"PYLOG keep_total_after_hhfilter={len(keep)}")
PY

  python3 - "$seed_aln" "$aln" "$tmp_keep_ids" "$out" <<'PY'
import sys

seed_aln, inp_aln, keep_ids_file, outp = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]

def clean_id(h):
    return h.split()[0].split("/")[0]

def parse_fasta(path):
    h = None
    s = []

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(s)
                h = line.rstrip("\r\n")[1:]
                s = []
            else:
                s.append(line.rstrip("\r\n"))

        if h is not None:
            yield h, "".join(s)

seed = set(clean_id(h) for h, _ in parse_fasta(seed_aln))
keep = set(l.strip() for l in open(keep_ids_file) if l.strip())

seed_rows = []
new_rows = []

for h, seq in parse_fasta(inp_aln):
    cid = clean_id(h)

    if cid in seed:
        seed_rows.append((h, seq))
    elif cid in keep:
        new_rows.append((h, seq))

with open(outp, "w") as o:
    for h, seq in seed_rows:
        o.write(f">{h}\n{seq}\n")
    for h, seq in new_rows:
        o.write(f">{h}\n{seq}\n")

print(f"PYLOG out_seed={len(seed_rows)} out_new={len(new_rows)} out_total={len(seed_rows)+len(new_rows)}")
PY

  out_n=$(grep -c '^>' "$out" 2>/dev/null || echo 0)
  log "DONE OG=$og out_nseq=$out_n"

  ((n_ok+=1))
done

n_hhf=$(find "$CHUNK_DIR" -maxdepth 1 -name "OG*.iteration${ITER}.hhf.aln" -type f -size +0c | wc -l)

log "==== SUMMARY ===="
log "Total OG scanned: $n_total"
log "OK: $n_ok"
log "Skipped missing seed alignment: $n_skip"
log "Fallback copied original alignment: $n_copy"
log "HHF output alignments: $n_hhf"

if (( n_hhf == 0 )); then
  warn "No hhfilter output alignments were produced."
  exit 1
fi

log "==== JOB END ===="
