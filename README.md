# sonicHMM

**sonicHMM** is an HPC-oriented bioinformatics pipeline for iterative orthogroup expansion using profile Hidden Markov Models.

The pipeline starts from sequence-based orthogroups, builds profile HMMs from filtered orthogroup alignments, searches a large target protein database, and iteratively expands orthogroup membership through HMM-based homology detection, alignment refinement, redundancy filtering, and model rebuilding.

This repository currently represents a **research pipeline** and should be considered a `v0.1-alpha` implementation.

---

## Table of contents

* [Overview](#overview)
* [Main idea](#main-idea)
* [Pipeline architecture](#pipeline-architecture)
* [Repository structure](#repository-structure)
* [Dependencies](#dependencies)
* [Conda environment](#conda-environment)
* [Configuration](#configuration)
* [Input data](#input-data)
* [Running the initial pipeline](#running-the-initial-pipeline)
* [Running iterative expansion](#running-iterative-expansion)
* [Output files](#output-files)
* [Cumulative mapping logic](#cumulative-mapping-logic)
* [Iteration-specific input logic](#iteration-specific-input-logic)
* [Directory structure after each iteration](#directory-structure-after-each-iteration)
* [Step-by-step script description](#step-by-step-script-description)
* [Notes on hhfilter](#notes-on-hhfilter)
* [Quality control](#quality-control)
* [Cleaning failed runs](#cleaning-failed-runs)
* [Troubleshooting](#troubleshooting)
* [Files that should not be committed](#files-that-should-not-be-committed)
* [Current limitations](#current-limitations)
* [Future improvements](#future-improvements)
* [Status](#status)
* [Citation](#citation)
* [License](#license)

---

## Overview

`sonicHMM` is designed to perform iterative expansion of orthogroups using profile Hidden Markov Models.

The workflow is divided into two main phases:

1. **Initial HMM assignment pipeline**

   * Extracts orthogroup FASTA files.
   * Filters orthogroup sequences.
   * Splits orthogroups into chunks.
   * Builds multiple sequence alignments.
   * Builds initial HMM profiles.
   * Searches a target protein database.
   * Produces the initial `OG2genes` mapping.

2. **Iterative HMM expansion pipeline**

   * Uses newly discovered sequences from the previous round.
   * Extracts those sequences from the target database.
   * Filters and chunks them.
   * Trims candidate sequences against previous HMMs.
   * Aligns trimmed sequences onto previous orthogroup alignments.
   * Applies `hhfilter` to control redundancy.
   * Builds updated HMMs.
   * Searches the target database again.
   * Produces:

     * current-iteration HMM hits;
     * current-iteration new-only mappings;
     * cumulative orthogroup-to-sequence mappings.

The pipeline is written mainly in Bash and Python and is intended for execution on an HPC cluster using SLURM.

---

## Main idea

The core idea is to expand orthogroups iteratively while preserving a controlled HMM-based model of each orthogroup.

At each iteration, the pipeline uses:

* the **new sequences discovered in the previous iteration** as FASTA input;
* the **HMMs produced by the previous iteration** as search/trimming models;
* the **filtered alignments produced by the previous iteration** as the alignment base;
* the **cumulative mapping from the previous iteration** as the list of already discovered targets.

This prevents already known target sequences from being reintroduced and allows the pipeline to progressively update orthogroup HMM profiles.

The workflow is especially useful when starting from a conservative set of sequence-based orthogroups and progressively searching for additional homologous sequences in a larger target protein database.

---

## Pipeline architecture

The workflow can be summarized as:

```text
Initial orthogroups
        ↓
Orthogroup FASTA extraction
        ↓
Sequence filtering
        ↓
Multiple sequence alignment
        ↓
Initial HMM construction
        ↓
HMM search against target protein database
        ↓
Initial OG2genes mapping
        ↓
Iterative expansion
        ↓
New sequence extraction
        ↓
Trimming against previous HMMs
        ↓
Alignment onto previous orthogroup profiles
        ↓
Redundancy filtering
        ↓
Updated HMM construction
        ↓
New HMM search
        ↓
Updated cumulative OG2genes mapping
```

---

## Repository structure

Expected repository layout:

```text
sonicHMM/
├── README.md
├── environment.yml
├── run_pipeline.sh
├── run_iteration.sh
├── config/
│   └── pipeline.conf
└── scripts/
    ├── 1fastas.sh
    ├── 2filter.sh
    ├── 3chunks.sh
    ├── 4clustalo.sh
    ├── 5hmmbuild.sh
    ├── 6hmmsearch.sh
    ├── 7parsing.sh
    ├── iter_common.sh
    ├── iter_00_filter_seed_species.sh
    ├── iter_01_fastas.sh
    ├── iter_02_filter.sh
    ├── iter_03_chunks.sh
    ├── iter_04_trim.sh
    ├── iter_05_hmmalign.sh
    ├── iter_06_hhfilter.sh
    ├── iter_07_hmmbuild.sh
    ├── iter_08_hmmsearch.sh
    ├── iter_09_parse_tblout.sh
    └── iter_10_newseq.sh
```

Large databases, complete run outputs, logs, HMM files, alignments, FASTA files, and HMMER search outputs should not be committed to the repository.

---

## Dependencies

The pipeline is designed for a Linux HPC environment using SLURM.

Main required tools:

* Bash
* SLURM
* Python 3
* Biopython
* NumPy
* pandas
* HMMER
* HH-suite
* seqkit
* Clustal Omega
* GNU parallel
* gzip
* standard GNU command-line utilities

Additional optional or useful tools:

* BLAST+
* DIAMOND
* MMseqs2
* MCL
* TaxonKit
* SonicParanoid

The exact requirements may depend on which parts of the workflow are executed.

---

## Conda environment

A minimal Conda environment is provided in:

```text
environment.yml
```

Create the environment with:

```bash
conda env create -f environment.yml
conda activate sonic_env
```

The provided `environment.yml` is intended to be portable and minimal. It does not reproduce an exact HPC-specific package lock. Package builds may differ across systems.

A typical minimal environment contains:

```yaml
name: sonic_env

channels:
  - conda-forge
  - bioconda
  - defaults

dependencies:
  - python=3.10
  - biopython
  - numpy
  - pandas
  - seqkit
  - clustalo
  - hmmer=3.4
  - hhsuite=3.3.0
  - blast
  - diamond
  - mmseqs2
  - mcl
  - sonicparanoid
  - taxonkit
  - parallel
  - wget
  - aria2
  - pip
  - pip:
      - networkx
```

On some HPC systems, Conda activation may require a site-specific path, for example:

```bash
source /path/to/miniconda3/etc/profile.d/conda.sh
conda activate sonic_env
```

If the scripts contain a hard-coded Conda activation path, users should adapt it to their system.

---

## Configuration

The pipeline uses a Bash configuration file:

```text
config/pipeline.conf
```

Before running the pipeline, edit this file according to your local or HPC setup:

```bash
nano config/pipeline.conf
```

The repository provides a generic `config/pipeline.conf` file with example paths. Users should replace these paths with their own working directories, input proteome directory, orthogroup table, and target protein database.

Example configuration:

```bash
# === BASE PATHS ===

# Main working directory for this sonicHMM run.
BASE_DIR="/path/to/sonicHMM_run"

# Directory containing input proteome FASTA files.
PROTEOMES_DIR="/path/to/proteomes"

# Orthogroup table produced by the upstream orthology workflow.
ORTHOLOG_GROUPS_TSV="${BASE_DIR}/ortholog_groups.tsv"

# Target protein database searched by HMM profiles.
TARGET_DB="/path/to/target_database.fa"


# === OUTPUT ROOTS ===

# Directory for final and intermediate mapping outputs.
RESULTS_DIR="${BASE_DIR}/results"

# Directory for SLURM stdout/stderr logs.
LOG_DIR="${BASE_DIR}/logs"


# === INITIAL PIPELINE / ITERATION 0 ===

# Directory for raw orthogroup FASTA files.
ORTHOGROUP_FASTAS_DIR="${BASE_DIR}/orthogroup_fastas"

# Directory for filtered orthogroup FASTA files.
FILTERED_FASTAS_DIR="${BASE_DIR}/orthogroup_fastas_filtered"

# Directory containing the initial HMM pipeline output.
IT0_DIR="${BASE_DIR}/iteration0"


# === ITERATIVE PIPELINE ROOT ===

# Root directory where iteration1, iteration2, ... will be created.
ITER_ROOT="${BASE_DIR}"


# === GENERAL PARAMETERS ===

# Number of chunks used for SLURM array jobs.
NCHUNKS=1

# Chunk directory used by the initial pipeline.
# Iterative chunks are created automatically under:
#   iterationN/chunks/chunk_*
CHUNKS_DIR="${BASE_DIR}/iteration0"

# Maximum sequence length retained during filtering.
MAX_SEQ_LEN=5000

# Threads used by Clustal Omega during the initial alignment step.
CLUSTALO_THREADS=4

# Number of parallel hmmsearch jobs per chunk.
HMMSEARCH_JOBS=10

# Number of CPU threads assigned to each hmmsearch process.
HMMSEARCH_CPU=3

# E-value threshold used when parsing HMMER results.
EVALUE_THRESHOLD="1e-5"


# === HHFILTER PARAMETERS ===

# Maximum pairwise sequence identity retained by hhfilter.
HHFILTER_ID=75

# Minimum coverage threshold used by hhfilter.
HHFILTER_COV=25


# === SLURM MAIL OPTIONS ===

# Email address for SLURM notifications.
MAIL_USER="your.email@example.com"

# SLURM mail notification types.
MAIL_TYPE="BEGIN,END,FAIL"


# === SOFTWARE ENVIRONMENT ===

# Conda environment containing the required tools.
CONDA_ENV="sonic_env"
```

The committed `config/pipeline.conf` should contain only generic paths and placeholder values. Do not commit personal HPC paths, private database paths, or personal email addresses.

---

## Input data

The main required inputs are:

### 1. Orthogroup table

```text
ortholog_groups.tsv
```

This file should contain orthogroup definitions produced by an upstream orthology inference workflow.

The exact expected format depends on the implementation of the FASTA extraction script.

---

### 2. Proteome directory

```text
PROTEOMES_DIR="/path/to/proteomes"
```

This directory contains the input proteome FASTA files used to extract initial orthogroup FASTAs.

---

### 3. Target database

```text
TARGET_DB="/path/to/target_database.fa"
```

This is the protein database searched by HMM profiles.

Sequence identifiers in this FASTA file must match the identifiers used in the `OG2genes` mapping files.

---

## Running the initial pipeline

The initial pipeline is launched with:

```bash
sbatch run_pipeline.sh
```

This executes the initial-stage scripts:

```text
scripts/1fastas.sh
scripts/2filter.sh
scripts/3chunks.sh
scripts/4clustalo.sh
scripts/5hmmbuild.sh
scripts/6hmmsearch.sh
scripts/7parsing.sh
```

Expected main output:

```text
results/sonicHMM_OG2genes.tab.gz
```

This file is the initial complete mapping between orthogroups and target database sequences.

Format:

```text
OG_ID    target_sequence_id
```

Example:

```text
OG9442    9606_0:000507
```

---

## Running iterative expansion

### First iteration

To run the first iterative round:

```bash
sbatch run_iteration.sh 1
```

During `ITER=1`, the pipeline generates:

```text
results/OG2genes_iteration0_new_only.tab.gz
```

using:

```text
scripts/iter_00_filter_seed_species.sh
```

This file is then used by `iter_01_fastas.sh` to extract candidate sequences for the first iterative round.

Expected key outputs after `ITER=1`:

```text
results/sonicHMM_OG2genes_iteration1_hits.tab.gz
results/OG2genes_iteration1_new_only.tab.gz
results/sonicHMM_OG2genes_iteration1.tab.gz
```

---

### Second and later iterations

To run iteration 2:

```bash
sbatch run_iteration.sh 2
```

To run iteration 3:

```bash
sbatch run_iteration.sh 3
```

For `ITER=N`, the pipeline expects the following files from the previous iteration:

```text
results/OG2genes_iterationN-1_new_only.tab.gz
results/sonicHMM_OG2genes_iterationN-1.tab.gz
iterationN-1/chunks/chunk_*/hmms/OGxxxx.iterationN-1.hmm
iterationN-1/chunks/chunk_*/OGxxxx.iterationN-1.hhf.aln
```

---

## Output files

The key outputs are stored in:

```text
results/
```

---

### Initial mapping

```text
results/sonicHMM_OG2genes.tab.gz
```

Initial complete mapping produced by the initial HMM assignment pipeline.

Format:

```text
OG_ID    target_sequence_id
```

---

### Iteration 0 new-only mapping

```text
results/OG2genes_iteration0_new_only.tab.gz
```

Input mapping for `ITER=1`.

This file is produced by removing target sequences belonging to the original seed species from the initial mapping.

Format:

```text
OG_ID    target_sequence_id
```

---

### Current-iteration hits

```text
results/sonicHMM_OG2genes_iterationN_hits.tab.gz
```

Raw best target assignments from the HMM search of iteration `N`.

This file is not cumulative.

Format:

```text
OG_ID    target_sequence_id    evalue    score
```

---

### Current-iteration new-only mapping

```text
results/OG2genes_iterationN_new_only.tab.gz
```

Targets discovered in iteration `N` that were not already present in the previous cumulative mapping.

This file is used as input for FASTA extraction in iteration `N+1`.

Format:

```text
OG_ID    target_sequence_id
```

---

### Current cumulative mapping

```text
results/sonicHMM_OG2genes_iterationN.tab.gz
```

Complete cumulative mapping after iteration `N`.

This file is generated as:

```text
previous cumulative mapping + current new-only mapping
```

Format:

```text
OG_ID    target_sequence_id
```

---

## Cumulative mapping logic

The cumulative mapping is generated by:

```text
scripts/iter_10_newseq.sh
```

For each iteration:

```text
CURRENT_NEW_ONLY =
    CURRENT_ITER_HITS - PREV_OG2GENES

CURRENT_OG2GENES =
    PREV_OG2GENES + CURRENT_NEW_ONLY
```

Therefore:

```text
sonicHMM_OG2genes_iteration1.tab.gz
=
sonicHMM_OG2genes.tab.gz
+
OG2genes_iteration1_new_only.tab.gz
```

and:

```text
sonicHMM_OG2genes_iteration2.tab.gz
=
sonicHMM_OG2genes_iteration1.tab.gz
+
OG2genes_iteration2_new_only.tab.gz
```

The cumulative mapping is used as:

* the complete orthogroup-to-sequence output after each iteration;
* the list of already discovered targets for the next `new_only` computation.

The cumulative mapping is **not** used as FASTA input for the next iteration. FASTA extraction uses only the previous iteration's `new_only` mapping.

In short:

```text
hits       → raw current-iteration assignments
new_only   → input for the next iteration
cumulative → complete output and already-seen target list
```

---

## Iteration-specific input logic

### ITER=1

For the first iterative round, previous HMMs and alignments come from the initial pipeline:

```text
Previous HMMs:
iteration0/chunk_*/hmms/OGxxxx.filtered.hmm

Previous alignments:
iteration0/chunk_*/OGxxxx.filtered.aln

Input FASTA mapping:
results/OG2genes_iteration0_new_only.tab.gz

Previous cumulative mapping:
results/sonicHMM_OG2genes.tab.gz
```

---

### ITER>1

From `ITER=2` onward, the pipeline uses the previous iterative round:

```text
Previous HMMs:
iterationN-1/chunks/chunk_*/hmms/OGxxxx.iterationN-1.hmm

Previous alignments:
iterationN-1/chunks/chunk_*/OGxxxx.iterationN-1.hhf.aln

Input FASTA mapping:
results/OG2genes_iterationN-1_new_only.tab.gz

Previous cumulative mapping:
results/sonicHMM_OG2genes_iterationN-1.tab.gz
```

This is a key feature of the workflow: from iteration 2 onward, the active alignment base is the `hhfilter`-filtered alignment produced by the previous iteration, not the original seed alignment.

---

## Directory structure after each iteration

After a successful iterative round, each `iterationN/` directory should look like:

```text
iterationN/
└── chunks/
    ├── chunk_0/
    │   ├── OGxxxx.iterationN.filtered.fasta.gz
    │   ├── OGxxxx.iterationN.trimmed.fasta.gz
    │   ├── OGxxxx.iterationN.aln
    │   ├── OGxxxx.iterationN.hhf.aln
    │   ├── OGxxxx.res.tab
    │   └── hmms/
    │       └── OGxxxx.iterationN.hmm
    └── chunk_1/
        └── ...
```

The root of `iterationN/` should remain clean.

The following files or directories should not remain in the root of `iterationN/`:

```text
iterationN/OG*.fasta.gz
iterationN/OG*.filtered.fasta.gz
iterationN/hmms/
```

Temporary staging directories may exist during execution but should be removed after chunking.

---

## Step-by-step script description

### Initial pipeline

| Step | Script          | Purpose                                                 |
| ---- | --------------- | ------------------------------------------------------- |
| 1    | `1fastas.sh`    | Extract orthogroup FASTA files from proteomes           |
| 2    | `2filter.sh`    | Filter sequences and remove problematic entries         |
| 3    | `3chunks.sh`    | Split orthogroups into chunk directories                |
| 4    | `4clustalo.sh`  | Build multiple sequence alignments                      |
| 5    | `5hmmbuild.sh`  | Build HMM profiles from alignments                      |
| 6    | `6hmmsearch.sh` | Search the target database with HMMs                    |
| 7    | `7parsing.sh`   | Parse HMMER results into the initial `OG2genes` mapping |

---

### Iterative pipeline

| Step | Script                           | Purpose                                                         |
| ---- | -------------------------------- | --------------------------------------------------------------- |
| 0    | `iter_00_filter_seed_species.sh` | Generate `OG2genes_iteration0_new_only.tab.gz` for `ITER=1`     |
| 1    | `iter_01_fastas.sh`              | Extract FASTA sequences using the previous `new_only` mapping   |
| 2    | `iter_02_filter.sh`              | Filter sequences by length and species redundancy               |
| 3    | `iter_03_chunks.sh`              | Move filtered FASTA files into chunk directories                |
| 4    | `iter_04_trim.sh`                | Trim candidate sequences against previous HMMs                  |
| 5    | `iter_05_hmmalign.sh`            | Align trimmed sequences onto the previous alignment             |
| 6    | `iter_06_hhfilter.sh`            | Filter redundancy with HH-suite while preserving seed sequences |
| 7    | `iter_07_hmmbuild.sh`            | Build updated HMMs                                              |
| 8    | `iter_08_hmmsearch.sh`           | Search the target database with updated HMMs                    |
| 9    | `iter_09_parse_tblout.sh`        | Parse current-iteration HMM search hits                         |
| 10   | `iter_10_newseq.sh`              | Generate current `new_only` and cumulative mappings             |

---

## Notes on hhfilter

The `hhfilter` step is controlled by:

```bash
HHFILTER_ID=75
HHFILTER_COV=25
```

General interpretation:

| Parameter      | Lower value                              | Higher value                                   |
| -------------- | ---------------------------------------- | ---------------------------------------------- |
| `HHFILTER_ID`  | more stringent redundancy reduction      | more permissive retention of similar sequences |
| `HHFILTER_COV` | more permissive toward partial sequences | more stringent coverage filtering              |

In the current implementation:

* seed sequences are preserved;
* new sequences are retained only if they pass the filtering step;
* this limits uncontrolled expansion of HMM profiles.

A more permissive setting could be:

```bash
HHFILTER_ID=90
HHFILTER_COV=25
```

This may retain more new sequences but may also increase redundancy.

---

## Quality control

After running an iteration, perform technical QC.

Example for `ITER=2`:

```bash
ITER=2

find iteration${ITER}/chunks -name "OG*.iteration${ITER}.filtered.fasta.gz" | wc -l
find iteration${ITER}/chunks -name "OG*.iteration${ITER}.trimmed.fasta.gz" | wc -l
find iteration${ITER}/chunks -name "OG*.iteration${ITER}.aln" | wc -l
find iteration${ITER}/chunks -name "OG*.iteration${ITER}.hhf.aln" | wc -l
find iteration${ITER}/chunks -name "OG*.iteration${ITER}.hmm" | wc -l
find iteration${ITER}/chunks -name "*.res.tab" | wc -l
```

Expected pattern:

```text
filtered >= trimmed >= aln >= hhf ≈ hmm ≈ res.tab
```

If all counts are equal, the iteration is technically consistent.

If `filtered` is greater than `trimmed`, some orthogroups did not produce valid trimming results. This may be acceptable but should be inspected.

---

## Checking result files

Check that result files exist:

```bash
ls -lh results/sonicHMM_OG2genes.tab.gz
ls -lh results/OG2genes_iteration0_new_only.tab.gz

ls -lh results/sonicHMM_OG2genes_iteration1_hits.tab.gz
ls -lh results/OG2genes_iteration1_new_only.tab.gz
ls -lh results/sonicHMM_OG2genes_iteration1.tab.gz

ls -lh results/sonicHMM_OG2genes_iteration2_hits.tab.gz
ls -lh results/OG2genes_iteration2_new_only.tab.gz
ls -lh results/sonicHMM_OG2genes_iteration2.tab.gz
```

Check gzip integrity:

```bash
gzip -t results/sonicHMM_OG2genes.tab.gz
gzip -t results/OG2genes_iteration0_new_only.tab.gz
gzip -t results/sonicHMM_OG2genes_iteration1_hits.tab.gz
gzip -t results/OG2genes_iteration1_new_only.tab.gz
gzip -t results/sonicHMM_OG2genes_iteration1.tab.gz
gzip -t results/sonicHMM_OG2genes_iteration2_hits.tab.gz
gzip -t results/OG2genes_iteration2_new_only.tab.gz
gzip -t results/sonicHMM_OG2genes_iteration2.tab.gz
```

No output means no gzip error was detected.

---

## Checking cumulative consistency

For `ITER=1`:

```bash
BASE=$(zcat results/sonicHMM_OG2genes.tab.gz | wc -l)
I1NEW=$(zcat results/OG2genes_iteration1_new_only.tab.gz | wc -l)
I1CUM=$(zcat results/sonicHMM_OG2genes_iteration1.tab.gz | wc -l)

echo "Expected iter1 cumulative: $((BASE + I1NEW))"
echo "Observed iter1 cumulative: $I1CUM"
```

For `ITER=2`:

```bash
I1CUM=$(zcat results/sonicHMM_OG2genes_iteration1.tab.gz | wc -l)
I2NEW=$(zcat results/OG2genes_iteration2_new_only.tab.gz | wc -l)
I2CUM=$(zcat results/sonicHMM_OG2genes_iteration2.tab.gz | wc -l)

echo "Expected iter2 cumulative: $((I1CUM + I2NEW))"
echo "Observed iter2 cumulative: $I2CUM"
```

The values should match unless duplicate target IDs were deduplicated.

---

## Checking that new-only is truly new

For `ITER=1`:

```bash
zcat results/sonicHMM_OG2genes.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort -u > /tmp/base.targets

zcat results/OG2genes_iteration1_new_only.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort -u > /tmp/i1new.targets

comm -12 /tmp/base.targets /tmp/i1new.targets | wc -l
```

Expected output:

```text
0
```

For `ITER=2`:

```bash
zcat results/sonicHMM_OG2genes_iteration1.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort -u > /tmp/i1cum.targets

zcat results/OG2genes_iteration2_new_only.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort -u > /tmp/i2new.targets

comm -12 /tmp/i1cum.targets /tmp/i2new.targets | wc -l
```

Expected output:

```text
0
```

---

## Checking duplicate target assignments

Each target should ideally appear only once in the cumulative mapping.

```bash
zcat results/sonicHMM_OG2genes_iteration2.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort \
  | uniq -d \
  | wc -l
```

Expected output:

```text
0
```

If duplicate target IDs are found, the same target has been assigned to more than one orthogroup.

---

## Checking previous HMM and alignment resolution

To verify that `ITER=2` uses files from `ITER=1`:

```bash
export PIPELINE_CONFIG=config/pipeline.conf
export ITER=2
source scripts/iter_common.sh

echo "$PREV_OG2GENES"
echo "$PREV_FASTA_MAPPING"

get_prev_hmm OG9442
get_prev_aln OG9442
```

Expected output should point to:

```text
results/sonicHMM_OG2genes_iteration1.tab.gz
results/OG2genes_iteration1_new_only.tab.gz
iteration1/chunks/chunk_*/hmms/OG9442.iteration1.hmm
iteration1/chunks/chunk_*/OG9442.iteration1.hhf.aln
```

If `get_prev_aln` points to `iteration0` during `ITER=2`, the iterative alignment logic is not working as intended.

---

## Cleaning failed runs

To remove a failed iteration:

```bash
rm -rf iteration1
rm -f results/sonicHMM_OG2genes_iteration1*
rm -f results/OG2genes_iteration1_new_only.tab.gz
```

To remove temporary or obsolete files:

```bash
find iteration* -type d -name "tmp_*" -exec rm -rf {} +
find iteration* -name "*.trim.status" -delete
find iteration* -name "*.hmmsearch.err" -delete
find iteration* -name "*.hmmsearch.err.hmmstat" -delete
find iteration* -name "*.stderr" -delete
```

To check for root-level spurious files:

```bash
find iteration* -maxdepth 1 -type f -name "OG*.fasta.gz"
find iteration* -maxdepth 1 -type f -name "OG*.filtered.fasta.gz"
find iteration* -maxdepth 1 -type d -name "hmms"
```

Ideally, these commands should print nothing.

---

## Troubleshooting

### No trimmed FASTA files were produced

Possible causes:

* previous HMMs were not found;
* input FASTA files were empty or corrupted;
* `hmmsearch` failed;
* sequence IDs did not match the expected format.

Check:

```bash
find iterationN/chunks -name "OG*.iterationN.filtered.fasta.gz" | wc -l
find iterationN/chunks -name "OG*.iterationN.trimmed.fasta.gz" | wc -l
```

Also inspect SLURM logs:

```bash
ls logs/iter04_trim_*.out
ls logs/iter04_trim_*.err
```

---

### No hhfilter alignments were produced

Possible causes:

* no `.aln` files were produced by `hmmalign`;
* previous seed alignments were missing;
* `hhfilter` failed;
* alignment formatting was invalid.

Check:

```bash
find iterationN/chunks -name "OG*.iterationN.aln" | wc -l
find iterationN/chunks -name "OG*.iterationN.hhf.aln" | wc -l
```

---

### ITER=2 still uses iteration0 alignments

This indicates a problem in `scripts/iter_common.sh`.

For `ITER>1`, `get_prev_aln` should search for:

```text
iterationN-1/chunks/chunk_*/OGxxxx.iterationN-1.hhf.aln
```

not:

```text
iteration0/chunk_*/OGxxxx.filtered.aln
```

---

### Cumulative mapping does not match expected counts

Check whether duplicate target IDs were removed:

```bash
zcat results/sonicHMM_OG2genes_iterationN.tab.gz \
  | awk -F'\t' '{print $2}' \
  | sort \
  | uniq -d \
  | wc -l
```

If duplicates exist in the previous cumulative file, the new cumulative output may contain fewer rows than a simple line-count sum.

---

## Files that should not be committed

Do not commit:

* large target databases;
* full proteome directories;
* complete iteration outputs;
* HMM files from full runs;
* large alignments;
* `.res.tab` search outputs;
* SLURM logs;
* personal HPC-specific configuration values;
* absolute personal paths.

Recommended `.gitignore`:

```gitignore
# Logs
logs/
*.out
*.err
*.log

# Results and iteration outputs
results/
iteration*/
orthogroup_fastas/
orthogroup_fastas_filtered/

# Large bioinformatics files
*.gz
*.hmm
*.aln
*.res.tab
*.domtblout
*.tblout
*.fa
*.faa
*.fasta

# Temporary files
tmp_*
*.tmp
*.stderr

# Python
__pycache__/
*.pyc

# Conda lock/export files
environment.full-linux-lock.yml

# System files
.DS_Store
```

Since this repository intentionally includes a generic `config/pipeline.conf`, this file should not be ignored. However, users should avoid committing modified versions containing personal or private paths.

---

## Current limitations

This pipeline is currently a research-oriented Bash/SLURM workflow.

Current limitations include:

* no formal workflow manager such as Snakemake or Nextflow;
* HPC-specific assumptions;
* external dependencies are not containerized;
* no minimal test dataset is currently provided;
* no formal benchmark is included;
* limited restart logic;
* no automatic per-iteration summary report yet.

---

## Future improvements

Recommended future improvements include:

* minimal test dataset;
* automatic per-iteration QC report;
* `SUCCESS` marker for completed iterations;
* stronger restart logic;
* Snakemake or Nextflow implementation;
* containerized environment;
* formal benchmarking against curated orthogroups;
* detection of over-expanded orthogroups;
* taxonomic distribution summaries;
* optional reporting of reassigned targets.

---

## Suggested reporting metrics

For each iteration, useful metrics include:

```text
number of filtered FASTA files
number of trimmed FASTA files
number of alignments
number of hhfilter alignments
number of HMMs built
number of HMM search result files
number of current-iteration hits
number of new-only target sequences
number of cumulative target sequences
number of OGs with new sequences
top expanded OGs
```

Example:

```bash
zcat results/OG2genes_iteration2_new_only.tab.gz \
  | cut -f1 \
  | sort \
  | uniq -c \
  | sort -nr \
  | head -30
```

This helps detect orthogroups that may be expanding excessively.

---

## Status

Current status:

```text
v0.1-alpha
```

The pipeline is suitable for controlled research use, internal analyses, and thesis-related work.

It should not yet be considered a fully production-ready public bioinformatics tool.

---

## Citation

If used in academic work, cite this repository and describe the method as an iterative HMM-based orthogroup expansion workflow.

Suggested description:

```text
We developed an iterative HMM-based workflow for orthogroup expansion. Initial orthogroup alignments were used to build profile HMMs, which were searched against a large target protein database. Newly detected sequences were iteratively trimmed, aligned, filtered for redundancy, and used to rebuild updated HMM profiles. Cumulative orthogroup-to-sequence mappings were generated after each iteration.
```

---

## License

A license should be added before public release.

Recommended options:

* MIT License, for permissive reuse;
* GPLv3, if derivative works should remain open source;
* Apache 2.0, for permissive reuse with explicit patent terms.

For academic code, MIT is often a simple and practical default.

