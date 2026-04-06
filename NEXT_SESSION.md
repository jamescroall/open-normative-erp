# Next Session Prompt

## Task: Process All Datasets + Build Normative ERP Database

Read these specs first to understand the full context:
- `docs/specs/open-normative-erp-spec.md` — main project spec
- `docs/specs/tbi-arcparam-analysis-spec.md` — TBI results (GFP recovery d=0.91)
- `docs/specs/arcparam-condition-profiling-spec.md` — ADHD/anxiety/depression research plan
- `docs/process-log.md` — decisions, lessons learned, current status
- `.claude/plans/goofy-foraging-sunrise.md` — implementation plan

## What's Done

- `scripts/analyze_erp.py` — generalized ERP + ARCparam pipeline (tested on TBI + Nencki)
- `scripts/build_norms.py` — normative database builder (NormCells, multi-dataset merge)
- `scripts/condition_classifier.py` — generalized classifier (any groups, auto feature discovery)
- All 3 datasets downloaded to `~/Data/ERP/`

## What To Do: Run Analysis

### Step 1: Process all 3 datasets

```bash
# Nencki (42 subjects, oddball, 50 Hz line noise — Poland)
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/nencki/ \
    -o ./nencki_output --task oddball --line-freq 50 -j 4

# Isbell (127 subjects, auditory oddball, 60 Hz — US)
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/isbell/ \
    -o ./isbell_output --task auditoryoddball --line-freq 60 -j 4

# TBI session 1 (96 subjects, 60 Hz — US)
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/tbi/ \
    -o ./tbi_output --session 1 -j 4
```

Each has checkpoint/resume — safe to interrupt and restart. ~1-2 min/subject with 4 workers.

### Step 2: Run tPCA component extraction (after all subjects processed)

```bash
# Temporal PCA (Dien 2010 — academic standard)
.venv/bin/python scripts/tpca_extract.py ./nencki_output/ --all-conditions
.venv/bin/python scripts/tpca_extract.py ./isbell_output/ --all-conditions
.venv/bin/python scripts/tpca_extract.py ./tbi_output/ --all-conditions

# Spatial ICA (Kropotov 2009 — HBI method)
.venv/bin/python scripts/spatial_ica_extract.py ./nencki_output/ --all-conditions
.venv/bin/python scripts/spatial_ica_extract.py ./isbell_output/ --all-conditions
.venv/bin/python scripts/spatial_ica_extract.py ./tbi_output/ --all-conditions
```

Both decomposition methods run on the same saved evoked waveforms. tPCA decomposes time (temporal factors), spatial ICA decomposes channels (spatial sources). Running both lets us compare which gives cleaner norms.

### Step 3: Build normative database (healthy subjects only)

```bash
# Combine Nencki + Isbell healthy norms
.venv/bin/python scripts/build_norms.py \
    --input ./nencki_output/subjects \
    --input ./isbell_output/subjects \
    -o ./norms_output

# Optionally add TBI controls
.venv/bin/python scripts/build_norms.py \
    --input ./nencki_output/subjects \
    --input ./isbell_output/subjects \
    --input ./tbi_output/subjects --control-group 0 \
    -o ./norms_with_tbi_controls
```

### Step 4: Run classifier on TBI

```bash
.venv/bin/python scripts/condition_classifier.py \
    ./tbi_output/ ~/Data/ERP/tbi/ \
    -o ./tbi_classifier --skip-slope
```

### Step 5: ADHD profiling with Isbell (uses ASRS/ADHD_binary from participants.tsv)

```bash
.venv/bin/python scripts/condition_classifier.py \
    ./isbell_output/ ~/Data/ERP/isbell/ \
    -o ./isbell_adhd_classifier --group-col ADHD_binary --skip-slope
```

## After Analysis Is Complete

1. **TBI sessions 2 & 3** — download and run longitudinal analysis
2. **HBN-EEG (ds005505)** — download Release 1, get DUA for diagnoses
3. **CW integration** — add GFP recovery, gamma params, post-concussion phenotype
4. **Extract library modules** — move preprocessing/TCI/components from scripts to `open_normative_erp/`

## Key Technical Notes

- **Isbell ages are grouped** ("18 to 22") not exact — build_norms.py converts to midpoints
- **Isbell has ADHD_binary** column — enables condition profiling without HBN DUA
- **Nencki event codes**: S5=standard, S7=deviant, S6=target, S1=response
- **Isbell event codes**: S80=standard, S70=target(?), S180=deviant(?)
- **ds003522 .set files have huge DC offsets** — average re-reference BEFORE ASR/ICA
- **Nencki uses 50 Hz line noise** (Poland), TBI/Isbell use 60 Hz (US)
- **Always process from SSD** (`~/Data/ERP/`), not NFS — 10-20x faster
- **Epoch rejection: 200 µV** (not 100 µV)
- **P3a and P3b are ALWAYS separate** (never collapsed to "P300")
