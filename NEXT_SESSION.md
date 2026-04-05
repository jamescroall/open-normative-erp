# Next Session Prompt

## Task: Build Normative ERP Database + Continue TBI/Condition Research

Read these specs first to understand the full context:
- `docs/specs/open-normative-erp-spec.md` — main project spec (pipeline, metrics, normative building)
- `docs/specs/tbi-arcparam-analysis-spec.md` — TBI results (GFP recovery d=0.91, TCI d=0.57)
- `docs/specs/cw-tbi-integration-spec.md` — how findings map to CW
- `docs/specs/arcparam-condition-profiling-spec.md` — ADHD/anxiety/depression research plan
- `docs/process-log.md` — decisions, lessons learned, current status
- `.claude/plans/goofy-foraging-sunrise.md` — implementation plan for next steps

## Data Available (all downloaded locally)

| Dataset | Location | Subjects | Paradigm | Purpose |
|---------|----------|----------|----------|---------|
| Nencki (ds004621) | ~/Data/ERP/nencki/ | 42 | 3-stim oddball + MSIT | Healthy norms |
| Isbell (ds006018) | ~/Data/ERP/isbell/ | 127 | Aud/vis oddball (ERP CORE) | Healthy norms |
| TBI (ds003522) | ~/Data/ERP/tbi/ | 96 | 3-stim aud oddball | TBI comparison (session 1 analyzed, ses-02/03 not yet) |

## What To Do (in order)

### 1. Generalize analyze_tbi.py → scripts/analyze_erp.py

The TBI script (`scripts/analyze_tbi.py`) has the complete working pipeline (preprocessing with ASR/ICA, TCI/ARCparam, P3a/P3b/N1/N2 component extraction, GFP recovery, gamma cascade params). Refactor it into a dataset-agnostic `scripts/analyze_erp.py` that accepts CLI args:
- `--data-dir` — path to BIDS dataset
- `--task` — task name(s) to look for (auto-discover if not specified)
- `--session` — which session (or all)
- `--output` / `--jobs` / `--max-subjects` (same patterns)

Key changes from analyze_tbi.py:
- Remove hardcoded "ThreeStimAuditoryOddball" — try all tasks or accept `--task`
- Remove hardcoded event code assumptions — auto-discover from BIDS events.tsv
- Keep all the preprocessing (filter → avg re-ref → bad channels → ASR → ICA), TCI, component extraction, and GFP code
- Keep checkpoint/resume pattern

### 2. Process all three datasets with analyze_erp.py

Run QC then analysis on each:
```bash
# Nencki (50 Hz line noise — Poland)
python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output -j 4
python scripts/analyze_erp.py ~/Data/ERP/nencki/ -o ./nencki_output -j 4

# Isbell (60 Hz line noise — US)
python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output -j 4
python scripts/analyze_erp.py ~/Data/ERP/isbell/ -o ./isbell_output -j 4

# TBI (already done for session 1, results in ./tbi_analysis_output/)
```

### 3. Build normative ERP database

Create `scripts/build_norms.py` (following open-normative-eeg pattern):
- Aggregate per-subject metrics from Nencki + Isbell (healthy subjects only)
- Build NormCells by (age_bin × paradigm × condition × channel × component × metric)
- Include TCI, GFP recovery, gamma params alongside traditional P3a/P3b/N1/N2
- Output: norms.json + norms.csv
- This is what CW will eventually import for clinical comparison

### 4. Continue TBI research

- Download TBI sessions 2 & 3 for longitudinal analysis
- Generalize `scripts/tbi_classifier.py` → `scripts/condition_classifier.py`
- Run longitudinal analysis (does TCI/GFP recovery track recovery across sessions?)

### 5. HBN condition profiling (when DUA approved)

- Download HBN-EEG Release 1 (ds005505, 128-ch, ~136 subjects)
- Run analyze_erp.py on active tasks
- Merge with diagnostic labels (ADHD, anxiety, depression, ASD)
- Test: do ARCparam profiles differ across conditions?

## Critical Technical Notes

- **ds003522 .set files have huge DC offsets** → must average re-reference BEFORE ASR/ICA (SVD failure otherwise)
- **Nencki uses 50 Hz line noise** (Poland), TBI/Isbell use 60 Hz (US) — analyze_erp.py should auto-detect or accept `--line-freq`
- **Task names vary by dataset**: "ThreeStimAuditoryOddball" (TBI), "oddball"/"msit" (Nencki), unknown (Isbell) — verify actual BIDS task names after download
- **Epoch rejection: 200 µV** (not 100 µV) works for these datasets
- **P3a and P3b are ALWAYS separate** (never collapsed to "P300")
- **Always process from local SSD**, not NFS — 10-20x faster

## Key Existing Code to Reuse

- `scripts/analyze_tbi.py` — full working pipeline (the main thing to generalize)
- `scripts/tbi_classifier.py` — classifier with ROC curves (generalize for any groups)
- `scripts/tbi_qc.py` — QC pattern with ERP-specific checks (resume, parallel, verdict logic)
- `/Users/jcroall/git/open-normative-eeg/open_normative/normative.py` — NormCell and build_normative() pattern
- `/Users/jcroall/git/open-normative-eeg/scripts/build_norms.py` — normative builder pattern
