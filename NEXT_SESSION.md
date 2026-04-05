# Next Session Prompt

Pick up from the plan at `.claude/plans/goofy-foraging-sunrise.md`. Here's where we are and what to do next.

## What We Accomplished (2026-04-05)

1. **Seeded the open-normative-erp project** — specs, scaffolding, download/QC scripts for 3 datasets (Nencki ds004621, Isbell ds006018, TBI ds003522)
2. **Ran full TBI analysis** (N=94: 43 control, 26 mTBI, 25 chronic) using ARCparam/TCI vs P300
3. **Key finding: GFP recovery time is a novel TBI biomarker** (d=0.91, p=0.018) — TBI brains return to baseline ~130ms faster. TCI also outperforms P3b (d=0.57 vs d=0.22). Age-controlled analysis confirms these are not age confounds.
4. **Built combined classifier** — GFP recovery alone (AUC=0.68) beats all multi-feature models and P3b (AUC=0.49). Overfitting with small N was an issue for combined models.
5. **Wrote specs** for CW integration and condition profiling research direction.

## What To Do Next (Priority Order)

### Step 1: Generalize analyze_tbi.py → analyze_erp.py
The TBI analysis script has all the right code (preprocessing, TCI, components, GFP) but is hardcoded for ds003522. Refactor into `scripts/analyze_erp.py` that takes dataset-agnostic CLI args:
- `--task` (task name to look for)
- `--session` (which session)
- Auto-discovers event codes from BIDS events.tsv
- Same preprocessing: filter → average re-ref → bad channels → ASR → ICA → epoch → TCI + components
- Reuse all the inline functions from analyze_tbi.py (TCI models, component extraction, etc.)

### Step 2: Generalize tbi_classifier.py → condition_classifier.py
Same idea — make it work for any group column, not just TBI groups.

### Step 3: Fix Nencki download
Current download at ~/Data/ERP/nencki/ has empty directories (7.8 MB metadata only, no .vhdr files). Re-run the download script properly.

### Step 4: Download TBI sessions 2 & 3
Only session 1 (ses-01) was downloaded. Need ses-02 and ses-03 for longitudinal analysis. Create `scripts/download_tbi_sessions.py` or just extend the existing download script.

### Step 5: Run longitudinal TBI analysis
Process all 3 sessions with analyze_erp.py, then create `scripts/analyze_tbi_longitudinal.py` for repeated-measures analysis — does TCI/GFP recovery track recovery from ses-01 → ses-03?

### Step 6: Download HBN-EEG Release 1 (ds005505)
128-channel EEG, ~136 subjects, 6 tasks. For condition profiling (ADHD, anxiety, depression). User has/will get DUA for phenotypic data from Child Mind Institute. Create `scripts/download_hbn.py`.

### Step 7: CW Integration
Port findings into coherence-workstation (../coherence-workstation):
- Add GFP recovery prominently to stage 3 ERP output
- Add gamma cascade params (n, tau) to TCI export
- Add "Post-Concussion ERP Pattern" phenotype
- Update expert notes and AI prompts

## Key Technical Notes

- **ds003522 .set files have large DC offsets** — must average re-reference BEFORE ASR/ICA to avoid SVD failures
- **Task name is "ThreeStimAuditoryOddball"** (not "3AOB"), sessions are zero-padded (ses-01 not ses-1)
- **Event codes:** S200 (target, ~38 trials), S201 (standard, ~184 trials), S202 (deviant, ~38 trials)
- **Epoch rejection:** 200 µV (not 100 µV) — data has larger amplitudes from unreferenced recording
- **Local SSD is 10-20x faster than NFS** — always rsync data locally first
- **ds005166 is fMRI, NOT EEG** — can't use it for condition profiling (was in original spec, now corrected)
- **GFP recovery specificity is an open question** — may flag depression/ADHD/fatigue too, not just TBI

## Key Files

- `docs/specs/open-normative-erp-spec.md` — main project spec
- `docs/specs/tbi-arcparam-analysis-spec.md` — TBI analysis spec with full results
- `docs/specs/cw-tbi-integration-spec.md` — how findings map to CW's three-layer model
- `docs/specs/arcparam-condition-profiling-spec.md` — ADHD/anxiety/depression research plan
- `docs/process-log.md` — full decision log, lessons learned, status tracking
- `scripts/analyze_tbi.py` — the working TBI analysis pipeline (to be generalized)
- `scripts/tbi_classifier.py` — combined classifier with ROC curves
- `tbi_analysis_output/` — full results from 94 subjects
- `tbi_classifier_output/` — classifier results and figures
