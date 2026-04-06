# Open Normative ERP — Claude Code Guide

## Architecture

- `open_normative_erp/` — Core library (parameters, pipeline, preprocessing, epoching, components, gfp, tci, itc, channels, normative, compare, aodemr, datasets/)
- `open_normative_erp/data/` — Pre-computed assets (component windows)
- `scripts/` — CLI tools (analyze_erp, tpca_extract, build_norms, condition_classifier, download_*, *_qc)
- `tests/` — pytest tests
- `docs/` — Specs, dataset documentation, process log

## Testing

```bash
# Run all tests
python -m pytest tests/

# Skip asrpy-dependent tests (same numpy 2.x upstream bug as open-normative-eeg)
python -m pytest tests/ --ignore=tests/test_pipeline.py --ignore=tests/test_preprocessing.py
```

## Key Conventions

- Sibling project to open-normative-eeg — same patterns, ERP-specific modules
- `PIPELINE_PARAMS` in parameters.py is the single canonical config dict
- Supports 19-channel 10-20 montage (same as open-normative-eeg)
- P3a and P3b are treated as SEPARATE components (never just "P300")
  - P3a: deviant, frontal (Fz/FCz), 200-350ms
  - P3b: target, parietal (Pz/CPz), 300-500ms
- Filter: 0.1-40 Hz bandpass (NOT 0.5-100 Hz like resting EEG)
- Normative key: (age_bin, paradigm, condition, channel, component, metric)
- Scripts use argparse, pathlib, checkpoint/resume pattern, logging to stderr

## Datasets

All CC0 licensed from OpenNeuro:
- **Nencki (ds004621)** — 42 subjects, 62ch, 3-stim oddball + MSIT+, 50 Hz line (Poland)
- **Isbell (ds006018)** — 127 subjects, ERP CORE, auditory + visual oddball, 60 Hz line (US)
- **TBI (ds003522)** — 96 subjects (controls + mTBI + chronic TBI), 64ch, 3-stim auditory oddball, 60 Hz line (US)

## TCI/ARCparam

Temporal Coherence Index ported from Coherence Workstation (cw_eeg/self_coherence.py).
Three impulse response models (alpha, gamma, log-normal) fitted to smoothed GFP.
TCI = R² of best-fit model. Subject-level metric, not per-channel.

## Key Scripts

- `scripts/analyze_erp.py` — General ERP + ARCparam pipeline. Research-grade component extraction: mean amplitude (primary), 50% fractional area latency, multi-channel ROI, per-channel measurements. Saves evoked waveforms for tPCA.
- `scripts/tpca_extract.py` — Temporal PCA post-processing (Dien 2010, Kayser & Tenke 2003). Promax oblique rotation, factor identification, per-subject factor scores.
- `scripts/spatial_ica_extract.py` — Spatial ICA post-processing (Kropotov 2009, HBI method). FastICA on grand average, spatial templates, per-subject projection.
- `scripts/build_norms.py` — Builds normative database from analyze_erp.py output. NormCells by (age_bin × paradigm × condition × channel × component × metric). Supports multi-dataset merge. Picks up both window-based and tPCA metrics.
- `scripts/condition_classifier.py` — LOO-CV classifier comparing ARCparam vs ERP feature sets. Works with any group column.
- `scripts/analyze_tbi.py` — Original TBI-specific pipeline (superseded by analyze_erp.py)
- `scripts/tbi_classifier.py` — Original TBI classifier (superseded by condition_classifier.py)

## Data Locations

All datasets on local SSD for performance:
- `~/Data/ERP/nencki/` — 42 subjects, .vhdr, 50 Hz line noise
- `~/Data/ERP/isbell/` — 127 subjects, .vhdr, 60 Hz line noise
- `~/Data/ERP/tbi/` — 96 subjects, .set, 60 Hz line noise

## AODEMR Framework

Clinical staging: Arousal(N1) → Orientation(P2,MMN) → Detection(N2,P3a) → Execution(P3b) → Monitoring(ERN,Pe) → Reorganization(N450)
