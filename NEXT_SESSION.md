# Next Session Prompt

## Task: CW Integration + Examine Normative Database

Read these for context:
- `docs/process-log.md` — full status, findings, cross-dataset comparison
- `docs/specs/cw-tbi-integration-spec.md` — how ARCparam findings map to CW
- `docs/licenses.md` — license architecture (CC0 core + restricted plugins)
- `README.md` — pipeline overview, four-tier extraction

## What's Done

**Pipeline complete:**
- `scripts/analyze_erp.py` — 4-tier extraction (window, tPCA, sICA, ARCparam)
- `scripts/build_norms.py` — license-aware normative builder
- `scripts/condition_classifier.py` — LOO-CV classifier
- `scripts/download_dataset.py` — unified downloader, 13 registered datasets

**Data processed (all 100% success):**
- Nencki: 42 subjects → `nencki_output/`
- Isbell: 127 subjects → `isbell_output/`
- TBI: 96 subjects → `tbi_output/`

**Normative database built:**
- `norms_output/` — Nencki + Isbell (168 subjects, 1,193 cells)
- `norms_with_tbi_controls/` — + TBI controls (212 subjects, 4,405 cells)

**TBI classifier replicated:** GFP recovery AUC=0.68, P3b AUC=0.12

## What To Do: CW Integration

### 1. Examine the normative database

Look at `norms_with_tbi_controls/norms.json` and understand the cell structure.
Key questions:
- Which metrics have the tightest distributions (lowest CV)?
- Which age bins have enough coverage for clinical use?
- How do window-based vs tPCA vs sICA metrics compare in reliability?

### 2. Design CW import format

CW needs to consume `norms.json` for clinical comparison. Design:
- How CW loads and indexes NormCells
- How a patient's ERP gets compared against norms (z-score, percentile)
- How to display results: per-component z-scores, ARCparam profile, condition flags
- License display — which norms contributed to the comparison

### 3. Map to CW's existing architecture

The CW integration spec (`docs/specs/cw-tbi-integration-spec.md`) outlines:
- Add GFP recovery to stage 3 output (`cw_eeg/erp.py`)
- Add gamma params to TCI output (`cw_eeg/self_coherence.py`)
- Add "Post-Concussion ERP Pattern" phenotype (`cw_eeg/phenotypes.py`)
- Add "Cannot Hold" flagging to expert notes (`cw_eeg/expert_notes.py`)
- Update AI prompts for post-concussion guidance (`cw_eeg/ai_prompts.py`)

CW repo is at `../coherence-workstation/`

## Validated Findings to Implement

| Finding | Metric | Effect Size | CW Integration |
|---------|--------|-------------|---------------|
| TBI acute detection | GFP recovery <450ms | d=0.91 | Flag in phenotype engine |
| TBI temporal disorganization | TCI <0.65 | d=0.57 | Flag in "Cannot Hold" |
| P3b is NOT useful for TBI | P3b amplitude | d=0.12-0.22 | Don't flag P3b for TBI |
| Age independence | TCI, GFP recovery | r<0.20, ns | No age correction needed |
| P3b IS age-dependent | P3b amplitude | r=-0.34, p=0.025 | Needs age-normed z-scores |

## Future: More Datasets

7 more CC0 datasets registered and ready to download (1,070 total CC0 subjects):
```bash
python scripts/download_dataset.py --list
```

Priority: Parkinson's (ds003490, ages 48-84) for older adult norms, then PURSUE (ds007056, N=286) for volume.
