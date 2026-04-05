# Open Normative ERP — Process Log

This is a living document tracking the development process, decisions made, lessons learned, and issues encountered while building the open normative ERP database. It follows the same pattern as open-normative-eeg's `validation-journey.md`.

---

## Project Inception — 2026-04-05

### Decision: Dataset Selection

**Datasets chosen:**
1. **Nencki-Symfonia (ds004621)** — 42 subjects, 3-stim oddball + MSIT+
2. **Isbell (ds006018)** — 127 subjects, auditory + visual oddball (ERP CORE)
3. **TBI/UNM (ds003522)** — 96 subjects (controls + mTBI + chronic TBI), 3-stim auditory oddball

**Rationale:** These three datasets were selected because:
- All are CC0 licensed (no usage restrictions)
- All include oddball paradigms (the most common clinical ERP paradigm)
- Combined healthy subjects: ~201 (42 Nencki + 127 Isbell + ~32 TBI controls)
- TBI dataset enables clinical characterization, not just healthy norms
- Nencki is already used in Coherence Workstation's template library
- Isbell provides the largest single-dataset sample for robust norms
- Two datasets have 3-stimulus oddball (enabling P3a/P3b dissociation)

**Limitation acknowledged:** Initial coverage is heavily skewed toward young adults (18-30). Age range expansion is a future priority.

**Note:** ds004196 was initially considered as the TBI dataset but is actually an inner speech dataset. The correct TBI dataset is ds003522.

### Decision: P3a vs P3b Distinction

We treat P3a and P3b as separate components throughout the pipeline, NOT as a single "P300":

- **P3b** — targets, parietal (Pz/CPz), 300-500ms, top-down attention/working memory
- **P3a** — deviants (3-stim only), frontal (Fz/FCz), 200-350ms, bottom-up attentional capture

This distinction is clinically critical, especially for TBI where P3b reduction is the most replicated finding. P3a may be relatively preserved, indicating intact bottom-up processing with impaired top-down control.

### Decision: Architecture Mirrors open-normative-eeg

The project structure, coding patterns, and tooling mirror open-normative-eeg to maintain consistency:
- `PIPELINE_PARAMS` as single source of truth in `parameters.py`
- Same `NormCell` dataclass for normative distributions
- Same checkpoint/resume pattern in `build_norms.py`
- Same comparison report structure (z-scores, FDR, severity labels)
- Same QC sweep pattern (per-subject JSON, summary.md, ready/excluded lists)

**Key differences from EEG:**
- Added `epoching.py` module (EEG doesn't need epoching)
- Added `tci.py` and `gfp.py` (ERP-specific metrics)
- Normative key adds `paradigm` dimension
- Filter settings: 0.1-40 Hz (vs 0.5-100 Hz for resting EEG)
- No spectral/connectivity modules (replaced by component detection)

### Decision: TCI/ARCparam from Coherence Workstation

Porting the TCI (Temporal Coherence Index) implementation from `coherence-workstation/cw_eeg/self_coherence.py`. This provides:
- Three impulse response models (alpha, gamma, log-normal)
- AIC-based model selection
- Natural frequency estimation via autocorrelation
- Hilbert envelope as alternative method

TCI is a subject-level metric (one value per paradigm/condition) that captures how temporally coherent the brain's ERP response is. High TCI = well-organized impulse response. Low TCI = disorganized temporal processing.

### Decision: AODEMR Framework

The AODEMR (Arousal-Orientation-Detection-Execution-Monitoring-Reorganization) clinical framework from Coherence Workstation organizes ERP components into a functional narrative. This bridges the gap between raw z-scores and clinical interpretation.

### Decision: QC Before Norms

Following the lesson learned from open-normative-eeg: always run QC before building norms. Bad subjects contaminate normative distributions and are much harder to identify post-hoc. QC scripts are real implementations with ERP-specific checks (event markers, epoch counts, trial balance), not just signal quality.

---

## Lessons from open-normative-eeg (Applied Here)

These lessons from the EEG project informed our ERP approach:

1. **Checkpoint/resume is essential.** Processing large datasets gets interrupted. Every subject's results must be saved immediately.

2. **QC before norms, not after.** Running QC as a separate pre-step catches problems early. The LEMON project discovered subjects with remapped IDs, missing demographics, and equipment anomalies that would have silently corrupted norms.

3. **Validation against literature is the strongest sanity check.** If P3b isn't larger for targets than standards, something is fundamentally wrong in the pipeline.

4. **Cross-dataset validation reveals pipeline bugs.** When two independent datasets show different patterns, it's usually a loader bug (wrong event codes, different channel names) rather than a genuine population difference.

5. **Single source of truth for parameters.** `PIPELINE_PARAMS` prevents configuration drift between normative building and clinical comparison.

6. **Log-space statistics for skewed metrics.** ERP amplitudes (especially absolute values) are often right-skewed. Providing both raw and log-transformed normative statistics improves z-score accuracy.

7. **Low-N warnings are critical.** A normative cell with N=5 looks the same as N=500 in the output but has vastly different reliability. Always flag thin bins.

8. **The asrpy/numpy 2.x bug affects ~10-20% of subjects.** Plan for some subjects to fail ICA. The pipeline must be robust to per-subject failures.

---

## TBI ARCparam Research — 2026-04-05

### Hypothesis: TCI/ARCparam may match or exceed P300 as a TBI biomarker

**Key insight:** TBI is fundamentally a *connectivity* injury (diffuse axonal injury), not an *activation* injury. P300 measures local activation at one electrode; TCI measures whether the entire brain responded as a single coherent temporal act.

**Literature findings on P300 in TBI:**
- P3b amplitude reduced ~40% in acute concussion (d=1.1-1.4, Rapp et al. 2020)
- BUT in ds003522 specifically (Cavanagh et al. 2019): group means for P3a and P3b were NOT significantly different between mTBI and controls (all t < 1)
- P300 has high inter-individual variability (CV ~15%), limiting between-subject classification
- AUC = 0.92 for acute detection but only with within-subject baseline comparison

**Why TCI should be sensitive to TBI:**
1. Uses GFP (all channels) vs single electrode — captures global response organization
2. R² is normalized (0-1) — less affected by skull thickness, amplifier gain
3. Fits full waveform morphology, not just peak amplitude
4. Latency jitter appears as reduced R² (directly detected)
5. Temporal disorganization is relatively specific to DAI

**Analysis designed:** `scripts/analyze_tbi.py` — processes ds003522, extracts both traditional P300 and TCI/ARCparam metrics, runs head-to-head statistical comparison (effect sizes, AUCs, classification).

**Prediction:** TCI will show larger effect sizes than P3b amplitude for controls vs mTBI discrimination, especially given ds003522's null P300 finding.

---

## TBI Analysis Results — 2026-04-05

### Full Dataset: N=94 (43 control, 26 mTBI, 25 chronic TBI)

**Pipeline:** filter (0.1-40 Hz) → average re-reference → bad channel detection → ASR → ICA (PICARD + ICLabel) → epoch (200 µV rejection) → average → TCI/component extraction.

### Key Results

| Metric | d (Control vs mTBI) | p | d (Control vs Chronic) | p |
|--------|---------------------|-------|--------------------------|-------|
| **GFP recovery (ms)** | **0.91** | **0.018** | **0.87** | **0.010** |
| TCI (target) | 0.57 | 0.054 | -0.12 | 0.860 |
| Gamma total dur | 0.17 | 0.769 | 0.53 | 0.037 |
| Gamma peak time | 0.20 | 0.870 | 0.47 | 0.052 |
| Arc amplitude | 0.32 | 0.074 | 0.26 | 0.104 |
| P3b amplitude | 0.22 | 0.221 | 0.26 | 0.285 |
| P3b latency | 0.07 | 0.685 | 0.19 | 0.387 |

### Findings and Interpretations

**1. GFP recovery time is a novel, strong TBI biomarker (d=0.91, p=0.018)**
Controls: 556ms, mTBI: 420ms, Chronic: 433ms. TBI brains return to baseline ~130ms faster — weaker sustained response. This is a large effect, statistically significant, and has NOT been reported in the TBI literature before. It falls naturally out of the ARCparam pipeline.

**Specificity concern:** GFP recovery may be a general marker of "reduced cortical engagement" rather than TBI-specific. Depression, ADHD, fatigue, medication, and aging could all produce shorter GFP recovery. The chronic TBI group is also older (36±12 vs 28±10). Need age-controlled analysis and ideally a non-TBI clinical comparison group.

**2. TCI shows a medium effect for mTBI (d=0.57, p=0.054) but NOT for chronic TBI (d=-0.12)**
This suggests TCI captures *acute temporal disorganization* that recovers over time. This is actually consistent with the DAI recovery literature — white matter tracts partially remyelinate over months.

**3. P3b amplitude confirms the null finding (d=0.22, p=0.221)**
Exactly what Cavanagh et al. (2019) reported on this dataset. Between-subject P300 variability swamps the injury effect.

**4. Gamma cascade parameters separate chronic TBI**
Gamma total duration (d=0.53, p=0.037) and peak time (d=0.47, p=0.052) differentiate chronic TBI from controls, even though TCI doesn't. Interpretation: chronic TBI brains have *coherent but compressed* processing — the impulse response fits well (normal TCI) but is shorter/faster (fewer or faster cascade stages).

**5. TCI is condition-specific**
Target condition (d=0.57) > standard (d=0.26) > deviant (d=-0.13). The cognitive demand matters — temporal disorganization shows up most when the brain is challenged.

**6. Model selection: all groups favor gamma (~70%)**
mTBI has zero alpha fits (controls have 3). Minor but interesting — mTBI never produces the simplest response pattern.

### Prediction Assessment

| Prediction | Result |
|------------|--------|
| TCI d > P3b d for mTBI | **YES** — TCI d=0.57 vs P3b d=0.22 |
| TCI shows significant group effect where P3b does not | **BORDERLINE** — p=0.054 vs p=0.221 |
| Combined TCI+P3b > either alone | **NOT YET TESTED** |
| TCI tracks recovery across sessions | **NOT YET TESTED** (only session 1 analyzed) |
| GFP recovery prolonged in TBI | **REVERSED** — TBI has *shorter* recovery (d=0.91) |

### Lessons Learned

**1. ds003522 .set files have large DC offsets (~thousands of µV) from unreferenced CPz recording.**
- Caused SVD failures in interpolate_bads and ICA
- Fix: average re-reference EARLY (before ASR/ICA) to remove DC offsets
- Also: set standard_1020 montage before interpolation, or fall back to dropping bad channels

**2. Task name in BIDS is "ThreeStimAuditoryOddball", not "3AOB".**
- Sessions are zero-padded: ses-01 not ses-1
- Always check actual file structure before hardcoding BIDS names

**3. Event codes: S200 (target, ~38 trials), S201 (standard, ~184 trials), S202 (deviant, ~38 trials).**
- S__1 through S__4 are additional event types (practice blocks?)
- Need to identify which is target/standard/deviant from the paper or event descriptions

**4. Local SSD is 10-20x faster than NFS for processing.**
- QC took hours on NFS, minutes on local SSD
- Always rsync data locally first for batch processing

**5. Epoch rejection threshold needs to be 200 µV, not 100 µV.**
- 100 µV rejected too many epochs even after preprocessing
- The data has genuinely larger amplitudes (unreferenced recording adds variance)

**6. GFP recovery is the surprise winner — not TCI R² itself.**
- The impulse response *fit quality* (TCI) shows a medium effect
- But the *duration of the response* (GFP recovery) shows a large effect
- Both come from the ARCparam analysis pipeline

**7. P300 between-subject classification is fundamentally limited.**
- d=0.22 on this dataset confirms the literature concern
- Within-subject baselines are needed for P300 to be clinically useful
- ARCparam metrics (TCI, GFP recovery) show larger between-subject effects

### Next Steps

1. **Age-controlled analysis** — chronic TBI group is older, need to verify GFP recovery effect survives
2. **Combined multivariate classifier** — TCI + GFP recovery + gamma params + P3b
3. **Add resting-state spectral slope** — ds003522 has resting data, slope is a key CW TBI metric
4. **Add connectivity features** from resting data (Thatcher-style)
5. **Build into CW** — integrate findings into CW's three-layer clinical model and TBI phenotype detection
6. **Longitudinal analysis** — session 2 and 3 for recovery tracking

---

## Status Tracking

### Downloads
| Dataset | Status | Notes |
|---------|--------|-------|
| Nencki (ds004621) | Not downloaded | Need to re-download |
| Isbell (ds006018) | Not downloaded | Need to re-download |
| TBI (ds003522) | Downloaded | Local at ~/Data/ERP/tbi/, also on NFS at /Volumes/dev/Data/ERP/tbi/ |

### QC
| Dataset | Status | Notes |
|---------|--------|-------|
| Nencki | Not started | Waiting for download |
| Isbell | Not started | Waiting for download |
| TBI | Complete | 39 ready, 56 review, 1 exclude. Review subjects mostly have high epoch rejection in raw data — OK after preprocessing |

### TBI Analysis
| Analysis | Status | Notes |
|----------|--------|-------|
| Session 1 processing | Complete | 94/96 successful, full preprocessing + TCI + components |
| Group discrimination | Complete | GFP recovery d=0.91 (p=0.018), TCI d=0.57 (p=0.054), P3b d=0.22 (ns) |
| Multivariate classifier | Not started | |
| Longitudinal (ses-02, ses-03) | Not started | |
| Resting-state spectral slope | Not started | Data available in ds003522 |
| Age-controlled analysis | Not started | |
| CW integration | Not started | |

### Core Library
| Module | Status | Notes |
|--------|--------|-------|
| parameters.py | Not started | |
| pipeline.py | Not started | |
| preprocessing.py | Partially done | Inline in analyze_tbi.py, needs extraction to module |
| epoching.py | Not started | |
| components.py | Partially done | Inline in analyze_tbi.py |
| gfp.py | Partially done | Inline in analyze_tbi.py |
| tci.py | Partially done | Inline in analyze_tbi.py, needs extraction to module |
| itc.py | Not started | |
| channels.py | Not started | |
| normative.py | Not started | |
| compare.py | Not started | |
| io.py | Not started | |
| aodemr.py | Not started | |
| datasets/nencki.py | Not started | |
| datasets/isbell.py | Not started | |
| datasets/tbi.py | Not started | |
