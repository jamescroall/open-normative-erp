# TBI ARCparam Analysis — Specification

**Version:** 1.0
**Date:** 2026-04-05

---

## 1. Research Question

**Can TCI/ARCparam match or exceed P300 amplitude/latency as a biomarker for mild TBI?**

Specifically, using the ds003522 dataset (96 participants: controls, sub-acute mTBI, chronic TBI; 3-stimulus auditory oddball; 3 longitudinal sessions):

1. Does TCI discriminate mTBI from controls better than P3b amplitude?
2. Does TCI discriminate mTBI from controls better than P3b latency?
3. Do TCI and P3b capture different information (are they complementary)?
4. Does a combined TCI + P3b model outperform either alone?
5. Does TCI track recovery across sessions (ses-1 → ses-2 → ses-3)?

---

## 2. Background: P300 as a TBI Biomarker

### What the literature shows

**P3b amplitude reduction in TBI:**
- Acute concussion: ~40% reduction, Cohen's d = 1.1-1.4 (Rapp et al. 2020, N=348 athletes, within-subject vs baseline)
- Sub-acute/PPCS: ~20-30% reduction, d = 0.8 (Rapp et al. 2020)
- Classification: AUC = 0.92 for acute detection vs baseline (Rapp et al. 2020)

**But in ds003522 specifically** (Cavanagh et al. 2019):
- Group means for P3a and P3b were **NOT significantly different** between mTBI and controls (all t < 1)
- Only symptom-amplitude *correlations* were significant
- This means P300 amplitude alone had essentially zero between-group discriminability

**P3b latency:**
- Often prolonged in acute phase (~80ms, d=0.9 for PPCS)
- Non-significant in many mTBI studies
- Higher test-retest reliability than amplitude (ICC 0.81 vs 0.53)

**Key limitations of P300 for TBI:**
- High inter-individual variability (CV ~15%)
- Single-electrode peak picking loses spatial and morphological info
- Non-specific (depression, PTSD, ADHD, aging all reduce P300)
- No established normative cutoffs
- Between-subject classification (no baseline) is substantially worse than within-subject

---

## 3. Theoretical Case for ARCparam/TCI

### Why TCI should be sensitive to TBI

**TBI is fundamentally a connectivity injury (diffuse axonal injury), not an activation injury.** P300 measures local activation at one electrode. TCI measures whether the entire brain responded as a single coherent temporal act.

### Specific advantages

| P300 Limitation | TCI Advantage |
|----------------|---------------|
| Single electrode (Pz) loses spatial information | GFP aggregates ALL channels — captures global response |
| Absolute amplitude varies with skull thickness, amplifier gain, attention | R² (0-1) is inherently normalized — measures *shape*, not magnitude |
| Peak picking captures one number from a complex waveform | Impulse response fit captures the full waveform morphology |
| Latency jitter smears the average, reducing apparent amplitude | Jitter → poor model fit → lower TCI (detected as disorganization) |
| Non-specific: many conditions reduce P300 | Temporal disorganization is relatively specific to DAI |
| Between-subject comparison requires normative database | TCI range (0-1) has natural interpretation without external norms |

### Mechanistic prediction

A patient with DAI may show:
- **Normal-ish P300 amplitude** — local generators still activate
- **Low TCI** — generators fire asynchronously, producing a noisy GFP that doesn't fit a clean impulse response
- **Shifted natural frequency** — slower temporal processing
- **Prolonged GFP recovery** — reverberating activity due to disrupted network inhibition

### Additional TCI-derived markers

Beyond the TCI R² itself, the impulse response fitting produces several potentially informative measures:

| Metric | What it captures | TBI prediction |
|--------|-----------------|----------------|
| `tci` (R²) | Temporal coherence of global response | Reduced in TBI |
| `arc_natural_frequency_hz` | Temporal scale of processing | Reduced (slower) in TBI |
| `arc_peak_latency_ms` | Time of peak impulse response | Increased in TBI |
| `arc_amplitude_uv` | Magnitude of global response peak | Possibly reduced |
| `best_model` | Which model fits best | May shift from gamma→lognormal in TBI |
| `gfp_peak_latency` | Time of GFP peak | Increased in TBI |
| `gfp_recovery_ms` | Time for response to return to baseline | Increased in TBI |
| `residual_energy` | Energy not explained by arc | Increased in TBI |
| `alpha_r2`, `gamma_r2`, `lognormal_r2` | Per-model fit quality | All reduced in TBI |

---

## 4. Analysis Design

### 4.1 Dataset

ds003522: 3-stimulus auditory oddball
- **Controls** (~32 subjects)
- **Sub-acute mTBI** (~38 subjects, 3-14 days post-injury)
- **Chronic TBI** (~23 subjects)
- **Sessions**: ses-1 (baseline/acute), ses-2 (~2mo), ses-3 (~4mo)
- **Stimuli**: 70% standard (440 Hz), 15% target (660 Hz), 15% novel distractor

### 4.2 Processing Pipeline

For each subject × session:

```
Raw EEG → pick EEG channels (drop 65 misc)
    → filter (0.1-40 Hz) → notch (60 Hz)
    → bad channel detection → ASR → ICA → re-reference
    → epoch ([-0.2, 0.8]s) → baseline correction → artifact rejection
    → average per condition (target, standard, deviant)
    → extract metrics:
        [A] Traditional P300 metrics
        [B] TCI/ARCparam metrics
        [C] GFP metrics
        [D] Other ERP component metrics
```

### 4.3 Metrics Extracted

**[A] Traditional P300 metrics** (for comparison):
- P3b peak amplitude at Pz (µV)
- P3b peak latency at Pz (ms)
- P3b mean amplitude at Pz (300-500ms window)
- P3a peak amplitude at Fz (µV) — deviant condition
- P3a peak latency at Fz (ms)
- P3a mean amplitude at Fz (200-350ms window)

**[B] TCI/ARCparam metrics** (the novel measures):
- TCI (R² of best impulse response fit to target GFP)
- Arc natural frequency (Hz)
- Arc peak latency (ms)
- Arc amplitude (µV)
- Best model name (categorical: alpha/gamma/lognormal)
- Per-model R² (alpha_r2, gamma_r2, lognormal_r2)
- Residual energy (sum of squared residuals / total energy)
- Smoothing cutoff used (Hz)
- TCI for deviant condition (separate)
- TCI for standard condition (separate, expected high since response is minimal)

**[C] GFP metrics:**
- GFP peak amplitude (µV) — target condition
- GFP peak latency (ms) — target condition
- GFP recovery time (ms) — time to return to baseline+1SD

**[D] Other ERP components:**
- N1 amplitude and latency at Cz (80-150ms)
- N2 amplitude and latency at Fz (180-350ms)
- MMN amplitude at Fz (deviant-standard difference, 100-250ms)

### 4.4 Statistical Analyses

#### Analysis 1: Group Discrimination (Session 1)

**Primary comparison: Controls vs Sub-acute mTBI at session 1**

For each metric:
- Independent samples t-test (or Mann-Whitney U if non-normal)
- Cohen's d effect size
- AUC (area under ROC curve) for binary classification

Report: **Effect size table** comparing all metrics head-to-head.

**Hypothesis:** TCI will show larger d and AUC than P3b amplitude.

#### Analysis 2: Multivariate Classification (Session 1)

Logistic regression models:
1. P3b amplitude only → AUC
2. P3b amplitude + latency → AUC
3. TCI only → AUC
4. TCI + arc_natural_frequency + gfp_recovery → AUC
5. P3b + TCI combined → AUC
6. All metrics → AUC (with regularization to prevent overfitting)

Use leave-one-out cross-validation (small N) to estimate generalization.

**Hypothesis:** Model 5 (combined) > Model 1 (P3b alone) > Model 3 (TCI alone), but TCI alone is competitive.

#### Analysis 3: Longitudinal Recovery Tracking

For mTBI subjects with all 3 sessions:
- Repeated-measures ANOVA (or mixed model): metric × session
- Within-subject effect sizes (session 1 vs session 3)
- Correlation: metric change (ses-1 → ses-3) vs symptom change

**Hypothesis:** TCI increases (recovers) across sessions, tracking symptom improvement.

#### Analysis 4: Complementarity Analysis

- Pearson/Spearman correlation between TCI and P3b amplitude
- If r < 0.5: they capture different information → strong case for combining
- If r > 0.8: they're redundant → TCI adds little beyond P3b

- Also: Does TCI identify subjects that P3b misses? (Subjects with normal P3b but low TCI, or vice versa)

#### Analysis 5: Condition Specificity

Compare TCI across conditions:
- Target TCI vs Standard TCI vs Deviant TCI
- Hypothesis: Target TCI is most discriminative (largest cognitive demand)
- Standard TCI should be high for everyone (minimal response = easy to fit)

#### Analysis 6: Model Selection Analysis

- Chi-square test: Does best_model distribution differ between groups?
- Hypothesis: Controls favor gamma (clean cascaded processing); TBI shifts toward lognormal or alpha (simpler/more diffuse responses)

#### Analysis 7: Three-group Analysis

- Controls vs Sub-acute mTBI vs Chronic TBI (one-way ANOVA)
- Post-hoc pairwise comparisons
- Hypothesis: Chronic TBI shows intermediate TCI (between controls and acute)

---

## 5. Output

### 5.1 Per-Subject Results File

`tbi_analysis_output/subjects/{subject_id}_{session}.json`:
```json
{
    "subject_id": "sub-001",
    "session": "ses-1",
    "group": "control",
    "age": 35,
    "sex": "M",
    "p3b_amplitude_pz": 12.3,
    "p3b_latency_pz": 380,
    "p3b_mean_amplitude_pz": 8.5,
    "p3a_amplitude_fz": 6.1,
    "p3a_latency_fz": 290,
    "tci_target": 0.82,
    "tci_deviant": 0.75,
    "tci_standard": 0.45,
    "arc_natural_frequency_target": 2.1,
    "arc_peak_latency_target": 320,
    "arc_amplitude_target": 4.5,
    "best_model_target": "gamma",
    "gfp_peak_amplitude_target": 5.2,
    "gfp_peak_latency_target": 340,
    "gfp_recovery_ms_target": 520,
    "n1_amplitude_cz": -3.2,
    "n1_latency_cz": 105,
    "n2_amplitude_fz": -2.8,
    "n2_latency_fz": 230,
    "mmn_amplitude_fz": -1.5,
    "epoch_counts": {"target": 45, "standard": 210, "deviant": 43},
    "rejection_rate": 0.12
}
```

### 5.2 Group Results Summary

`tbi_analysis_output/group_comparison.csv`:
All metrics × group means, SDs, effect sizes, p-values, AUCs.

### 5.3 Analysis Report

`tbi_analysis_output/report.md`:
Markdown report with tables, interpretation, and figures (saved as PNGs).

### 5.4 Figures

- Effect size forest plot (all metrics, Cohen's d with CI)
- ROC curves (P3b, TCI, combined)
- Scatter: TCI vs P3b amplitude, colored by group
- Longitudinal trajectories (TCI and P3b by session)
- GFP waveforms (grand average per group, with arc overlay)
- Box plots for each metric by group

---

## 6. Implementation Plan

### Script: `scripts/analyze_tbi.py`

Main analysis script. Processes all subjects, extracts all metrics, runs all statistical analyses, generates report.

```
Usage:
    python scripts/analyze_tbi.py ~/Data/ERP/tbi/ -o ./tbi_analysis_output -j 4
```

### Dependencies

Existing:
- mne, numpy, scipy, pandas

New (for analysis only):
- scikit-learn (ROC/AUC, logistic regression, cross-validation)
- matplotlib (figures)
- statsmodels (mixed models for longitudinal analysis, optional)

### Implementation sequence

1. **Subject processing** — extract all metrics per subject per session (parallelizable)
2. **Group assembly** — combine with demographics from participants.tsv
3. **Analysis 1-7** — run all statistical tests
4. **Report generation** — markdown + figures

---

## 7. Success Criteria

The ARCparam/TCI hypothesis is supported if ANY of these hold:

1. **TCI effect size (d) > P3b amplitude effect size (d)** for controls vs mTBI
2. **TCI AUC > P3b amplitude AUC** for binary classification
3. **Combined (TCI + P3b) AUC > P3b-only AUC** by >0.05 (TCI adds unique information)
4. **TCI shows significant group effect** where P3b does not (especially relevant given ds003522's null P300 finding)
5. **TCI × session interaction** in longitudinal analysis (tracks recovery)

The hypothesis is *strongly* supported if:
- TCI alone achieves AUC > 0.70 where P3b alone achieves AUC < 0.60
- TCI identifies a subgroup of "normal P3b but low TCI" subjects who have worse outcomes

---

## 8. Risks and Mitigations

| Risk | Mitigation |
|------|------------|
| Small N (~32 controls, ~38 mTBI) limits statistical power | Use non-parametric tests, bootstrap CIs, leave-one-out CV |
| Processing failures (ICA, ASR issues) reduce usable N | Checkpoint/resume, per-subject error logging, report exclusion rates |
| TCI may require more trials than P300 (GFP smoothing) | Check TCI reliability vs epoch count; minimum 20 target trials |
| ds003522 event codes unknown until download | Script auto-discovers event codes from BIDS events.tsv |
| Cavanagh et al. already showed null P300 result → baseline is low | This is actually *good* for our hypothesis — room for TCI to do better |
| Multiple comparisons across many metrics | FDR correction; pre-register primary comparison (TCI vs P3b, target condition) |

---

## 9. Results (2026-04-05)

### Dataset
- N=94 successful (2 processing failures out of 96)
- Groups: 43 control, 26 sub-acute mTBI, 25 chronic TBI
- Session 1 only (longitudinal analysis pending)

### Primary Results

| Metric | d (Ctrl vs mTBI) | p | d (Ctrl vs Chronic) | p |
|--------|-----------------|-------|---------------------|-------|
| **GFP recovery (ms)** | **0.91** | **0.018** | **0.87** | **0.010** |
| **TCI (target)** | **0.57** | **0.054** | -0.12 | 0.860 |
| Gamma total duration | 0.17 | 0.769 | **0.53** | **0.037** |
| Arc amplitude | 0.32 | 0.074 | 0.26 | 0.104 |
| P3b amplitude | 0.22 | 0.221 | 0.26 | 0.285 |
| P3b latency | 0.07 | 0.685 | 0.19 | 0.387 |

### Success Criteria Assessment

1. **TCI d > P3b d**: YES — 0.57 vs 0.22
2. **TCI AUC > P3b AUC**: NOT YET TESTED (ROC analysis pending)
3. **Combined > individual**: NOT YET TESTED
4. **TCI significant where P3b is not**: BORDERLINE — p=0.054 vs p=0.221
5. **Longitudinal**: NOT YET TESTED

### Novel Finding: GFP Recovery as TBI Biomarker

GFP recovery time — the time for the global field power to return to baseline after stimulus — showed the largest effect (d=0.91) and is statistically significant for both mTBI and chronic TBI. This metric has not been reported as a TBI biomarker in the literature and emerges naturally from the ARCparam pipeline.

**Specificity concern**: GFP recovery may flag reduced cortical engagement generally (depression, ADHD, fatigue, aging), not just TBI. The chronic TBI group is older (36±12 vs 28±10). Age-controlled analysis is needed. Combining GFP recovery with TCI (temporal disorganization) may increase specificity.

### Unexpected Finding: TCI Dissociates Acute from Chronic

TCI shows d=0.57 for mTBI but d=-0.12 for chronic TBI. This suggests acute temporal disorganization (from recent DAI) that recovers over time — consistent with partial remyelination. The gamma cascade parameters (total duration, peak time) pick up the chronic changes instead, suggesting the chronic brain produces coherent but *compressed* processing.

---

## 10. Next Steps

1. Age-controlled analysis (ANCOVA or matched subgroups)
2. Multivariate classifier (TCI + GFP recovery + gamma params + P3b)
3. Add resting-state spectral slope from ds003522 (CW's key substrate metric)
4. Add resting connectivity features (dwPLI — Thatcher-style)
5. Longitudinal analysis (sessions 2 and 3)
6. Integration into CW three-layer model and TBI phenotype detection
