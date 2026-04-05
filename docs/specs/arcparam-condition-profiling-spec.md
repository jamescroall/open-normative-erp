# ARCparam Condition Profiling — Research Specification

**Version:** 1.0
**Date:** 2026-04-05
**Status:** Proposal

---

## 1. The Idea

The ERP literature for each clinical condition (ADHD, depression, anxiety, TBI, autism, etc.) consists of dozens of studies picking apart individual components at individual electrodes. This is fragmented, hard to replicate, and difficult to translate clinically.

**ARCparam could simplify this.** Instead of asking "which component is abnormal?", ask "how does the brain's overall temporal response pattern differ?" A small set of ARCparam features (TCI, GFP recovery, gamma cascade parameters, model selection) may produce distinct **temporal signatures** per condition — replacing condition-specific component analyses with a unified profiling approach.

## 2. Predicted Temporal Signatures

Based on CW's five organizational dynamics and the TBI findings:

| Condition | CW Dynamic | Predicted TCI | Predicted GFP Recovery | Predicted Gamma n | Predicted Model |
|-----------|-----------|---------------|----------------------|-------------------|-----------------|
| **TBI (acute)** | Cannot Hold | Low (~0.65) | Short (~420ms) | Normal | Gamma |
| **TBI (chronic)** | Cannot Hold (partial) | Normal | Short (~430ms) | Low (compressed) | Gamma |
| **ADHD** | Cannot Hold (variable) | High trial-to-trial variance | Variable | Normal | Variable |
| **Depression** | Cannot Release | Normal-high | Long (slow release) | Normal-high | Gamma |
| **Anxiety** | Cannot Release | High (hyper-organized) | Long (can't disengage) | High | Gamma |
| **Autism** | Cannot Calibrate | Abnormal but not low | Normal | Different pattern | Shift to lognormal? |
| **Healthy controls** | Balanced | 0.75+ | ~550ms | ~2.0 | Gamma (74%) |

**Key hypothesis:** Each condition occupies a different region in the TCI × GFP-recovery × gamma-n parameter space. A classifier trained on these features can distinguish conditions without needing condition-specific component analysis.

## 3. Available Open Datasets

### Tier 1: Best fit (ERP tasks + clinical diagnoses)

**ds005166 — Inhibitory Control Study (Go/NoGo)**
- 160 participants
- Clinical measures: ADHD (Conners CBRS), anxiety (SCARED — 5 subscales), depression (MFQ)
- Task: Go/NoGo (inhibitory control) — produces N2, P3a, P3b, ERN
- **Best candidate for ADHD/anxiety/depression profiling**
- Dimensional measures (symptom scores), not categorical diagnoses — actually better for correlational analysis

**HBN-EEG — Healthy Brain Network (ds005505-ds005515)**
- 3000+ participants, ages 5-21
- Full psychiatric diagnoses: ADHD, anxiety, depression, ASD, OCD, learning disorders, etc.
- 6 tasks: resting-state, surround suppression, movie watching, contrast change detection, sequence learning, symbol search
- **Limitation**: No oddball or Go/NoGo task — tasks are visual/perceptual, not classic ERP paradigms
- **However**: Contrast change detection and sequence learning produce evoked responses that ARCparam can analyze. The question is whether these paradigms stress the system enough to reveal condition differences
- **Massive N** compensates for weaker paradigm — even small effects are detectable

**Isbell ds006018 — ERP CORE (already in our project)**
- 127 young adults, auditory + visual oddball
- Has ADHD symptom self-report scores
- No clinical diagnoses, but dimensional ADHD measure enables correlation analysis
- Already downloaded (need to re-download)

### Tier 2: Potentially useful

**ds004627 — Adolescent Depression (CAT-D)**
- Adolescents with depression
- EEG data available
- Need to check what tasks are included

**ds005356 — Major Depression + Probabilistic Learning (MEG)**
- MEG, not EEG — different modality but similar analysis possible
- Depression diagnosis with task

### Tier 3: Large resting-state (no ERP, but slope/connectivity)

**LEMON, Dortmund** — already in open-normative-eeg, healthy adults
**MIPDB** — lifespan resting-state

## 4. Research Strategy

### Phase 1: Proof of concept with ds005166 (N=160)

This is the fastest path because:
- Go/NoGo task produces clean ERPs (N2, P3b for Go, P3a for NoGo)
- Dimensional symptom scores for ADHD, anxiety, depression
- 160 subjects — reasonable N for correlational analysis
- Single dataset, single paradigm — no cross-dataset harmonization needed

**Analysis:**
1. Download and QC ds005166
2. Run ARCparam pipeline (same as analyze_tbi.py) on Go and NoGo conditions
3. Correlate ARCparam features with ADHD, anxiety, depression symptom scores
4. Test: Do TCI, GFP recovery, gamma params correlate differently with each symptom dimension?
5. Cluster analysis: Do subjects naturally group in ARCparam feature space, and do clusters correspond to symptom profiles?

**Success criteria:**
- Different ARCparam features correlate with different symptom dimensions (e.g., GFP recovery with depression, TCI variance with ADHD, TCI level with anxiety)
- ARCparam features explain incremental variance beyond P3b amplitude

### Phase 2: Replicate and extend with HBN (N=3000)

HBN has categorical diagnoses + massive N. The tasks are different (not oddball) so this tests **paradigm generalizability** — can ARCparam profiles transfer across tasks?

1. Download HBN EEG releases (subset with active tasks)
2. Run ARCparam on contrast change detection and sequence learning tasks
3. Compare profiles across ADHD, anxiety, depression, ASD groups
4. Build multi-condition classifier

### Phase 3: Cross-condition profile atlas

Combine TBI (ds003522), ADHD/anxiety/depression (ds005166), and healthy norms (Nencki + Isbell) into a single ARCparam profile atlas:

```
                  TCI
                   |
            high   |   Anxiety
                   |   (hyper-organized)
                   |
           --------+--------  GFP Recovery
                   |
            low    |   TBI acute          Depression
                   |   (disorganized)     (can't release)
                   |
                 short              long
```

Each condition maps to a region. A new patient's ARCparam profile gets plotted in this space, showing which conditions it resembles.

## 5. What This Enables in CW

### Clinical workflow

1. Clinician records EEG (resting + ERP task)
2. CW runs ARCparam pipeline automatically
3. CW plots patient in the condition profile space
4. Report says: "Patient's temporal processing profile is most consistent with [condition], characterized by [dynamic description]"
5. This is condition-agnostic — doesn't require knowing the referral reason in advance

### Compared to current approach

| Current (per-component) | ARCparam profiling |
|------------------------|-------------------|
| 15+ individual component measures | 5-6 ARCparam features |
| Condition-specific interpretation rules | Universal profile space |
| Requires knowing which components to check | Data-driven, paradigm-flexible |
| Hard to combine across studies | Same features everywhere |
| "P3b is reduced" (what does that mean?) | "Cannot Hold pattern" (clinical meaning) |

### Integration with CW five dynamics

The ARCparam profile maps directly to CW's organizational dynamics:
- Low TCI + short recovery → Cannot Hold
- Normal TCI + long recovery → Cannot Release
- Low amplitude + low TCI → Cannot Recruit
- High variance + variable TCI → Cannot Calibrate
- Shifted model + abnormal frequency → Cannot Differentiate

## 6. Implementation Plan

| Step | Dataset | N | Task | Conditions | Priority |
|------|---------|---|------|-----------|----------|
| 1 | ds005166 | 160 | Go/NoGo | ADHD, anxiety, depression (dimensional) | High |
| 2 | ds003522 | 94 | 3-stim oddball | TBI (done) | Done |
| 3 | ds006018 (Isbell) | 127 | Auditory/visual oddball | ADHD symptoms (dimensional) | Medium |
| 4 | HBN (ds005505+) | 3000 | Various active tasks | All diagnoses | Medium-High |
| 5 | Nencki (ds004621) | 42 | 3-stim oddball + MSIT | Healthy controls | Medium |

### Scripts needed
- `scripts/download_ds005166.py` — download inhibitory control dataset
- `scripts/ds005166_qc.py` — QC for Go/NoGo data
- `scripts/analyze_conditions.py` — generalized version of analyze_tbi.py that works across datasets and condition types
- `scripts/profile_atlas.py` — builds and visualizes the cross-condition ARCparam profile space

## 7. Risks

| Risk | Mitigation |
|------|------------|
| HBN tasks may not stress the system enough for ARCparam differences | ds005166 Go/NoGo is the primary test; HBN is secondary |
| Comorbidity blurs condition boundaries | Use dimensional symptom scores, not categorical diagnoses |
| ARCparam profiles may not be paradigm-invariant | Test on multiple paradigms (oddball, Go/NoGo, sequence learning) |
| Small effects for common conditions (ADHD, anxiety) | HBN's N=3000 gives power to detect small effects |
| Overfitting with many features and conditions | Pre-register primary hypotheses, use cross-validation |

## 8. Sources

- [HBN-EEG dataset](https://neuromechanist.github.io/data/hbn/) — 3000+ subjects, 6 tasks, full diagnoses
- [ds005166 — Inhibitory Control](https://github.com/OpenNeuroDatasets/ds005166) — 160 subjects, Go/NoGo, ADHD/anxiety/depression scores
- [ds006018 — Isbell ERP CORE](https://openneuro.org/datasets/ds006018) — 127 subjects, oddball, ADHD symptoms
- [ds004627 — Adolescent Depression](https://openneuro.org/datasets/ds004627) — depression, EEG
- [HBN-EEG paper](https://www.biorxiv.org/content/10.1101/2024.10.03.615261v2) — FAIR implementation details
