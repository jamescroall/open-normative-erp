# CW TBI Integration Specification

**Version:** 1.0
**Date:** 2026-04-05
**Status:** Draft — based on initial ds003522 findings

---

## 1. Overview

This spec describes how findings from the open-normative-erp TBI analysis integrate into Coherence Workstation's clinical framework. The goal is to incorporate ERP-derived TBI markers (TCI, GFP recovery, gamma cascade parameters) into CW's three-layer model and five organizational dynamics.

## 2. Findings to Integrate

From ds003522 analysis (N=94: 43 control, 26 mTBI, 25 chronic TBI):

| Metric | Source | d (mTBI) | d (Chronic) | CW Layer |
|--------|--------|----------|-------------|----------|
| GFP recovery time | ARCparam pipeline | 0.91 (p=0.018) | 0.87 (p=0.010) | Dynamics |
| TCI (R²) | ARCparam pipeline | 0.57 (p=0.054) | -0.12 (ns) | Dynamics |
| Gamma total duration | ARCparam model params | 0.17 (ns) | 0.53 (p=0.037) | Dynamics |
| Gamma peak time | ARCparam model params | 0.20 (ns) | 0.47 (p=0.052) | Dynamics |
| P3b amplitude | Traditional ERP | 0.22 (ns) | 0.26 (ns) | Dynamics |
| Spectral slope | Resting-state (pending) | TBD | TBD | Substrate |
| dwPLI connectivity | Resting-state (pending) | TBD | TBD | Architecture |

## 3. Mapping to CW's Three-Layer Model

### Layer 1 — Substrate (Resting State)

**Current CW metrics:**
- Spectral slope (1/f aperiodic exponent) per region
- Aperiodic vs periodic decomposition (specparam)

**Addition from this work:**
- Extract spectral slope from ds003522 resting-state data
- Verify that flattened slope co-occurs with ERP dynamics disruption
- If confirmed: slope becomes the "structural integrity check" that contextualizes the ERP findings

**Integration point:** `cw_eeg/clinical_kb.py` — the "Cortical Underarousal Pattern" and "Frontal Intermittent Delta" phenotypes already reference TBI. Add slope threshold criteria specific to the post-concussion pattern.

### Layer 2 — Architecture (Resting Connectivity)

**Current CW metrics:**
- dwPLI between hub regions per band
- Coherence, imaginary coherence
- Graph metrics (global efficiency, path length)
- Network segregation indices

**Addition from this work:**
- Extract connectivity from ds003522 resting data
- Look for focal disruption patterns (Thatcher-style)
- Reduced long-range frontal-parietal coupling

**Integration point:** `cw_eeg/connectivity.py`, connectivity consultation prompts. Post-concussion connectivity pattern: reduced integration (low global efficiency), focal disconnection at injury site.

### Layer 3 — Dynamics (ERP Perturbation Response)

**Current CW metrics:**
- TCI (R² of impulse response fit) — `cw_eeg/self_coherence.py`
- P300 amplitude/latency — `cw_eeg/erp.py`
- AODEMR staging — `cw_eeg/erp.py`, `ai_prompts.py`
- GFP peak and recovery — `cw_eeg/erp.py`
- GO/NoGo differentiation

**Additions from this work:**

1. **Elevate GFP recovery to a first-class TBI metric.** Currently computed in `erp.py` but not prominently reported. It showed the largest effect size (d=0.91) of any metric. Add to stage 3 JSON output, expert notes, and AI analysis prompts.

2. **Add gamma cascade parameters.** The fitted gamma model parameters (n=stages, tau=time constant) capture chronic TBI changes that TCI R² misses. Add `gamma_n`, `gamma_tau`, `gamma_peak_time`, `gamma_total_duration` to TCI output.

3. **TCI temporal dissociation.** TCI captures acute disorganization (d=0.57 for mTBI) but not chronic changes (d=-0.12). Gamma parameters capture chronic changes (d=0.53). Together they span the injury timeline.

**Integration points:**
- `cw_eeg/self_coherence.py` — add gamma parameter export (currently computed but not returned)
- `cw_eeg/erp.py` — ensure GFP recovery is in stage 3 output prominently
- `cw_eeg/expert_notes.py` — flag short GFP recovery + low TCI as "Cannot Hold" indicator
- `cw_eeg/ai_prompts.py` — update post-concussion analysis guidance

## 4. Mapping to Five Organizational Dynamics

### "Cannot Hold" — Primary TBI dynamic

**Definition:** Stability problem. System cannot sustain coordination under load. Shallow attractor basins.

**EEG signatures (existing):** Flattened 1/f slope, weak rest-vs-task invariance, high within-session variability.

**New ERP signatures from this work:**
- **Short GFP recovery** (<450ms, d=0.91) — response collapses back to baseline quickly because the attractor basin is shallow
- **Low TCI** (<0.65, d=0.57 for acute) — brain cannot produce a coherent, unified impulse response
- **These two together** are the "Cannot Hold" ERP fingerprint

**Mechanistic story:** DAI disrupts white matter tracts → inter-regional timing breaks down → the brain can't sustain a coordinated response to perturbation → GFP drops to baseline quickly (short recovery) → the response waveform doesn't fit a clean impulse response (low TCI).

### "Cannot Recruit" — Secondary TBI dynamic

**Definition:** Resource problem. System cannot mobilize adequate resources when demanded.

**EEG signatures (existing):** Steepened 1/f slope, flat or absent P300, weak task-related spectral shifts.

**New ERP signatures:**
- **Reduced P3b amplitude** (d=0.22, weak in between-subject comparison) — but may be more visible when combined with "Cannot Hold" indicators
- **Reduced GFP peak amplitude** (d=0.34) — global response magnitude is lower

### Chronic TBI Pattern — "Compressed Processing"

**Not clearly one of the five dynamics.** Chronic TBI shows:
- Normal TCI (coherent response — the brain has reorganized)
- But shorter gamma cascade duration (d=0.53) and peak time (d=0.47)
- Interpretation: the brain processes coherently but has *fewer stages* or *faster stages* — a compensatory compression

This might map to a **partial "Cannot Hold" recovery** — the brain regains coherence but at the cost of processing depth. The impulse response is clean but shallow.

## 5. Phenotype Engine Integration

### New phenotype: "Post-Concussion ERP Pattern"

Add to `cw_eeg/phenotypes.py`:

```python
{
    "name": "Post-Concussion ERP Pattern",
    "description": "ERP dynamics consistent with post-concussion processing disruption",
    "criteria": [
        {"feature": "gfp_recovery_ms", "operator": "<", "value": 450, "weight": 3.0},
        {"feature": "tci_target", "operator": "<", "value": 0.65, "weight": 2.0},
        {"feature": "spectral_slope", "operator": ">", "value": -1.0, "weight": 2.0},
        {"feature": "p3b_amplitude", "operator": "<", "value": 3.0, "weight": 1.0},
        {"feature": "gamma_total_duration", "operator": "<", "value": 0.7, "weight": 1.5},
    ],
    "confidence_modifiers": [
        {"condition": "concussion_history", "modifier": 1.3},
        {"condition": "slope_and_tci_agree", "modifier": 1.2},
    ],
    "organizational_dynamic": "cannot_hold",
    "related_conditions": ["mTBI", "post-concussion syndrome", "DAI"],
}
```

**Threshold rationale:**
- GFP recovery <450ms: midpoint between control mean (556ms) and mTBI mean (420ms)
- TCI <0.65: roughly 1 SD below control mean (0.74)
- Spectral slope >-1.0: flattened slope (normal is -1.0 to -1.5)
- P3b <3.0 µV: ~1 SD below control mean (4.9 µV)
- Gamma total duration <0.7s: below control mean (0.82s)

### Confidence layering

CW's confidence modifiers reward multi-layer convergence:
- Substrate (slope) + Dynamics (TCI) agree → 1.2x confidence boost
- Clinical history confirms concussion → 1.3x boost
- All three layers (slope + connectivity + ERP) agree → high confidence

## 6. AI Prompt Updates

### `ai_prompts.py` — Post-concussion analysis guidance

Update the layer priority for post-concussion:

```
Post-concussion: Essential — Slope, Connectivity, ERP (TCI + GFP Recovery + P3b).
Focus: Is the system "Cannot Hold" — does it show temporal disorganization (low TCI)
AND rapid response collapse (short GFP recovery)? If slope is also flat, the
substrate-to-dynamics chain is consistent with DAI.

Key question: Does TCI separate from P3b? If TCI is low but P3b is normal, the
disorganization is in temporal coordination, not resource recruitment — consistent
with white matter (not gray matter) injury.
```

### Expert notes flagging

In `cw_eeg/expert_notes.py`, add:

```
If GFP recovery < 450ms AND TCI < 0.65:
    Flag: "ERP dynamics show rapid response collapse with poor temporal coherence,
    consistent with a 'Cannot Hold' pattern. In post-concussion context, this
    suggests disrupted inter-regional timing from diffuse axonal injury."
```

## 7. Data Flow: open-normative-erp → CW

### Normative database path

1. Build ERP norms from Nencki + Isbell (healthy population)
2. Export as `norms.json` with NormCells for TCI, GFP recovery, P3b, gamma params
3. CW imports these norms (same pattern as open-normative-eeg)
4. CW's `compare.py` generates z-scores for a clinical ERP against the norms
5. Phenotype engine checks TBI-pattern criteria against z-scores

### Direct metric path (no norms needed)

Some metrics have natural scales:
- TCI: 0-1 (R²) — no normalization needed
- GFP recovery: milliseconds — absolute threshold works
- Gamma n: count — absolute interpretation

These can be used in the phenotype engine even before full normative databases are built.

## 8. Implementation Priority

| Task | Priority | Effort | Impact |
|------|----------|--------|--------|
| Add GFP recovery to CW stage 3 output | High | Low | Direct clinical value |
| Add gamma params to TCI output | High | Low | Already computed, just needs export |
| Update ai_prompts for post-concussion | High | Low | Improves clinical guidance |
| Add "Cannot Hold" ERP indicators to expert_notes | Medium | Medium | Automated flagging |
| Add post-concussion phenotype to phenotypes.py | Medium | Medium | Automated detection |
| Build ERP normative database (Nencki + Isbell) | Medium | High | Enables z-score comparison |
| Extract resting-state features from ds003522 | Medium | Medium | Completes three-layer picture |
| Import open-normative-erp norms into CW | Low (later) | Medium | Full integration |

## 9. Open Questions

1. **GFP recovery specificity** — does it flag depression/ADHD/fatigue equally? Need non-TBI clinical comparison data.
2. **Optimal thresholds** — current thresholds are based on N=94 from one dataset. Need validation on independent data.
3. **Chronic TBI pattern** — "compressed processing" (normal TCI + short gamma cascade) doesn't clearly map to one of the five dynamics. May need a new dynamic or a sub-pattern of "Cannot Hold."
4. **Age confound** — chronic TBI group is older (36±12 vs 28±10). Need age-controlled analysis before setting thresholds.
5. **Task dependence** — our findings are from 3-stimulus auditory oddball. Do they generalize to GO/NoGo (CW's native paradigm)?
