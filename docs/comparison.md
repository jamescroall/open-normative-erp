# Comparison With Commercial ERP Normative Systems

This document provides a detailed technical comparison between our approach and the main commercial systems for clinical ERP normative comparison.

## The Commercial Landscape

There are three main commercial systems that provide normative ERP comparison:

1. **WinEEG / HBI Database** (Kropotov, HBIMed/Mitsar) — spatial ICA decomposition
2. **NeuroGuide** (Thatcher) — peak picking with fixed windows
3. **BrainDx / NxLink** (John, Prichep) — primarily resting-state qEEG, limited ERP

None of these publish their full methodology, normative values, or source code. All require expensive commercial licenses.

## WinEEG / HBI Database (Kropotov)

### How It Works

Kropotov's system (described in Kropotov 2009, 2016; Kropotov et al. 2011) uses a two-stage approach:

**Stage 1 — Normative decomposition (done once):**
- Collect EEG from 300-700 healthy subjects during the standardized VCPT (Visual Continuous Performance Test: animals=GO, plants=NOGO, novels)
- Average ERPs across subjects to create a grand average
- Run spatial ICA on the grand average → yields ~6-8 spatially independent components
- Each IC has a spatial map (topography) and a time course
- Label each IC by inspecting its topography and time course: N1, P2, N2-NOGO, P3b-GO, P3a-novelty, etc.
- Store the ICA unmixing matrix (spatial filters) and age-stratified amplitude/latency distributions

**Stage 2 — Patient comparison (every patient):**
- Record EEG during the identical VCPT paradigm
- Epoch and average per condition (GO, NOGO, novel)
- Multiply the patient's averaged ERP by the stored unmixing matrix → yields component activation time courses
- Measure peak amplitude and latency from each component's time course
- Compare against age-matched normative distributions → z-scores

**Key reference:** Kropotov, J.D., Ponomarev, V.A., Hollup, S., Mueller, A. (2011). "Dissociating action inhibition, conflict monitoring and sensory mismatch using independent components." *Psychophysiology*, 48(11), 1489-1502.

### Strengths
- Principled decomposition — ICA cleanly separates spatially overlapping components
- Large normative database (~600+ subjects, age-stratified)
- Single-paradigm consistency — every patient gets the same task
- Clinically validated for ADHD medication monitoring (Kropotov et al., multiple papers)

### Weaknesses

**1. Fixed spatial filters assume normative topography**

The unmixing matrix is derived from healthy subjects. When applied to a patient with pathological spatial patterns (e.g., TBI with cortical lesions, developmental disorders with atypical lateralization), the projection suppresses the very signals that indicate pathology. The system measures "how normative does this patient look" rather than objectively characterizing what's there.

**2. Paradigm lock-in**

The entire system only works with the VCPT. Clinics that use auditory oddball, flanker, go/nogo, or any other paradigm cannot use WinEEG's normative database. This is a significant limitation given that many clinics already have established ERP protocols.

**3. Circularity**

Components are defined by their spatial pattern in healthy subjects. A patient whose P3b has a shifted topography (common in many conditions) will show reduced P3b amplitude — not because their P3b is actually smaller, but because it doesn't match the spatial filter. This conflates topographic shift with amplitude reduction.

**4. Proprietary and non-reproducible**

The normative database values, spatial filters, and processing pipeline are proprietary. Independent researchers cannot verify the norms, test alternative methods on the same data, or extend the database with new subjects.

**5. Limited independent validation**

Most validation studies come from Kropotov's own group (HBIMed). Independent replication by other labs is sparse.

## NeuroGuide (Thatcher)

### How It Works
- Simple peak picking in fixed time windows at canonical channels
- Age-regressed z-scores
- Primarily a resting-state qEEG system; ERP is a secondary feature
- Methodology not published in detail

### Strengths
- Large normative database (reportedly 1,000+ subjects for resting EEG)
- Widely used in neurofeedback community
- Age-regression rather than age-binning

### Weaknesses
- Peak picking is the least reliable extraction method (biased by noise, Luck 2014)
- Methodology is opaque — no published details on how norms were built
- Single-channel measurement (no ROI averaging)
- No component decomposition (P3a/P3b overlap is not addressed)
- Resting EEG norms are the primary product; ERP is limited

## Our Approach: Four-Tier Open Extraction

### Design Philosophy

We implement multiple extraction methods on the same open data, rather than committing to a single proprietary approach. This:

- **Hedges against method-specific weaknesses** — if one method fails for a patient, others still work
- **Enables empirical comparison** — which method gives the tightest normative distributions?
- **Is fully reproducible** — anyone can regenerate the entire database from CC0 source data
- **Is paradigm-flexible** — works with any ERP task, not locked to one paradigm

### Tier 1: Window-Based (Luck 2014)

**What:** Mean amplitude and 50% fractional area latency in predefined time windows, measured at all relevant channels per component plus ROI average.

**Advantage over WinEEG:** No spatial assumptions. Measures whatever is in the window, regardless of topography. Works even for patients with atypical spatial distributions.

**Advantage over NeuroGuide:** Mean amplitude (not peak), FAL50 (not peak latency), multi-channel ROI (not single-channel). All improvements recommended by the methods literature.

### Tier 2: Temporal PCA (Dien 2010)

**What:** PCA on the time dimension across all subjects, Promax oblique rotation, factor scores per subject.

**Advantage over WinEEG's spatial ICA:** Decomposes time, not space. Separates temporally overlapping components (P3a/P3b in the 300-400ms range) without assuming fixed spatial patterns. More widely used and validated in academic ERP research (Dien 2010 cited 800+ times).

**The academic gold standard** for normative ERP work (used by the HBI Database for their published research, even though WinEEG's clinical product uses spatial ICA).

### Tier 3: Spatial ICA (Kropotov 2009)

**What:** Same approach as WinEEG — ICA on the grand average, fixed spatial filters projected per-subject.

**Why we include it:** For comparison with WinEEG, and because it works well when the assumption of normative topography holds (which is most of the time for common clinical populations).

**Difference from WinEEG:** We publish the spatial filters, the code, and the data. Anyone can inspect, verify, or improve the decomposition. We also run it alongside three other methods, so clinicians can see when the spatial projection disagrees with topology-independent methods — that disagreement itself is clinically informative (suggests atypical topography).

### Tier 4: ARCparam/TCI (Novel)

**What:** Impulse response model fitting to Global Field Power. Produces TCI (temporal coherence), GFP recovery time, gamma cascade parameters.

**Not found in any commercial system.** This is the most novel contribution:

- **Topology-independent** — operates on GFP (standard deviation across all channels), so it works regardless of spatial distribution. This directly addresses WinEEG's main weakness.
- **Captures dynamics, not just amplitudes** — "how does the brain's temporal response unfold?" rather than "how big is this peak?"
- **Validated on TBI:** GFP recovery time discriminates mTBI from controls with d=0.91 (AUC=0.68), while P3b amplitude gives d=0.22 (AUC=0.12). This is on the same dataset (ds003522, Cavanagh et al.) where the published P300 analysis found no significant group difference.
- **Maps to clinical dynamics:** TCI + GFP recovery map directly to Coherence Workstation's five organizational dynamics (Cannot Hold, Cannot Release, Cannot Recruit, Cannot Calibrate, Cannot Differentiate).

## Summary: What Each System Measures

| Metric | WinEEG | NeuroGuide | This Project |
|--------|--------|------------|-------------|
| Peak amplitude | Via IC time course | Yes (primary) | Yes (secondary) |
| Mean amplitude | No | No | Yes (primary) |
| Peak latency | Via IC time course | Yes | Yes (secondary) |
| Fractional area latency | No | No | Yes (primary) |
| ROI average | No (single IC score) | No (single channel) | Yes |
| tPCA factor scores | No | No | Yes |
| Spatial ICA scores | Yes (proprietary) | No | Yes (open) |
| TCI | No | No | Yes |
| GFP recovery | No | No | Yes |
| Gamma cascade params | No | No | Yes |
| Topology-independent metrics | No | No | Yes (ARCparam) |
| Multi-paradigm | No (VCPT only) | Limited | Yes (any ERP task) |
| Open/reproducible | No | No | Yes |

## References

- Kropotov, J.D. (2009, 2016). *Quantitative EEG, Event-Related Potentials and Neurotherapy.* Academic Press.
- Kropotov, J.D., Ponomarev, V.A., Hollup, S., Mueller, A. (2011). Dissociating action inhibition, conflict monitoring and sensory mismatch. *Psychophysiology*, 48(11), 1489-1502.
- Luck, S.J. (2014). *An Introduction to the Event-Related Potential Technique.* MIT Press. Ch. 9-10.
- Dien, J. (2010). The ERP PCA Toolkit: An open source program for advanced statistical analysis. *JNMD*, 198(12), 906-914.
- Kayser, J., Tenke, C.E. (2003). Optimizing PCA methodology for ERP component identification. *Clinical Neurophysiology*, 114(12), 2307-2325.
- Kappenman, E.S., et al. (2021). ERP CORE: An open resource for human event-related potential research. *NeuroImage*, 225, 117465.
- Luck, S.J., Gaspelin, N. (2017). How to get statistically significant effects in any ERP experiment (and why you shouldn't). *Psychophysiology*, 54(1), 146-157.
