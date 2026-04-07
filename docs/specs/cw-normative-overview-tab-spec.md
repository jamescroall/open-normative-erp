# CW Normative Overview Tab — Specification

**Version:** 1.1
**Date:** 2026-04-07
**Status:** Proposal

## Overview

A new plugin tab in Coherence Workstation's Evoked Responses section that provides an at-a-glance normative comparison of a patient's ERP against population norms. This is the **"Overview" tab** — the first subtab a clinician sees when they click Evoked Responses, before any of the existing subtabs.

Tab order under Evoked Responses:
```
[Overview] [ERP Waveforms] [ERP Stages] [Time-Frequency] [Task Connectivity]
```

## Implementation Context

This should be built as a **CW plugin**, structured similarly to the existing Normative EEG plugin. The source data and specs live in the sibling repo `../open-normative-erp/`.

### Key Files in open-normative-erp

| File | Purpose | Plugin needs it? |
|------|---------|-----------------|
| `../open-normative-erp/norms_with_tbi_controls/norms.json` | Normative database (4,405 cells, 212 subjects, CC0, 2.9 MB) | **Yes — copy into plugin directory** |
| `../open-normative-erp/norms_with_tbi_controls/norms.csv` | Same data as flat CSV (for inspection) | No (development reference) |
| `../open-normative-erp/norms_with_tbi_controls/summary.md` | Human-readable coverage summary | No (development reference) |
| `../open-normative-erp/docs/specs/cw-normative-overview-tab-spec.md` | This spec | Reference |
| `../open-normative-erp/docs/specs/cw-tbi-integration-spec.md` | How ARCparam maps to CW's five dynamics | Reference for pattern detection |
| `../open-normative-erp/docs/comparison.md` | Why our approach vs WinEEG/NeuroGuide | Reference for AI prompts |
| `../open-normative-erp/docs/licenses.md` | License architecture (CC0 core + plugins) | Reference for license display |
| `../open-normative-erp/open_normative_erp/datasets/registry.py` | Dataset metadata registry | Reference for dataset info display |

### Plugin Setup

Copy the normative database into the plugin:
```bash
cp ../open-normative-erp/norms_with_tbi_controls/norms.json \
   plugins/normative-erp/norms/norms_cc0.json
```

The plugin structure should mirror the existing Normative EEG plugin pattern in CW.

## Design Goals

1. **Answer the clinical question first:** "What's normal, what's not, and what does it mean?"
2. **Plugin architecture:** Self-contained — reads CW's computed ERP data + loads norms.json. Does not modify existing tabs.
3. **License-aware:** Shows which normative database is being used and its license.
4. **AI-ready:** Feeds structured findings into the AI interpretation prompt.

## Data Sources

### From CW (already computed)
- Component amplitudes and latencies (N1, P2, N2, P3a, P3b) per condition per channel
- TCI (from self_coherence.py)
- GFP waveform (from erp.py)
- Patient age, paradigm name, condition labels

### From open-normative-erp (new)
- `norms.json` — normative database (4,405+ cells, CC0)
- Loaded at startup or on first access of Evoked Responses
- Indexed by (age_bin, paradigm, condition, channel, component, metric)

## Tab Layout

The tab has four sections, top to bottom:

### Section 1: Header Bar

```
┌─────────────────────────────────────────────────────────────────────┐
│ NORMATIVE OVERVIEW                    PARADIGM: Neurofield Visual   │
│                                       Oddball                       │
│ Patient: James Croall, 37y / Male     Age bin: 35-44               │
│ Norms: open-normative-erp v1.0       N=7 in age bin (⚠ limited)   │
│ License: CC0                          Total N=212                   │
└─────────────────────────────────────────────────────────────────────┘
```

Shows patient demographics, which norms are loaded, license, and coverage warning if the age bin has few subjects. This is important for clinical transparency — the clinician should always know the quality of the comparison.

Coverage indicators:
- N >= 30 in age bin: ✓ Good coverage (green)
- N = 10-29: ⚠ Limited coverage (amber)
- N = 3-9: ⚠ Minimal coverage (amber, with note)
- N < 3: ✗ Insufficient — no comparison available (red)

### Section 2: AODEMR Normative Strip

A horizontal strip showing the AODEMR stages with normative status, similar to the existing ERP Stages cascade bar but with percentile-driven coloring:

```
┌─────────────────────────────────────────────────────────────────────┐
│ AODEMR PROCESSING CASCADE                                           │
│                                                                     │
│  ┌──────┐ ┌──────┐ ┌──────┐ ┌──────┐ ┌──────┐ ┌──────┐           │
│  │  A   │ │  O   │ │  D   │ │  E   │ │  M   │ │  R   │           │
│  │N1    │ │P2    │ │N2,P3a│ │ P3b  │ │ERN,Pe│ │ N450 │           │
│  │      │ │      │ │      │ │      │ │      │ │      │           │
│  │ 42nd │ │ 57th │ │ 43rd │ │  8th │ │  --  │ │  --  │           │
│  │  ✓   │ │  ✓   │ │  ✓   │ │  ⚠  │ │ n/a  │ │ n/a  │           │
│  └──────┘ └──────┘ └──────┘ └──────┘ └──────┘ └──────┘           │
│                                                                     │
│  50ms     120ms     200ms     300ms     450ms     650ms    1000ms  │
└─────────────────────────────────────────────────────────────────────┘
```

Each stage box shows:
- Stage letter and component name(s)
- Composite percentile (average of key metrics for that stage)
- Status icon: ✓ normal (10th-90th), ⚠ borderline (5th-10th or 90th-95th), ⚠⚠ abnormal (<5th or >95th), -- not available

Color coding (background of each box):
- Green: 10th-90th percentile
- Amber: 5th-10th or 90th-95th
- Red: below 5th or above 95th
- Gray: no norm available (paradigm doesn't produce this component)

Clicking a stage box scrolls to its detail section below.

### Section 3: Component Details + ARCparam

Expandable cards for each AODEMR stage plus a Temporal Dynamics (ARCparam) card that's always expanded.

#### Component Cards (one per AODEMR stage)

```
┌─────────────────────────────────────────────────────────────────────┐
│ ▼ E — Execution (P3b, 300-500ms)                            ⚠ LOW │
│                                                                     │
│   Metric              Patient    Norm (mean±SD)    %ile    Status   │
│   ─────────────────────────────────────────────────────────────────  │
│   Mean amplitude (Pz)  1.2 µV    3.8 ± 2.1 µV    ██░░░░░░  8th ⚠ │
│   Mean amplitude (ROI) 0.8 µV    2.9 ± 1.8 µV    █░░░░░░░  5th ⚠ │
│   FAL50 (Pz)           412 ms    405 ± 35 ms      █████░░░ 58th ✓ │
│   Peak amplitude (Pz)  3.1 µV    5.2 ± 2.8 µV    ████░░░░ 23rd ✓ │
│   Peak latency (Pz)    414 ms    398 ± 42 ms      ██████░░ 65th ✓ │
│                                                                     │
│   Norm: N=43, ages 25-34, oddball/target, CC0                      │
│   Datasets: Nencki (ds004621), Isbell (ds006018), TBI (ds003522)   │
│                                                                     │
│   Note: P3b amplitude is age-dependent (r=-0.34 in norm sample).   │
│   Interpret with caution.                                          │
└─────────────────────────────────────────────────────────────────────┘
```

The percentile bars are visual — a horizontal bar where filled portion represents the patient's percentile position. Color follows the same green/amber/red scheme.

Each card includes:
- Multiple metrics per component (mean amplitude is primary, peak is secondary)
- Primary channel AND ROI average
- FAL50 alongside peak latency
- Norm metadata (N, age bin, paradigm, condition, license, datasets)
- Clinical notes where relevant (e.g., age-dependence of P3b)

Cards for stages not available for the current paradigm (e.g., M and R for oddball) show as collapsed with "Not available for this paradigm" in gray.

#### Temporal Dynamics Card (ARCparam) — Always Expanded

```
┌─────────────────────────────────────────────────────────────────────┐
│ ▼ Temporal Dynamics (ARCparam)                     Pattern: ⚠      │
│                                                                     │
│   Metric              Patient    Norm (mean±SD)    %ile    Status   │
│   ─────────────────────────────────────────────────────────────────  │
│   TCI                  0.58      0.74 ± 0.16      ███░░░░░  8th ⚠ │
│   GFP Recovery         385 ms    553 ± 161 ms     ████░░░░ 13th ⚠ │
│   GFP Peak Amplitude   4.2 µV    5.1 ± 2.3 µV    █████░░░ 35th ✓ │
│   Gamma n (stages)     2.1       2.8 ± 0.9        ████░░░░ 18th ✓ │
│   Gamma tau            0.15s     0.15 ± 0.04      █████░░░ 50th ✓ │
│   Gamma duration       0.31s     0.42 ± 0.12      ████░░░░ 15th ✓ │
│   Best model           gamma     (74% of norms use gamma)          │
│   Arc nat. frequency   0.39 Hz   0.40 ± 0.05      █████░░░ 45th ✓ │
│                                                                     │
│   ┌───────────────────────────────────────────────────┐             │
│   │          GFP Waveform with Arc Overlay             │             │
│   │                                                   │             │
│   │     ╱╲                                            │             │
│   │    ╱  ╲         patient (solid)                   │             │
│   │   ╱    ╲        normative mean (dashed)           │             │
│   │  ╱      ╲       normative ±1 SD (shaded)         │             │
│   │ ╱        ╲___                                     │             │
│   │╱              ╲____                               │             │
│   │                    ▲ patient recovery (385ms)      │             │
│   │                         ▲ norm recovery (553ms)    │             │
│   │ 0ms     200ms    400ms    600ms    800ms          │             │
│   └───────────────────────────────────────────────────┘             │
│                                                                     │
│   Detected Pattern: "Cannot Hold"                                  │
│   Evidence: Low TCI (8th %ile) + Short GFP recovery (13th %ile)   │
│                                                                     │
│   This pattern indicates difficulty sustaining coordinated          │
│   temporal processing. The brain initiates a response but cannot   │
│   maintain it through the full processing cascade.                 │
│                                                                     │
│   Note: TCI and GFP recovery are NOT age-dependent and do not     │
│   require age correction.                                          │
└─────────────────────────────────────────────────────────────────────┘
```

The GFP waveform overlay is the "money plot" — shows the patient's GFP (solid line) against the normative mean (dashed) with ±1 SD shading. The fitted arc overlay and recovery point are marked. This is the visual that tells the clinical story at a glance.

### Section 4: AI Interpretation

```
┌─────────────────────────────────────────────────────────────────────┐
│ AI Clinical Interpretation                                  ⓘ      │
│                                                                     │
│ ┌─────────────────────────────────────────────────────────────────┐ │
│ │                                                                 │ │
│ │ The ERP temporal dynamics profile shows a "Cannot Hold"         │ │
│ │ pattern, characterized by:                                      │ │
│ │                                                                 │ │
│ │ • GFP recovery is short (385ms, 13th percentile) — the brain's │ │
│ │   response dissipates before full processing completes          │ │
│ │ • TCI is low (0.58, 8th percentile) — the overall temporal     │ │
│ │   response is poorly organized                                  │ │
│ │ • P3b amplitude is reduced (8th percentile) — consistent with  │ │
│ │   impaired working memory updating                              │ │
│ │                                                                 │ │
│ │ This profile is most commonly associated with acute mild TBI    │ │
│ │ (effect size d=0.91 for GFP recovery). It has also been        │ │
│ │ observed in fatigue states and sleep deprivation.                │ │
│ │                                                                 │ │
│ │ The Arousal (N1), Orientation (P2), and Detection (N2/P3a)     │ │
│ │ stages are within normal limits, suggesting intact early        │ │
│ │ sensory processing with breakdown at the Execution stage.       │ │
│ │                                                                 │ │
│ │ Recommendations:                                                │ │
│ │ • Consider clinical history for recent head injury, sleep       │ │
│ │   quality, or fatigue                                           │ │
│ │ • If post-concussion is suspected, repeat in 3-6 months —      │ │
│ │   GFP recovery typically normalizes before TCI in the           │ │
│ │   recovery trajectory                                           │ │
│ │ • Compare with resting-state EEG findings (spectral slope,     │ │
│ │   connectivity) for convergent evidence                         │ │
│ │                                                                 │ │
│ │ Note: P3b amplitude is age-dependent (r=-0.34 in norms) and    │ │
│ │ should be interpreted cautiously. TCI and GFP recovery are     │ │
│ │ NOT age-dependent.                                              │ │
│ │                                                                 │ │
│ └─────────────────────────────────────────────────────────────────┘ │
│                                                                     │
│ ┌─ Clinical  ─┐ ┌─ Client  ─┐ ┌─ Story  ─┐                       │
│ │  (current)   │ │           │ │          │    ← same toggle as    │
│ └──────────────┘ └───────────┘ └──────────┘      Task Connectivity │
│                                                                     │
│ Normative database: open-normative-erp v1.0 (CC0)                  │
│ Datasets: Nencki, Isbell, TBI controls (N=212, ages 18-55)         │
│ Generated: 2026-04-06                                               │
└─────────────────────────────────────────────────────────────────────┘
```

The AI interpretation uses the same Clinical/Client/Story toggle that already exists in the Task Connectivity tab. This keeps the UX consistent.

## Pattern Detection Logic

The AI interpretation is driven by pattern detection rules. These map ARCparam profiles to CW's five organizational dynamics:

```python
patterns = {
    "Cannot Hold": {
        "criteria": [
            tci_percentile < 15,
            gfp_recovery_percentile < 15,
        ],
        "min_criteria": 2,  # both must be met
        "description": "Difficulty sustaining coordinated temporal processing",
        "associations": ["acute mild TBI", "fatigue", "sleep deprivation"],
        "evidence": "GFP recovery d=0.91 for mTBI (open-normative-erp)",
    },
    "Cannot Release": {
        "criteria": [
            gfp_recovery_percentile > 85,
            # or: tci normal but recovery long
        ],
        "min_criteria": 1,
        "description": "Difficulty disengaging from coordinated processing",
        "associations": ["anxiety", "depression (predicted)", "rumination"],
        "evidence": "Predicted from CW framework, not yet validated",
    },
    "Cannot Recruit": {
        "criteria": [
            gfp_peak_amplitude_percentile < 10,
            tci_percentile < 20,
        ],
        "min_criteria": 2,
        "description": "Insufficient engagement of coordinated processing",
        "associations": ["severe TBI", "cognitive decline", "sedation"],
        "evidence": "Predicted from CW framework",
    },
    "Cannot Calibrate": {
        "criteria": [
            # high trial-to-trial TCI variance (not yet in norms)
            # variable GFP recovery
        ],
        "description": "Inconsistent temporal processing from trial to trial",
        "associations": ["ADHD (predicted)", "attentional instability"],
        "evidence": "Predicted from CW framework, not yet validated",
    },
    "Cannot Differentiate": {
        "criteria": [
            # shifted model selection (lognormal instead of gamma)
            # abnormal arc natural frequency
        ],
        "description": "Atypical temporal processing pattern",
        "associations": ["ASD (predicted)", "developmental differences"],
        "evidence": "Predicted from CW framework, not yet validated",
    },
}
```

**Currently validated:** Only "Cannot Hold" has empirical validation (TBI study, GFP recovery d=0.91). The others are predictions from CW's theoretical framework. The AI interpretation should clearly distinguish validated findings from predictions.

## AI Prompt Template

The AI interpretation is generated by feeding structured data into a prompt. CW already has `cw_eeg/ai_prompts.py` — this extends it:

```python
NORMATIVE_ERP_PROMPT = """
You are interpreting an ERP normative comparison for a clinical EEG report.

Patient: {age}y {sex}
Paradigm: {paradigm}
Normative database: {norm_name} ({norm_license}, N={norm_n}, ages {norm_age_range})

AODEMR Stage Findings:
{aodemr_findings}

Temporal Dynamics (ARCparam):
- TCI: {tci_value} ({tci_percentile}th percentile, z={tci_z})
- GFP Recovery: {gfp_recovery_value}ms ({gfp_recovery_percentile}th percentile, z={gfp_recovery_z})
- Gamma stages: {gamma_n} ({gamma_n_percentile}th percentile)
- Gamma duration: {gamma_duration}s ({gamma_duration_percentile}th percentile)
- Best model: {best_model} ({best_model_norm_pct}% of norms use this model)

Detected pattern: {pattern_name} ({pattern_confidence})
Pattern evidence: {pattern_evidence}

Clinical context:
- TCI and GFP recovery are NOT age-dependent (validated on normative sample)
- P3b amplitude IS age-dependent (r=-0.34, p=0.025)
- "Cannot Hold" pattern validated for acute mTBI (GFP recovery d=0.91)
- Other patterns are theoretical predictions, not yet validated

Generate a {tone} interpretation covering:
1. What's normal and what's not
2. The temporal dynamics pattern and what it suggests
3. Which findings are validated vs predicted
4. Recommendations for clinical follow-up
5. What to compare with from resting-state EEG

Keep the language appropriate for a {audience}.
Do not make definitive diagnostic claims.
"""
```

The `{tone}` and `{audience}` variables correspond to the Clinical/Client/Story toggle.

## Plugin Architecture

Structured like the existing Normative EEG plugin in CW. The key difference is that this plugin registers a tab under **Evoked Responses** (named "Overview", positioned first) rather than under Baseline EEG.

```
plugins/normative-erp/
├── manifest.json               # Plugin metadata, tab registration
│                                # Tab: "Overview" under Evoked Responses, position: first
├── norms/
│   ├── norms_cc0.json          # CC0 normative database (copied from
│   │                            # ../open-normative-erp/norms_with_tbi_controls/norms.json)
│   └── norms_hbn.json          # Optional HBN norms (user provides if they have DUA)
├── src/
│   ├── NormativeOverview.tsx    # Main tab component (the "Overview" subtab)
│   ├── AodemrStrip.tsx          # AODEMR cascade with percentile coloring
│   ├── ComponentCard.tsx        # Expandable component detail card
│   ├── ArcparamCard.tsx         # Temporal dynamics card with GFP overlay
│   ├── AiInterpretation.tsx     # AI interpretation panel
│   ├── PercentileBar.tsx        # Horizontal percentile visualization
│   ├── GfpOverlayChart.tsx      # Patient vs normative GFP waveform
│   ├── normLookup.ts            # Load and index norms.json
│   ├── zScore.ts                # z-score and percentile computation
│   └── patternDetection.ts      # "Cannot Hold" etc. pattern rules
├── prompts/
│   └── normativeErp.txt         # AI prompt template
└── styles/
    └── normative.css
```

### Setup

```bash
# Copy norms from the open-normative-erp sibling repo
cp ../open-normative-erp/norms_with_tbi_controls/norms.json \
   plugins/normative-erp/norms/norms_cc0.json
```

### Plugin behavior
- Registers "Overview" as the **first subtab** under Evoked Responses (before ERP Waveforms, ERP Stages, etc.)
- Reads ERP component data from CW's existing computation pipeline (no reprocessing)
- Loads norms_cc0.json from its own plugin directory
- Computes z-scores and percentiles client-side
- Runs pattern detection logic
- Feeds findings into AI prompt
- Follows the same plugin API patterns as the Normative EEG plugin

### Reference files for implementation

When implementing in CW, these files in `../open-normative-erp/` provide context:

- **This spec:** `docs/specs/cw-normative-overview-tab-spec.md` — full tab layout, data contract, AI prompt template
- **Five dynamics mapping:** `docs/specs/cw-tbi-integration-spec.md` — pattern detection rules, phenotype criteria
- **Comparison context:** `docs/comparison.md` — why four extraction tiers, how we differ from WinEEG
- **License rules:** `docs/licenses.md` — CC0 core vs restricted plugins, how to display
- **Dataset registry:** `open_normative_erp/datasets/registry.py` — metadata for all 13 datasets
- **Norms database:** `norms_with_tbi_controls/norms.json` — the actual data to copy into plugin

## Data Contract: What CW Must Provide to the Plugin

The plugin needs access to these values from CW's ERP processing:

```typescript
interface ErpResults {
  // Patient info
  age: number;
  sex: string;
  paradigm: string;                // e.g., "oddball", "gonogo"

  // Per-condition evoked data
  conditions: {
    [conditionName: string]: {
      // Component metrics (from CW's existing extraction)
      components: {
        [componentName: string]: {  // "N1", "P2", "N2", "P3a", "P3b"
          channels: {
            [channelName: string]: {
              meanAmplitude: number;     // µV, mean in window
              peakAmplitude: number;     // µV
              peakLatency: number;       // ms
              fal50?: number;            // ms, if CW computes it
            }
          },
          roiAverage?: {
            meanAmplitude: number;
            peakAmplitude: number;
          }
        }
      },

      // ARCparam (from CW's self_coherence.py / erp.py)
      arcparam: {
        tci: number;
        gfpRecoveryMs: number | null;
        gfpPeakAmplitude: number;
        gfpPeakLatencyMs: number;
        bestModel: string;            // "alpha", "gamma", "lognormal"
        gammaN?: number;
        gammaTau?: number;
        gammaTotalDurationS?: number;
        arcNaturalFrequencyHz?: number;
      },

      // GFP waveform for overlay plot
      gfpWaveform?: number[];         // µV, full epoch
      gfpTimesMs?: number[];          // ms, matching gfpWaveform
      arcWaveform?: number[];         // fitted arc, post-stimulus
      arcTimesMs?: number[];
    }
  }
}
```

Most of this already exists in CW's ERP pipeline. The main additions needed in CW:
1. **GFP recovery time** — add to erp.py output (currently only TCI is computed)
2. **Gamma cascade parameters** — add to self_coherence.py output
3. **FAL50** — optionally add to component extraction
4. **GFP waveform arrays** — expose for the overlay chart

## Normative Lookup

```typescript
interface NormCell {
  age_bin: string;
  paradigm: string;
  condition: string;
  channel: string;
  component: string;
  metric: string;
  license: string;
  n: number;
  mean: number;
  sd: number;
  percentiles: { [key: string]: number };
  ci_lower: number;
  ci_upper: number;
  pi_lower: number;
  pi_upper: number;
  datasets: string[];
}

function lookupNorm(
  norms: NormCell[],
  age: number,
  paradigm: string,
  condition: string,
  channel: string,
  component: string,
  metric: string
): NormCell | null;

function computeZScore(value: number, cell: NormCell): number;

function computePercentile(value: number, cell: NormCell): number;
// Interpolate from cell.percentiles
```

## Paradigm Mapping

CW uses paradigm names like "Neurofield Visual Oddball". The norms use "oddball". A mapping is needed:

```typescript
const PARADIGM_MAP: Record<string, string> = {
  "Neurofield Visual Oddball": "oddball",
  "Neurofield Auditory Oddball": "oddball",
  "Visual Oddball": "oddball",
  "Auditory Oddball": "oddball",
  "Go/NoGo": "gonogo",
  "Flanker": "flanker",
  // ... extensible
};
```

Similarly, CW's condition names ("go", "nogo", "target", "standard") may need mapping to the norms' condition keys.

## Confidence and Limitations Display

The tab should always show:

1. **Norm coverage quality** — N in the patient's age bin, with color indicator
2. **Validated vs predicted** — "Cannot Hold" is validated (d=0.91); other patterns are predictions
3. **Age-dependent metrics** — flag P3b and any other metrics with known age confounds
4. **Paradigm compatibility** — warn if patient's paradigm doesn't match norms well
5. **License** — always visible, especially if restricted-license norms are included

## Future Enhancements

1. **Comparison mode** — compare two recordings from the same patient (longitudinal tracking, e.g., TBI recovery)
2. **Multiple norm databases** — toggle between CC0 core and plugin norms (HBN, ABCD)
3. **Condition profile overlay** — show where the patient falls in the TCI × GFP recovery space, overlaid with condition regions (TBI, anxiety, depression)
4. **tPCA factor scores** — add normative comparison for tPCA-derived components
5. **Report export** — generate PDF with the normative comparison for clinical records
