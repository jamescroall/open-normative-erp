# Open Normative ERP — Specification

**Version:** 1.0
**Date:** 2026-04-05
**Status:** Draft

---

## 1. Overview

Open Normative ERP is a standalone Python package for building clinical-grade **normative ERP (Event-Related Potential) databases** from public datasets. It is the ERP sibling of [open-normative-eeg](https://github.com/jcroall/open-normative-eeg) (resting-state EEG norms) and draws its ERP analysis pipeline from [Coherence Workstation](https://github.com/jcroall/coherence-workstation).

**Goals:**
1. Build population-level ERP normative distributions from open datasets
2. Enable clinical comparison of individual ERP recordings against norms (z-scores, percentiles, severity labels)
3. Characterize TBI-related ERP deviations using the ds003522 dataset
4. Port Coherence Workstation's TCI/ARCparam and AODEMR framework to an open, reproducible implementation

**Key audiences:**
- Researchers building open normative ERP databases
- Clinicians comparing patient ERPs against healthy norms
- Coherence Workstation (imports functions to guarantee pipeline consistency)

---

## 2. Project Structure

```
open-normative-erp/
├── open_normative_erp/              # Core library
│   ├── __init__.py                  # __version__ = "0.1.0"
│   ├── parameters.py                # Canonical PIPELINE_PARAMS + REPORT_PARAMS
│   ├── pipeline.py                  # Orchestrator: process_erp() → MetricsResult
│   ├── preprocessing.py             # Filter, bad channels, ASR, ICA, re-reference
│   ├── epoching.py                  # Event extraction, epoch creation, artifact rejection
│   ├── components.py                # ERP component detection (N1, P2, N2, P3a, P3b, etc.)
│   ├── gfp.py                       # Global Field Power computation
│   ├── tci.py                       # TCI/ARCparam: impulse response model fitting
│   ├── itc.py                       # Intertrial Coherence via Morlet wavelet TFR
│   ├── channels.py                  # Channel normalization and montage mapping
│   ├── normative.py                 # Build normative distributions from subjects
│   ├── compare.py                   # Compare recording against norms (z-scores, FDR)
│   ├── io.py                        # JSON/CSV I/O for norms
│   ├── aodemr.py                    # AODEMR clinical staging framework
│   ├── datasets/                    # Public dataset loaders
│   │   ├── __init__.py              # DATASETS registry dict
│   │   ├── base.py                  # Abstract DatasetLoader + SubjectRecord
│   │   ├── nencki.py                # Nencki-Symfonia ds004621
│   │   ├── isbell.py                # Isbell ds006018
│   │   └── tbi.py                   # TBI ds003522
│   └── data/                        # Pre-computed assets
│       └── component_windows.json   # Canonical time windows per component per paradigm
├── scripts/                         # CLI tools
│   ├── download_nencki.py           # Download ds004621 from OpenNeuro
│   ├── download_isbell.py           # Download ds006018 from OpenNeuro
│   ├── download_tbi.py              # Download ds003522 from OpenNeuro
│   ├── nencki_qc.py                 # QC sweep for Nencki data
│   ├── isbell_qc.py                 # QC sweep for Isbell data
│   ├── tbi_qc.py                    # QC sweep for TBI data
│   ├── build_norms.py               # Main normative database builder
│   ├── compare_recording.py         # Compare ERP recording against norms
│   ├── visualize_norms.py           # Plot normative distributions
│   ├── validate_internal.py         # Split-half, cell quality
│   ├── validate_literature.py       # Literature reference checks
│   └── validate_cross_dataset.py    # Cross-dataset consistency
├── tests/
│   ├── conftest.py                  # Synthetic ERP epoch fixtures
│   ├── test_parameters.py
│   ├── test_preprocessing.py
│   ├── test_epoching.py
│   ├── test_components.py
│   ├── test_gfp.py
│   ├── test_tci.py
│   ├── test_itc.py
│   ├── test_normative.py
│   ├── test_compare.py
│   └── test_aodemr.py
├── docs/
│   ├── specs/
│   │   └── open-normative-erp-spec.md   # This document
│   ├── datasets.md                       # Per-dataset documentation
│   └── process-log.md                    # Living process/lessons-learned log
├── pyproject.toml
├── CLAUDE.md
├── README.md
├── LICENSE                          # Apache-2.0
└── .gitignore
```

---

## 3. Datasets

### 3.1 Nencki-Symfonia (ds004621)

| Field | Value |
|-------|-------|
| **OpenNeuro ID** | [ds004621](https://openneuro.org/datasets/ds004621) |
| **License** | CC0 |
| **Subjects** | 42 healthy young adults |
| **Channels** | 62 (BrainProducts, 10-10 montage) |
| **Line frequency** | 50 Hz (Poland) |
| **Paradigms** | 3-stimulus oddball, MSIT+, simple reaction task (SRT), resting-state |
| **ERP components** | N1, N200, P3a (deviant, frontal, 200-300ms), P3b (target, parietal, 300-500ms), N450 |
| **Format** | BIDS (.vhdr BrainVision) |
| **Citation** | Dzianok et al. 2022, GigaScience, doi:10.1093/gigascience/giac015 |

**3-stimulus oddball:** Standard (frequent), target (infrequent, requires response), deviant (infrequent, no response). Targets elicit P3b at parietal sites. Deviants elicit P3a at frontal sites.

**MSIT+:** Extended Multi-Source Interference Task. Congruent vs incongruent trials. Elicits N200, N450 (conflict-related negativity).

### 3.2 Isbell (ds006018)

| Field | Value |
|-------|-------|
| **OpenNeuro ID** | [ds006018](https://openneuro.org/datasets/ds006018) |
| **License** | CC0 |
| **Subjects** | 127 young adults (ages 18-30) |
| **Channels** | ERP CORE montage |
| **Line frequency** | 60 Hz (US) |
| **Paradigms** | Auditory 3-stimulus oddball, visual 3-stimulus oddball (ERP CORE protocol) |
| **ERP components** | N1, P2, N2, P3b (target, parietal) |
| **Format** | BIDS |
| **Citation** | Isbell et al. 2025, Scientific Data |

**Key feature:** Includes socioeconomic status (SES) data — childhood and adulthood indicators, educational attainment, food security, neighborhood characteristics. The largest sample size of our three datasets.

**Stimulus breakdown:** Target (10%), standard (80%), infrequent non-target (10%). P300 amplitude larger and latency longer for visual vs auditory stimuli.

### 3.3 TBI — UNM Acute mTBI (ds003522)

| Field | Value |
|-------|-------|
| **OpenNeuro ID** | [ds003522](https://openneuro.org/datasets/ds003522) |
| **License** | CC0 |
| **Subjects** | 96 (controls + sub-acute mTBI + chronic TBI) |
| **Channels** | 64 EEG + 65 misc |
| **Line frequency** | 60 Hz (US) |
| **Paradigms** | 3-stimulus auditory oddball + resting-state |
| **ERP components** | N1, P2, N2, P3a (deviant, frontal), P3b (target, parietal), MMN (deviant-standard difference) |
| **Format** | BIDS |
| **Sessions** | 3 longitudinal: ses-1 (3-14d post-injury), ses-2 (~2mo), ses-3 (~4mo) |
| **Collected** | 2016-2018, UNM Health Sciences Center |
| **Size** | 1,631 files, 25.2 GB |
| **Citation** | doi:10.1016/j.neuropsychologia.2019.107125 |

**Clinical significance:** P3b amplitude reduction is one of the most replicated ERP findings in mTBI. This dataset enables:
- Healthy control norms from the control group
- TBI deviation characterization (sub-acute vs chronic)
- Longitudinal recovery tracking across 3 sessions
- P3a/P3b dissociation analysis (attentional capture vs working memory)

### 3.4 Combined Coverage

| Metric | Nencki | Isbell | TBI | Total |
|--------|--------|--------|-----|-------|
| **Healthy subjects** | 42 | 127 | ~32 (controls) | ~201 |
| **Age range** | ~20-30 | 18-30 | mixed | 18-30+ |
| **Auditory oddball** | Yes (3-stim) | Yes (3-stim) | Yes (3-stim) | 3 datasets |
| **Visual oddball** | No | Yes | No | 1 dataset |
| **P3a** | Yes | No (2-stim) | Yes | 2 datasets |
| **P3b** | Yes | Yes | Yes | 3 datasets |
| **MSIT/conflict** | Yes | No | No | 1 dataset |
| **TBI group** | No | No | Yes | 1 dataset |

---

## 4. Pipeline Architecture

### 4.1 Overview

```
Raw EEG file (continuous)
    │
    ▼
[1] PREPROCESSING
    resample → filter (0.1–40 Hz) → bad channels → ASR → ICA → re-reference
    │
    ▼
[2] EPOCHING
    extract events → create epochs ([-0.2, 0.8]s) → baseline correction → artifact rejection
    │
    ▼  (for each condition's Evoked average)
    │
    ├─→ [3] COMPONENT DETECTION
    │     N1, P2, N2, P3a, P3b, N450, MMN per channel
    │     → peak amplitude, peak latency, mean amplitude, topography
    │
    ├─→ [4] GFP (Global Field Power)
    │     → peak amplitude, peak latency, recovery time
    │
    ├─→ [5] TCI / ARCparam
    │     smooth GFP → fit alpha/gamma/lognormal models → TCI, arc parameters
    │
    └─→ [6] ITC (Intertrial Coherence)
          single-trial TFR → phase consistency per freq/time/channel
    │
    ▼
[7] NORMATIVE BUILDING
    aggregate by (age_bin × paradigm × condition × channel × component × metric)
    → NormCell with mean, SD, percentiles, CI, PI, normality test
    │
    ▼
[8] CLINICAL COMPARISON
    process clinical recording → z-scores → FDR correction → severity labels
    → AODEMR staging → spatial cluster detection → report
```

### 4.2 Preprocessing (preprocessing.py)

Adapted from open-normative-eeg with ERP-specific filter settings:

| Parameter | EEG (resting) | ERP | Rationale |
|-----------|---------------|-----|-----------|
| High-pass | 0.5 Hz | 0.1 Hz | Preserve slow ERP components (CNV, late potentials) |
| Low-pass | 100 Hz | 40 Hz | ERP components are below 30 Hz; aggressive LP reduces noise |
| Notch | 60 Hz + harmonics | 60 Hz (US) / 50 Hz (EU) | Auto-detected by dataset loader |
| ASR cutoff | 20 | 20 | Same artifact rejection |
| ICA | PICARD extended, ICLabel | Same | Same artifact component rejection |
| Reference | Average | Average | Same |

### 4.3 Epoching (epoching.py)

```python
EPOCHING_PARAMS = {
    "tmin": -0.2,           # 200ms pre-stimulus baseline
    "tmax": 0.8,            # 800ms post-stimulus
    "baseline": (-0.2, 0.0),
    "reject": {"eeg": 100e-6},  # ±100 µV peak-to-peak rejection
    "min_epochs": 20,       # Minimum trials for reliable ERP average
    "detrend": 1,           # Linear detrend
}
```

**Event extraction:** Read from BIDS events.tsv files. Map event types (target, standard, deviant) using paradigm-specific event code mappings defined in each dataset loader.

**Difference waves:** For MMN computation, compute deviant-minus-standard difference wave after individual averaging.

### 4.4 Component Detection (components.py)

Two detection methods, both using paradigm-specific time windows:

**Method 1: Peak-in-window (default for individual subjects)**
Find the peak with correct polarity within the component's time window at specified channels. Record amplitude and latency.

**Method 2: Mean amplitude (preferred for normative building)**
Compute mean amplitude within the component window. More robust to noise, less affected by individual variation in peak morphology.

#### Component Definitions

```python
COMPONENT_WINDOWS = {
    # Sensory / early components
    "N1": {
        "tmin_ms": 80, "tmax_ms": 150,
        "polarity": "negative",
        "channels": ["Cz", "Fz", "FCz"],
        "paradigms": ["oddball_auditory", "oddball_visual", "oddball_3stim"],
        "conditions": ["target", "standard", "deviant"],
        "description": "Sensory registration, auditory cortex activation",
    },
    "P2": {
        "tmin_ms": 150, "tmax_ms": 250,
        "polarity": "positive",
        "channels": ["Cz", "Fz"],
        "paradigms": ["oddball_auditory", "oddball_visual", "oddball_3stim"],
        "conditions": ["target", "standard", "deviant"],
        "description": "Early stimulus classification",
    },
    # Attention / conflict components
    "N2": {
        "tmin_ms": 180, "tmax_ms": 350,
        "polarity": "negative",
        "channels": ["Fz", "FCz", "Cz"],
        "paradigms": ["oddball_auditory", "oddball_visual", "oddball_3stim", "msit"],
        "conditions": ["target", "deviant", "incongruent"],
        "description": "Conflict detection, response inhibition",
    },
    # P300 subtypes — CRITICAL DISTINCTION
    "P3a": {
        "tmin_ms": 200, "tmax_ms": 350,
        "polarity": "positive",
        "channels": ["Fz", "FCz", "Cz"],  # FRONTAL distribution
        "paradigms": ["oddball_3stim"],     # Only in 3-stimulus paradigms
        "conditions": ["deviant"],           # Elicited by infrequent deviants
        "description": "Bottom-up attentional capture, novelty/orienting response",
    },
    "P3b": {
        "tmin_ms": 300, "tmax_ms": 500,
        "polarity": "positive",
        "channels": ["Pz", "CPz", "Cz"],  # PARIETAL distribution
        "paradigms": ["oddball_auditory", "oddball_visual", "oddball_3stim"],
        "conditions": ["target"],            # Elicited by attended targets
        "description": "Top-down attention, working memory update, context maintenance",
    },
    # Conflict / cognitive control
    "N450": {
        "tmin_ms": 350, "tmax_ms": 550,
        "polarity": "negative",
        "channels": ["Fz", "FCz", "Cz"],
        "paradigms": ["msit"],
        "conditions": ["incongruent"],
        "description": "Conflict adaptation, cognitive control (Stroop-like interference)",
    },
    # Difference-wave components
    "MMN": {
        "tmin_ms": 100, "tmax_ms": 250,
        "polarity": "negative",
        "channels": ["Fz", "FCz"],
        "paradigms": ["oddball_3stim"],
        "conditions": ["_diff_deviant_standard"],  # Computed from difference wave
        "description": "Mismatch negativity — pre-attentive deviance detection",
    },
    # Error monitoring (if response data available)
    "ERN": {
        "tmin_ms": -50, "tmax_ms": 100,  # Response-locked, not stimulus-locked
        "polarity": "negative",
        "channels": ["Fz", "FCz", "Cz"],
        "paradigms": ["msit"],
        "conditions": ["error"],
        "description": "Error-related negativity, performance monitoring",
    },
    "Pe": {
        "tmin_ms": 200, "tmax_ms": 400,  # Response-locked
        "polarity": "positive",
        "channels": ["Pz", "CPz", "Cz"],
        "paradigms": ["msit"],
        "conditions": ["error"],
        "description": "Error positivity, conscious error awareness",
    },
}
```

#### Per-Component Metrics

For each detected component at each channel:
- **peak_amplitude** (µV) — voltage at peak latency
- **peak_latency** (ms) — time of peak within window
- **mean_amplitude** (µV) — mean voltage within component window
- **onset_latency** (ms) — 50% fractional area latency (when waveform first departs baseline)

### 4.5 Global Field Power (gfp.py)

GFP = standard deviation across all channels at each time point. Captures the overall strength of the scalp electric field regardless of topography.

```python
def compute_gfp(evoked: mne.Evoked) -> dict:
    """Compute GFP and derived metrics from an Evoked object.

    Returns:
        gfp_peak_amplitude (µV): Maximum GFP value
        gfp_peak_latency (ms): Time of GFP peak
        gfp_recovery_ms (ms): Time for GFP to return to baseline_threshold * peak
        gfp_waveform: Full GFP timecourse (for TCI input)
        gfp_times: Corresponding time axis
    """
```

**Parameters:**
- `smoothing_ms`: 20 ms Gaussian kernel (for TCI input, not for peak detection)
- `baseline_window`: [-200, -50] ms
- `recovery_threshold`: 0.5 (fraction of peak amplitude)

### 4.6 TCI / ARCparam (tci.py)

**Temporal Coherence Index** — ported from Coherence Workstation (`cw_eeg/self_coherence.py`). Fits parametric impulse response models to the smoothed GFP waveform, measuring how well the brain's ERP response conforms to a single coherent impulse response.

#### Impulse Response Models

Three candidate models, selected by AIC:

**1. Alpha function** (2 parameters: A, tau)
```
f(t) = A * (t/tau) * exp(1 - t/tau)
```
Single-exponential rise-decay. Peak at t=tau.

**2. Gamma function** (3 parameters: A, n, tau)
```
f(t) = A * t^(n-1) * exp(-t/tau) / (tau^n * Gamma(n))
```
Multi-parameter gamma distribution impulse response. More flexible shape.

**3. Log-normal function** (3 parameters: A, mu, sigma)
```
f(t) = A * (1/t) * exp(-(ln(t) - mu)^2 / (2*sigma^2))
```
Log-normal impulse response. Handles asymmetric, skewed responses.

#### Fitting Procedure

1. Compute GFP from Evoked object
2. Low-pass filter GFP with adaptive cutoff (1.5-5.0 Hz, estimated via autocorrelation)
3. Extract post-stimulus window (50-600 ms)
4. Fit all three models via `scipy.optimize.curve_fit` with physically plausible bounds
5. Compute R², AIC for each model
6. Select best model by AIC
7. Estimate natural frequency via autocorrelation of fitted curve

#### TCI Output Metrics

```python
{
    "tci": float,                    # R² of best-fit model (0-1). Higher = more coherent response.
    "best_model": str,               # "alpha" | "gamma" | "lognormal"
    "arc_peak_latency_ms": float,    # Peak of fitted impulse response curve
    "arc_amplitude_uv": float,       # Peak amplitude of fitted curve
    "arc_natural_frequency_hz": float,  # Estimated from autocorrelation of fit
    "arc_waveform": list[float],     # The fitted impulse response curve
    "residual_waveform": list[float],  # smoothed_gfp - arc_waveform
    "smoothed_gfp": list[float],     # GFP after adaptive low-pass filtering
    "smoothing_cutoff_hz": float,    # Applied low-pass cutoff
    "model_fits": {                  # Per-model comparison data
        "alpha":    {"r_squared": float, "aic": float, "params": {"A": float, "tau": float}},
        "gamma":    {"r_squared": float, "aic": float, "params": {"A": float, "n": float, "tau": float}},
        "lognormal": {"r_squared": float, "aic": float, "params": {"A": float, "mu": float, "sigma": float}},
    },
}
```

**Natural frequency estimation:** Generate the fitted impulse response at 1000 Hz over 0-2s, compute autocorrelation, find first zero crossing, natural_frequency = 1/(4 * t_zero_crossing).

#### Alternative: Hilbert Envelope Method

Also implemented as a complementary approach:
1. Bandpass-filter smoothed GFP at candidate frequencies (0.5-4.0 Hz)
2. Extract Hilbert envelope at each frequency
3. Select frequency with best R² fit to raw GFP
4. TCI = R² of winning envelope fit

#### Clinical Significance of TCI

- **High TCI (>0.7):** Brain produces a temporally coherent, well-organized ERP response. The GFP waveform is well-described by a single impulse response function.
- **Low TCI (<0.3):** Disorganized temporal response. May indicate disrupted neural timing (as in TBI, attention disorders, or neurodegenerative conditions).
- **TCI is a subject-level metric** (one value per paradigm per condition), not per-channel.

### 4.7 Intertrial Coherence (itc.py)

ITC measures phase consistency across single trials at each time-frequency point. High ITC means the brain produces a consistent phase-locked response to the stimulus.

```python
def compute_itc(epochs: mne.Epochs, freqs, n_cycles=3) -> dict:
    """Compute ITC via Morlet wavelet TFR.

    Returns per-channel ITC values at specified frequencies
    within the analysis window.
    """
```

**Parameters:**
- `freqs`: [4, 8, 12, 20, 30] Hz (theta, alpha, low-beta, beta, low-gamma)
- `n_cycles`: 3 (Morlet wavelet width)
- `time_window`: [0.0, 0.5] s post-stimulus

**Output:** Mean ITC value per channel per frequency band within the time window.

### 4.8 AODEMR Framework (aodemr.py)

The AODEMR (Arousal-Orientation-Detection-Execution-Monitoring-Reorganization) framework maps ERP components to a 6-stage clinical perturbation-response model:

| Stage | Components | Time Window | Description | Clinical Meaning |
|-------|-----------|-------------|-------------|-----------------|
| **A**rousal | N1 | 80-150ms | Initial sensory registration | Brainstem/thalamic → cortex relay intact? |
| **O**rientation | P2, MMN | 150-250ms | Attentional orientation to stimulus | Automatic deviance detection working? |
| **D**etection | N2, P3a | 180-350ms | Stimulus classification, conflict detection | Can brain detect targets and inhibit responses? |
| **E**xecution | P3b | 300-500ms | Working memory update, context maintenance | Resource allocation for task performance? |
| **M**onitoring | ERN, Pe | -50 to 400ms (response-locked) | Performance monitoring, error awareness | Self-monitoring and error correction intact? |
| **R**eorganization | N450 | 350-550ms | Conflict adaptation, cognitive control | Can brain adapt after conflict/errors? |

**Clinical utility:** Rather than reporting raw ERP component values, the AODEMR framework translates findings into a functional narrative: "Patient shows intact Arousal (normal N1) but impaired Execution (reduced P3b), suggesting difficulty with working memory update despite adequate sensory processing."

---

## 5. Metrics Taxonomy

### 5.1 Normative Database Key

Each normative cell is indexed by:
```
(age_bin, paradigm, condition, channel, component, metric)
```

**Dimensions:**
- `age_bin`: Decade bins (18-29, 30-39, ...) — note: initial datasets are mostly 18-30
- `paradigm`: "oddball_auditory", "oddball_visual", "oddball_3stim", "msit"
- `condition`: "target", "standard", "deviant", "congruent", "incongruent", "_diff_deviant_standard"
- `channel`: 19-channel 10-20 montage (Fp1, Fp2, F7, F3, Fz, F4, F8, T7, C3, Cz, C4, T8, P7, P3, Pz, P4, P8, O1, O2) or "_gfp", "_tci"
- `component`: "N1", "P2", "N2", "P3a", "P3b", "N450", "MMN", "ERN", "Pe", or "_gfp", "_tci", "_itc_{freq}Hz"
- `metric`: See below

### 5.2 Per-Component Per-Channel Metrics

| Metric | Units | Description |
|--------|-------|-------------|
| `peak_amplitude` | µV | Voltage at peak latency within component window |
| `peak_latency` | ms | Time of peak (max for positive, min for negative polarity) |
| `mean_amplitude` | µV | Mean voltage within component window |
| `onset_latency` | ms | 50% fractional area latency |

### 5.3 GFP Metrics (channel = `_gfp`)

| Metric | Units | Description |
|--------|-------|-------------|
| `gfp_peak_amplitude` | µV | Maximum GFP value |
| `gfp_peak_latency` | ms | Time of GFP peak |
| `gfp_recovery_ms` | ms | Time for GFP to return to 50% of peak |

### 5.4 TCI/ARCparam Metrics (channel = `_tci`)

| Metric | Units | Description |
|--------|-------|-------------|
| `tci` | 0-1 | R² of best-fit impulse response model |
| `arc_peak_latency_ms` | ms | Peak of fitted curve |
| `arc_amplitude_uv` | µV | Peak amplitude of fitted curve |
| `arc_natural_frequency_hz` | Hz | Estimated natural frequency |
| `alpha_r2` | 0-1 | Alpha model R² |
| `gamma_r2` | 0-1 | Gamma model R² |
| `lognormal_r2` | 0-1 | Log-normal model R² |

### 5.5 ITC Metrics (component = `_itc_{freq}Hz`)

| Metric | Units | Description |
|--------|-------|-------------|
| `itc_value` | 0-1 | Phase consistency at that frequency |

### 5.6 Condition-Difference Metrics

For paradigms with multiple conditions, difference metrics are computed:

| Metric | Description |
|--------|-------------|
| `{comp}_diff_target_standard` | Target minus standard (e.g., P3b amplitude difference) |
| `{comp}_diff_deviant_standard` | Deviant minus standard (MMN source) |
| `{comp}_diff_incongruent_congruent` | Interference effect (MSIT) |

### 5.7 NormCell Statistics

For each cell in the normative database (identical to open-normative-eeg):

```python
@dataclass
class NormCell:
    mean: float
    sd: float
    n: int
    percentiles: dict  # {1, 5, 10, 25, 50, 75, 90, 95, 99}
    log_mean: float    # For skewed metrics
    log_sd: float
    ci_lower: float    # 95% CI for population mean
    ci_upper: float
    pi_lower: float    # 95% prediction interval
    pi_upper: float
    shapiro_p: float   # Normality test (requires n ≥ 3)
```

---

## 6. QC Strategy

### 6.1 ERP-Specific QC Checks

ERP data requires QC checks beyond what resting-state EEG needs. Each dataset's QC script implements all of these:

#### Integrity Checks
- Sampling rate matches expected value
- Channel count matches expected value
- Recording duration is within acceptable range
- File loads without errors

#### Channel Quality Checks
- Missing channels (vs expected montage)
- Flat channels (variance < 0.1 µV²)
- Railed channels (|amplitude| > 500 µV for >10% of samples)
- Line noise channels (power at 50/60 Hz > 3 SD above mean)
- DC offset (|mean| > 40 µV)

#### Event Marker Checks (ERP-specific)
- Expected event codes present in events.tsv / annotations
- Event count per condition matches paradigm specification:
  - Standard: ~80% of trials
  - Target: ~10% of trials
  - Deviant: ~10% of trials (3-stimulus only)
- No duplicate or overlapping events
- Minimum event count per condition (≥20 for reliable averaging)
- Inter-trial interval within expected range

#### Epoch Quality Checks (ERP-specific)
- Trial-by-trial artifact rejection rate (flag if >40% rejected)
- Post-rejection epoch count per condition (flag if <20)
- Epoch amplitude distribution (flag outlier epochs)
- Baseline period quality (excessive drift or noise)

#### Response Data Checks (for tasks with behavioral responses)
- Response present for target trials
- Reaction time within plausible range (150-1500 ms)
- Accuracy rate (flag if <60% for oddball targets)
- Commission errors on non-target trials

#### BIDS Compliance
- events.tsv present with required columns (onset, duration, trial_type)
- channels.tsv present
- *_eeg.json sidecar with required metadata (SamplingFrequency, etc.)
- participants.tsv with age and sex

### 6.2 Verdict Logic

Each subject gets a verdict: **ready**, **review**, or **exclude**.

**Exclude** (automatic):
- File load error
- <50% of expected channels
- <1 minute duration
- >50% artifact rate
- No event markers at all
- <10 usable epochs in any required condition

**Review** (manual inspection recommended):
- Event counts deviate >20% from paradigm spec
- 20-40% artifact rejection rate
- 5+ flat/railed/noisy channels
- Missing BIDS sidecar files
- Accuracy below 70% on targets

**Ready** (no issues detected):
- All checks pass within normal ranges

### 6.3 QC Output

Each QC script produces:
- `subjects/` — Per-subject JSON result files (for resume support)
- `summary.md` — Markdown report with verdict counts, issue frequency, per-subject details
- `ready.txt` — Subject IDs that passed QC
- `excluded.txt` — Subject IDs excluded
- `qc_errors.log` — Processing errors

---

## 7. Normative Database Construction

### 7.1 Build Pipeline

```
scripts/build_norms.py
    │
    For each subject (parallel via ProcessPoolExecutor):
    │   ├── Load raw EEG from dataset loader
    │   ├── Run process_erp() for each paradigm/condition
    │   ├── Save checkpoint JSON (per-subject metrics)
    │   └── Log errors to errors.log
    │
    Aggregate checkpoints by (age_bin, paradigm, condition, channel, component, metric)
    │
    For each cell, compute NormCell:
    │   ├── Raw stats: mean, SD, percentiles
    │   ├── Log-transformed stats (for skewed metrics)
    │   ├── 95% CI for population mean
    │   ├── 95% prediction interval
    │   ├── Shapiro-Wilk normality test
    │   └── Flag low-N cells (N < 10)
    │
    Output:
        ├── norms.json (machine-readable)
        ├── norms.csv (flat format for R/Python/Excel)
        ├── subjects.csv (per-subject metrics)
        ├── subjects/ (checkpoint JSONs)
        └── run_config.json (exact parameters used)
```

### 7.2 Age Binning

Default decade bins: 18-29, 30-39, 40-49, ...

**Note:** Initial datasets (Nencki, Isbell) are predominantly young adults (18-30). The TBI dataset adds some age diversity but the control group size is limited. Early normative databases will have strongest coverage in the 18-29 bin.

### 7.3 Checkpoint/Resume

Same pattern as open-normative-eeg:
- Each subject saved immediately after processing
- Re-run skips already-completed subjects
- Supports merge mode for combining checkpoints from multiple dataset runs

---

## 8. Clinical Comparison

### 8.1 Comparison Pipeline

```python
def compare_erp(
    clinical_metrics: dict,
    norms: dict,
    age: float,
    paradigm: str,
    condition: str,
) -> ComparisonReport:
    """Compare a clinical ERP recording against normative database."""
```

### 8.2 Statistical Methods

Identical to open-normative-eeg:
- **Z-scores** (raw + log-space for skewed metrics)
- **Percentile ranks** (interpolated from stored percentiles)
- **FDR correction** (Benjamini-Hochberg, α=0.05)
- **Severity labels** (6 tiers: "Within typical limits" → "Extremely atypical")
- **Cohen's d effect sizes** + d-based severity
- **SE(z)** — standard error of z-scores (quantifies precision from sample size)
- **Spatial cluster detection** (BFS on channel adjacency graph)
- **Global pattern detection** (60%+ channels deviate in same direction)

### 8.3 AODEMR Report Integration

The comparison report includes an AODEMR summary:
- For each AODEMR stage, aggregate the z-scores of its constituent components
- Flag stages with significant deviations
- Generate clinical narrative: which processing stages are intact vs impaired

---

## 9. Validation Strategy

### 9.1 Internal Consistency (validate_internal.py)

- **Split-half reliability:** Randomly split subjects, build norms from each half, correlate means (ICC)
- **Cell quality:** Sample sizes, thin bin detection, normality tests
- **P3b target > standard:** P3b amplitude should be larger for targets than standards in every age bin (fundamental oddball effect)
- **P3a deviant > standard:** P3a should be larger for deviants in 3-stimulus paradigms

### 9.2 Literature Reference Checks (validate_literature.py)

Directional checks against established ERP findings:

1. **P3b amplitude: target > standard** — The defining feature of the oddball paradigm
2. **P3b topography: Pz > Fz** — P3b has parietal maximum
3. **P3a topography: Fz > Pz** — P3a has frontal maximum (in 3-stim paradigms)
4. **P3b latency range:** 300-500 ms for young adults
5. **N1 latency range:** 80-150 ms
6. **MMN polarity:** Negative at frontal sites (deviant - standard should be < 0 at Fz)
7. **P3b amplitude: auditory vs visual** — Visual P3b larger amplitude, longer latency (Isbell dataset)
8. **TBI P3b reduction:** TBI group P3b amplitude < control group (ds003522)
9. **N1 present for all conditions:** N1 should be detectable for targets, standards, and deviants

### 9.3 Cross-Dataset Agreement (validate_cross_dataset.py)

Compare normative distributions from independently processed datasets in overlapping age ranges:
- Nencki vs Isbell (both have young-adult oddball P3b)
- Nencki vs TBI controls (both have 3-stim oddball)
- Expect similar effect directions, flag if z-scored values from one fall outside normal range of other

---

## 10. Differences from open-normative-eeg

| Aspect | EEG (resting) | ERP |
|--------|---------------|-----|
| Input data | Continuous resting-state | Event-locked trials |
| Core transform | PSD (frequency domain) | Averaging (time domain) |
| Key modules | spectral.py, connectivity.py | components.py, gfp.py, tci.py, epoching.py |
| Normative key | (bin, condition, channel, band, metric) | (bin, paradigm, condition, channel, component, metric) |
| Conditions | eo/ec | target/standard/deviant/go/nogo/congruent/incongruent |
| Filter settings | 0.5-100 Hz | 0.1-40 Hz |
| New dimension | — | paradigm (oddball_auditory, oddball_visual, oddball_3stim, msit) |
| Unique metrics | aperiodic slope, IAF, dwPLI, PAC, GSF | TCI/ARCparam, ITC, AODEMR staging, P3a/P3b dissociation |
| Dependencies (not needed) | — | specparam, mne-connectivity, networkx |

---

## 11. Dependencies

```toml
[project]
dependencies = [
    "mne>=1.6",
    "numpy>=1.24",
    "scipy>=1.10",
    "pandas>=2.0",
    "mne-icalabel>=0.4",
    "python-picard>=0.7",
    "asrpy>=0.0.2",
    "onnxruntime>=1.16",
]
```

**Not needed** (vs open-normative-eeg): `specparam` (no aperiodic fitting), `mne-connectivity` (no dwPLI/coherence), `networkx` (no graph metrics).

---

## 12. Future Work

- **Additional datasets:** Search for more open ERP datasets to expand age range and paradigm coverage
- **Source localization:** sLORETA source estimates for ERP components (reuse open-normative-eeg infrastructure)
- **ERP connectivity:** Event-related connectivity measures (phase synchronization during ERP windows)
- **Coherence Workstation integration:** Import functions to guarantee pipeline consistency
- **TBI recovery curves:** Model P3b amplitude recovery trajectories using ds003522 longitudinal data
- **Pediatric norms:** If suitable pediatric ERP datasets become available
