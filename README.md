# Open Normative ERP

Open-source normative ERP (Event-Related Potential) database with research-grade component extraction, temporal PCA, spatial ICA, and novel ARCparam/TCI biomarkers. Sibling project to [open-normative-eeg](https://github.com/jcroall/open-normative-eeg).

This is an **open learning project** — we're building and comparing multiple extraction approaches (window-based, temporal PCA, spatial ICA, ARCparam) on the same data to determine what works best for clinical normative databases. Everything is open source with CC0 data so the methods can be inspected, reproduced, and improved by anyone.

## What This Does

Builds population-level normative distributions for ERP components from public datasets, using a three-tier extraction approach that goes beyond what commercial normative databases offer:

1. **Window-based extraction** (Luck 2014) — mean amplitude, fractional area latency, multi-channel ROI measurement
2. **Temporal PCA** (Dien 2010, Kayser & Tenke 2003) — Promax-rotated tPCA cleanly separates overlapping components like P3a/P3b
3. **ARCparam/TCI** (from Coherence Workstation) — novel impulse response metrics that capture temporal dynamics missed by traditional component analysis

Normative cells are keyed by `(age_bin, paradigm, condition, channel, component, metric)` with percentiles, confidence intervals, and prediction intervals.

## Why ARCparam?

Traditional ERP analysis asks "is P3b smaller?" — but P3b amplitude has essentially zero discriminability for TBI (d=0.22 on ds003522, consistent with Cavanagh et al. 2019).

ARCparam asks "how does the brain's overall temporal response unfold?" by fitting impulse response models to the Global Field Power waveform:

| Metric | What it measures | TBI finding |
|--------|-----------------|-------------|
| **TCI** | Temporal coherence — how organized is the response? | d=0.57 (acute TBI) |
| **GFP recovery** | When the response returns to baseline | d=0.91 (p=0.018) |
| **Gamma cascade** | Number of processing stages and duration | d=0.53 (chronic TBI) |

GFP recovery alone (AUC=0.68) outperformed P3b (AUC=0.49) and all multi-feature models. See [TBI analysis spec](docs/specs/tbi-arcparam-analysis-spec.md) for full results.

## Component Extraction Methods

### Tier 1: Window-based (per-subject, in `analyze_erp.py`)

Following Luck (2014) and Kappenman et al. (2021, ERP CORE) recommendations:

- **Mean amplitude in window** — primary metric for norms (more reliable than peak amplitude across subjects)
- **50% fractional area latency** — primary latency metric (more stable than peak latency, captures center of mass)
- **Peak amplitude and latency** — secondary, for compatibility with older norms
- **Multi-channel measurement** — all relevant channels per component (e.g., Pz, CPz, Cz, P3, P4 for P3b), not just one
- **ROI average** — cross-channel mean (reduces individual topographic variation and noise)

Components extracted: N1 (80-150ms), P2 (150-250ms), N2 (180-350ms), P3a (200-350ms), P3b (300-500ms). P3a and P3b are always separate — never collapsed into "P300".

### Tier 2: Temporal PCA (post-hoc, in `tpca_extract.py`) — Academic Standard

The gold standard for normative ERP databases (used by the HBI Database):

- PCA on the covariance matrix of averaged ERPs across all subjects
- **Promax oblique rotation** — allows correlated factors (more realistic than orthogonal rotation for ERP components)
- **Automatic factor identification** — matches factors to ERP components by peak latency and polarity
- **Per-subject factor scores** — the cleanest possible separation of overlapping components

tPCA solves the problem that P3a and P3b overlap between 300-400ms. Fixed windows mix them; tPCA separates them mathematically based on the actual variance structure in the data.

### Tier 3: Spatial ICA (post-hoc, in `spatial_ica_extract.py`) — HBI/Kropotov Method

The approach used by the HBI Database (Kropotov et al., 2009, 2011):

- Spatial ICA on the grand-average ERP (decomposes channel dimension)
- Yields **spatially independent source maps** with time courses
- Fixed spatial filters derived from grand average, applied per-subject
- Complementary to tPCA: spatial ICA enforces spatial independence, tPCA enforces temporal orthogonality

We implement this alongside tPCA so we can **compare** which decomposition gives cleaner normative distributions on the same data — a comparison that hasn't been published.

### Tier 4: ARCparam/TCI (per-subject, in `analyze_erp.py`)

Novel metrics from Coherence Workstation, not found in any other normative database:

- **TCI (Temporal Coherence Index)** — R-squared of best-fit impulse response model (alpha, gamma, or log-normal) to smoothed GFP
- **GFP recovery time** — when GFP returns to baseline+1SD after 300ms post-stimulus
- **Gamma cascade parameters** — n (processing stages), tau (time per stage), total duration, peak time
- **Arc natural frequency** — estimated resonant frequency from autocorrelation of fitted impulse response
- **Model selection** — which model shape fits best (selected by AIC)

## How This Compares to Commercial Systems

Clinical ERP normative databases exist (WinEEG/HBI, NeuroGuide, BrainDx) but are proprietary, use a single extraction method, and don't publish their methodology. Here's how we differ:

| | WinEEG/HBI (Kropotov) | NeuroGuide (Thatcher) | This project |
|--|----------------------|----------------------|-------------|
| **Component detection** | Fixed spatial ICA filters from normative grand average | Peak picking in fixed windows | 4 methods: window-based, tPCA, spatial ICA, ARCparam |
| **Per-patient adaptation** | None — rigid projection onto normative templates | None — fixed windows | Window + ARCparam adapt; sICA projection available for comparison |
| **Paradigm** | VCPT (visual GO/NOGO) only | Oddball only | Any ERP paradigm (oddball, flanker, go/nogo, etc.) |
| **Novel metrics** | None | None | TCI, GFP recovery, gamma cascade (d=0.91 for TBI) |
| **Methodology published?** | Partially (Kropotov 2011) | No | Fully open — code, data, and decisions |
| **Data** | Proprietary (~600 subjects) | Proprietary | CC0 open data (212 subjects, 1,070 planned) |
| **Reproducible?** | No | No | Yes — anyone can regenerate from source |
| **License** | Commercial ($$$) | Commercial ($$$) | Apache-2.0 (code), CC0 (data/norms) |

### Why Multiple Extraction Methods Matter

WinEEG's approach has a fundamental weakness: it projects every patient onto **fixed spatial filters** derived from healthy normative data. If a patient's brain generates components with a different spatial distribution (due to TBI, developmental disorder, or atypical anatomy), the projection suppresses exactly the pathological signals you're trying to detect. You're measuring "how normative does this look" rather than objectively measuring the component.

We avoid this by running four complementary methods:

1. **Window-based** — measures whatever is in the time window at each channel. No spatial assumptions. Works even with unusual topography.
2. **tPCA** — decomposes time, not space. Separates overlapping components temporally without assuming spatial templates.
3. **Spatial ICA** — same approach as WinEEG (included for comparison and when topography is expected to be normal). We acknowledge the limitation.
4. **ARCparam** — operates on GFP (collapsed across all channels). Completely topology-independent. Captures temporal dynamics that all spatial methods miss.

The clinical value of ARCparam is demonstrated on TBI (ds003522): GFP recovery time discriminates mTBI from controls with d=0.91, while P3b amplitude — the metric every commercial system emphasizes — gives d=0.22 (essentially nothing). See [TBI analysis](docs/specs/tbi-arcparam-analysis-spec.md) for full results.

For deeper technical comparison, see [docs/comparison.md](docs/comparison.md).

## Datasets

31 registered datasets (15,886 subjects). See `python scripts/download_dataset.py --list` for the full list with download instructions.

### CC0 Core (19 datasets, 1,863 subjects)

| Dataset | ID | N | Paradigm | Age | Clinical Groups |
|---------|-----|---|----------|-----|----------------|
| PURSUE | [ds007056](https://openneuro.org/datasets/ds007056) | 286 | Visual oddball | 18-25 | Healthy |
| ERN Flanker | [ds004883](https://openneuro.org/datasets/ds004883) | 172 | Flanker (ERN/Pe) | 18-35 | Healthy |
| Simon PD (large) | [ds004580](https://openneuro.org/datasets/ds004580) | 147 | Simon conflict | 40-80 | 98 PD + 48 ctrl |
| Isbell (ERP CORE) | [ds006018](https://openneuro.org/datasets/ds006018) | 127 | Auditory oddball | 18-30 | Healthy (ADHD scores) |
| Prob. Selection | [ds003474](https://openneuro.org/datasets/ds003474) | 122 | Probabilistic learning | 18-25 | Depression (BDI) |
| Simon Drug | [ds003518](https://openneuro.org/datasets/ds003518) | 110 | Simon conflict | 18-35 | Healthy + drug |
| TBI (UNM) | [ds003522](https://openneuro.org/datasets/ds003522) | 96 | 3-stim auditory oddball | 18-55 | 44 ctrl + 27 mTBI + 25 chronic |
| DPX TBI | [ds005114](https://openneuro.org/datasets/ds005114) | 91 | DPX cognitive control | 18-55 | mTBI + ctrl (same lab) |
| VWM TBI | [ds003523](https://openneuro.org/datasets/ds003523) | 91 | Visual working memory | 18-55 | mTBI + ctrl (same lab) |
| Young Adult | [ds006480](https://openneuro.org/datasets/ds006480) | 68 | 3-stim oddball | 18-30 | Healthy |
| Digit Span | [ds003838](https://openneuro.org/datasets/ds003838) | 65 | Working memory | 18-35 | Healthy |
| Code Reading | [ds004771](https://openneuro.org/datasets/ds004771) | 61 | N400 code reading | 18-35 | Healthy |
| Simon PD (small) | [ds003509](https://openneuro.org/datasets/ds003509) | 56 | Simon conflict | 50-80 | 28 PD + 28 ctrl |
| Parkinson's | [ds003490](https://openneuro.org/datasets/ds003490) | 50 | 3-stim auditory oddball | 48-84 | 25 PD + 25 ctrl |
| THINGS RSVP | [ds003825](https://openneuro.org/datasets/ds003825) | 50 | Object recognition | 18-35 | Healthy |
| Aging | [ds002893](https://openneuro.org/datasets/ds002893) | 49 | Dual oddball | 20-73 | Healthy |
| Mobile Oddball | [ds003620](https://openneuro.org/datasets/ds003620) | 44 | Auditory oddball | 18-39 | Healthy |
| Nencki | [ds004621](https://openneuro.org/datasets/ds004621) | 42 | 3-stim oddball + MSIT | 21-27 | Healthy |

### Open-Source Compatible (CC-BY-SA)

| Dataset | N | Paradigm | Notes |
|---------|---|----------|-------|
| ERP CORE | 40 | 6 paradigms (N170, MMN, N2pc, N400, P3, ERN) | The canonical reference dataset (Kappenman & Luck 2021) |

### Restricted (Institutional DUA)

| Dataset | N | Notes |
|---------|---|-------|
| HBN-EEG | ~2,500 | Pediatric, CC-BY-SA EEG + DUA for diagnoses |
| ABCD | ~8,000 | Different paradigms (MID, SST, N-back) |
| B-SNIP | ~1,500 | Schizophrenia/bipolar, auditory oddball |

## Installation

```bash
python3.10 -m venv .venv
source .venv/bin/activate
pip install -e ".[datasets,analysis,dev]"
```

## Pipeline

### Step 1: Download data

```bash
python scripts/download_nencki.py ~/Data/ERP/nencki/
python scripts/download_isbell.py ~/Data/ERP/isbell/
python scripts/download_tbi.py ~/Data/ERP/tbi/
```

### Step 2: QC (optional but recommended)

```bash
.venv/bin/python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc -j 4
.venv/bin/python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc -j 4
.venv/bin/python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc -j 4
```

### Step 3: Analyze (preprocessing + component extraction + ARCparam)

```bash
# Nencki (50 Hz line noise — Poland)
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/nencki/ \
    -o ./nencki_output --task oddball --line-freq 50 -j 4

# Isbell (60 Hz — US)
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/isbell/ \
    -o ./isbell_output --task auditoryoddball -j 4

# TBI session 1
.venv/bin/python scripts/analyze_erp.py ~/Data/ERP/tbi/ \
    -o ./tbi_output --session 1 -j 4
```

Each script has checkpoint/resume — safe to interrupt and restart. Produces per-subject JSONs with all metrics, plus group analysis, figures, and report.

Preprocessing pipeline: bandpass filter (0.1-40 Hz) -> notch filter -> resample (256 Hz) -> average re-reference -> bad channel detection/interpolation -> ASR (cutoff=20) -> ICA (PICARD + ICLabel)

### Step 4: Component decomposition (post-processing)

```bash
# Temporal PCA (academic standard — Dien 2010)
.venv/bin/python scripts/tpca_extract.py ./nencki_output/ --all-conditions
.venv/bin/python scripts/tpca_extract.py ./isbell_output/ --all-conditions

# Spatial ICA (HBI/Kropotov method)
.venv/bin/python scripts/spatial_ica_extract.py ./nencki_output/ --all-conditions
.venv/bin/python scripts/spatial_ica_extract.py ./isbell_output/ --all-conditions
```

Both decomposition methods run on the same saved evoked waveforms and write per-subject scores back to the JSONs. Running both lets us compare which gives better normative distributions.

### Step 5: Build normative database

```bash
# Combine healthy datasets
.venv/bin/python scripts/build_norms.py \
    --input ./nencki_output/subjects \
    --input ./isbell_output/subjects \
    -o ./norms_output

# Optionally add TBI controls
.venv/bin/python scripts/build_norms.py \
    --input ./nencki_output/subjects \
    --input ./isbell_output/subjects \
    --input ./tbi_output/subjects --control-group 0 \
    -o ./norms_with_tbi_controls
```

Outputs: `norms.json` (full database), `norms.csv` (flat), `subjects_flat.csv` (per-subject), `summary.md`.

### Step 6: Classification (for clinical datasets)

```bash
# TBI: control vs mTBI vs chronic
.venv/bin/python scripts/condition_classifier.py \
    ./tbi_output/ ~/Data/ERP/tbi/ -o ./tbi_classifier --skip-slope

# ADHD dimensional analysis (Isbell has ASRS scores)
.venv/bin/python scripts/condition_classifier.py \
    ./isbell_output/ ~/Data/ERP/isbell/ -o ./isbell_adhd \
    --group-col ADHD_binary --skip-slope
```

LOO-CV logistic regression comparing ARCparam vs traditional ERP feature sets. Auto-discovers group columns and available metrics.

## What the Normative Database Contains

For each `(age_bin, paradigm, condition, channel, component, metric)` cell:

**Window-based metrics:**
- Mean amplitude (primary), peak amplitude (secondary)
- 50% fractional area latency (primary), peak latency (secondary)
- Single-channel and ROI-average measurements

**tPCA metrics (Dien 2010):**
- Factor scores per component (temporally decomposed)

**Spatial ICA metrics (Kropotov 2009):**
- IC amplitudes and latencies per component (spatially decomposed)

**ARCparam metrics:**
- TCI, GFP recovery time, gamma cascade parameters (n, tau, duration)
- Arc natural frequency, model selection, residual energy

**Normative statistics:**
- N, mean, SD, percentiles (1/5/10/25/50/75/90/95/99)
- 95% confidence interval (for the mean)
- 95% prediction interval (for a new individual)
- Shapiro-Wilk normality p-value

## Documentation

- [Main Specification](docs/specs/open-normative-erp-spec.md) — pipeline architecture, metrics, normative building
- [TBI Analysis](docs/specs/tbi-arcparam-analysis-spec.md) — ARCparam vs P300 results (GFP recovery d=0.91)
- [CW Integration](docs/specs/cw-tbi-integration-spec.md) — how findings map to Coherence Workstation
- [Condition Profiling](docs/specs/arcparam-condition-profiling-spec.md) — ADHD/anxiety/depression research plan
- [Datasets](docs/datasets.md) — per-dataset details, event codes, known quirks
- [Process Log](docs/process-log.md) — decisions, lessons learned, status tracking

## Key Design Decisions

- **P3a and P3b are always separate** — never collapsed into "P300"
- **Mean amplitude is primary** — more reliable than peak for normative databases (Luck 2014)
- **tPCA for component separation** — gold standard, cleanly separates overlapping components
- **ARCparam alongside traditional metrics** — captures temporal dynamics that P300 misses
- **Filter: 0.1-40 Hz** — preserves slow ERP components (lower high-pass than resting EEG)
- **Average re-reference before ASR/ICA** — critical for .set files with DC offsets
- **Epoch rejection: 200 uV** — relaxed threshold for datasets with residual DC offset
- **AODEMR framework** — clinical staging: Arousal(N1) -> Orientation(P2,MMN) -> Detection(N2,P3a) -> Execution(P3b) -> Monitoring(ERN,Pe) -> Reorganization(N450)

## License

Apache-2.0
