# Dataset Documentation

This document provides detailed technical information for each dataset used in the open-normative-erp project, including download instructions, event codes, file structure, and known quirks.

---

## 1. Nencki-Symfonia (ds004621)

### Overview

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds004621 |
| **GitHub** | https://github.com/OpenNeuroDatasets/ds004621 |
| **License** | CC0 (public domain) |
| **Citation** | Dzianok P, Antonova I, Wojciechowski J, Dreszer J, Kublik E. GigaScience 2022; doi:10.1093/gigascience/giac015 |
| **DOI** | 10.5524/100990 |
| **Subjects** | 42 healthy young adults |
| **Format** | BIDS, BrainVision (.vhdr/.vmrk/.eeg) |
| **Channels** | 62 EEG (10-10 montage, BrainProducts) |
| **Sampling rate** | 500 Hz |
| **Line frequency** | 50 Hz (recorded in Poland) |
| **Recording site** | Nencki Institute of Experimental Biology, Warsaw |

### Paradigms

**3-stimulus oddball:**
- Standard (frequent, ~80%)
- Target (infrequent, ~10%, requires button press)
- Deviant (infrequent, ~10%, no response required)
- Auditory stimuli

**MSIT+ (extended Multi-Source Interference Task):**
- Congruent trials (target digit matches position)
- Incongruent trials (target digit mismatches position)
- Elicits N200, N450 (conflict-related)

**Simple Reaction Task (SRT):**
- Control task, single stimulus type

**Resting-state:**
- Eyes-open and eyes-closed segments

### Expected ERP Components

| Paradigm | Condition | Components |
|----------|-----------|------------|
| oddball | target | N1, P2, N2, P3b (Pz, 300-500ms) |
| oddball | deviant | N1, P2, P3a (Fz, 200-350ms) |
| oddball | standard | N1, P2 |
| oddball | deviant-standard | MMN (Fz, 100-250ms) |
| msit | incongruent | N200, N450 |
| msit | congruent | N200 |

### Event Codes

Consult each subject's `*_events.tsv` BIDS sidecar for exact event codes. Expected columns: `onset`, `duration`, `trial_type`, `value`.

### File Structure

```
ds004621/
├── participants.tsv
├── participants.json
├── sub-01/
│   ├── eeg/
│   │   ├── sub-01_task-oddball_eeg.vhdr
│   │   ├── sub-01_task-oddball_eeg.vmrk
│   │   ├── sub-01_task-oddball_eeg.eeg
│   │   ├── sub-01_task-oddball_events.tsv
│   │   ├── sub-01_task-oddball_channels.tsv
│   │   ├── sub-01_task-oddball_eeg.json
│   │   ├── sub-01_task-msit_eeg.vhdr
│   │   ├── sub-01_task-msit_events.tsv
│   │   ├── sub-01_task-rest_eeg.vhdr
│   │   └── ...
│   └── ...
├── sub-02/
└── ...
```

### Download

```bash
# Via OpenNeuro CLI
openneuro download --dataset ds004621 ~/Data/ERP/nencki/

# Via AWS S3 (no credentials needed)
aws s3 sync s3://openneuro.org/ds004621 ~/Data/ERP/nencki/ --no-sign-request
```

### Known Quirks

- European 50 Hz line noise — use 50 Hz notch filter
- Relatively small N (42) — limits age binning to a single bin
- Good for validation but insufficient for standalone norms
- Already used in Coherence Workstation's ERP template library (42-subject templates for component detection)

---

## 2. Isbell (ds006018)

### Overview

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds006018 |
| **GitHub** | https://github.com/OpenNeuroDatasets/ds006018 |
| **License** | CC0 (public domain) |
| **Citation** | Isbell et al. 2025, Scientific Data |
| **Subjects** | 127 young adults (18-30 years) |
| **Format** | BIDS |
| **Channels** | ERP CORE montage |
| **Line frequency** | 60 Hz (US) |

### Paradigms

Implements the ERP CORE (Compendium of Open Resources and Experiments) protocol:

**Auditory 3-stimulus oddball:**
- Standard (80%), target (10%), infrequent non-target (10%)
- Auditory tones

**Visual 3-stimulus oddball:**
- Same ratio structure, visual stimuli

### Expected ERP Components

| Paradigm | Condition | Components |
|----------|-----------|------------|
| oddball_auditory | target | N1, P2, N2, P3b |
| oddball_auditory | standard | N1, P2 |
| oddball_visual | target | N1, P2, N2, P3b |
| oddball_visual | standard | N1, P2 |

**Key finding from the paper:** P300 amplitude is larger and latency is longer for visual vs auditory stimuli. This is a useful validation check.

### Special Features

Includes rich socioeconomic metadata:
- Childhood SES indicators
- Adulthood SES indicators
- Educational attainment
- Food security measures
- Neighborhood characteristics

This metadata is not directly used for normative building but could be valuable for research into SES effects on ERP components.

### Download

```bash
# Via OpenNeuro CLI
openneuro download --dataset ds006018 ~/Data/ERP/isbell/

# Via AWS S3 (no credentials needed)
aws s3 sync s3://openneuro.org/ds006018 ~/Data/ERP/isbell/ --no-sign-request
```

### Known Quirks

- All subjects are 18-30 — only a single age bin
- Largest sample (127) — best for building young-adult norms
- ERP CORE protocol is well-documented and widely used
- Both auditory and visual oddball — enables cross-modality validation

---

## 3. TBI — UNM Acute mTBI (ds003522)

### Overview

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds003522 |
| **License** | CC0 (public domain) |
| **Citation** | doi:10.1016/j.neuropsychologia.2019.107125 |
| **Subjects** | 96 total (controls + sub-acute mTBI + chronic TBI) |
| **Format** | BIDS |
| **Channels** | 64 EEG + 65 misc |
| **Sampling rate** | TBD (check after download) |
| **Line frequency** | 60 Hz (US, New Mexico) |
| **Recording site** | Center for Brain Recovery and Repair, UNM Health Sciences Center |
| **Collection period** | 2016-2018 |
| **Size** | 1,631 files, 25.2 GB |

### Paradigms

**3-stimulus auditory oddball:**
- Standard, target, deviant stimuli
- Same structure as Nencki oddball

**Resting-state:**
- Also included (can be cross-referenced with open-normative-eeg)

### Subject Groups

| Group | Description | Sessions |
|-------|-------------|----------|
| **Control** | Healthy matched controls | ses-1, ses-2, ses-3 |
| **Sub-acute mTBI** | 3-14 days post mild TBI | ses-1 (3-14d), ses-2 (~2mo), ses-3 (~4mo) |
| **Chronic TBI** | Long-term TBI | ses-1, ses-2, ses-3 |

### Expected ERP Components

| Condition | Components | TBI Relevance |
|-----------|------------|---------------|
| target | N1, P2, N2, P3b | **P3b amplitude reduction is the most replicated ERP finding in mTBI** |
| deviant | N1, P2, P3a | P3a may show attentional capture deficits |
| standard | N1, P2 | Baseline sensory processing |
| deviant-standard | MMN | Pre-attentive processing integrity |

### Longitudinal Design

- **ses-1:** 3-14 days post-injury (acute phase)
- **ses-2:** ~2 months post-injury (sub-acute recovery)
- **ses-3:** ~4 months post-injury (chronic/recovery)

This enables modeling of recovery trajectories. Expected pattern: P3b amplitude increases from ses-1 toward ses-3, approaching control values.

### Clinical Significance

The P3a/P3b dissociation is especially important for TBI:
- **P3b reduction** → impaired top-down attention and working memory
- **P3a preservation with P3b reduction** → bottom-up attention intact, top-down processes impaired
- **Both reduced** → widespread attentional deficit

### Download

```bash
# Via OpenNeuro CLI
openneuro download --dataset ds003522 ~/Data/ERP/tbi/

# Via AWS S3 (no credentials needed)
aws s3 sync s3://openneuro.org/ds003522 ~/Data/ERP/tbi/ --no-sign-request
```

### Known Quirks

- Large dataset (25.2 GB) — download may take significant time
- 65 misc channels need to be excluded (pick EEG only)
- Multiple sessions per subject — need to handle session dimension in loader
- Control group size is ~1/3 of total (~32 subjects) — limits normative power from controls alone
- Need to verify exact event codes from events.tsv after download
- Some subjects may be missing sessions (dropout/attrition)

---

## 4. Download Summary

All three datasets are available via OpenNeuro under **CC0 license** (public domain, no restrictions).

### Prerequisites

Install one of:
```bash
# Option A: OpenNeuro CLI (Node.js required)
npm install -g openneuro-cli

# Option B: AWS CLI (no auth needed for OpenNeuro)
pip install awscli
# or
brew install awscli
```

### Quick Download Commands

```bash
# All three datasets
mkdir -p ~/Data/ERP

# Nencki (42 subjects, ~X GB)
scripts/download_nencki.py ~/Data/ERP/nencki/

# Isbell (127 subjects, ~X GB)
scripts/download_isbell.py ~/Data/ERP/isbell/

# TBI (96 subjects, 25.2 GB)
scripts/download_tbi.py ~/Data/ERP/tbi/
```

### Post-Download: QC

After downloading, run the QC sweep before building norms:

```bash
# QC each dataset
python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output -j 4
python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output -j 4
python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output -j 4
```
