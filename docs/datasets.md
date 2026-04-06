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

---

## Additional CC0 Datasets

These datasets are registered in the pipeline and can be downloaded with the unified download script. All are CC0 licensed.

```bash
# List all available datasets
python scripts/download_dataset.py --list

# Download any dataset by name or ID
python scripts/download_dataset.py pursue ~/Data/ERP/pursue/
python scripts/download_dataset.py parkinsons ~/Data/ERP/parkinsons/
```

### 4. PURSUE P300 Visual Oddball (ds007056)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds007056 |
| **License** | CC0 |
| **Subjects** | 286 young adults |
| **Format** | BIDS, BrainVision (.vhdr) |
| **Channels** | 29 |
| **Paradigm** | Visual oddball (P300), ERP CORE design |
| **Line freq** | 60 Hz (USA) |
| **Sites** | 3 US universities |

**Why it matters:** Largest CC0 oddball P300 dataset available. Multi-site provides robustness. Combined with our existing data gives 400+ subjects for P3b norms.

```bash
python scripts/download_dataset.py pursue ~/Data/ERP/pursue/
python scripts/analyze_erp.py ~/Data/ERP/pursue/ -o ./pursue_output -j 4
```

### 5. ERN Flanker (ds004883)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds004883 |
| **License** | CC0 |
| **Subjects** | 172 |
| **Format** | BIDS |
| **Channels** | 128 |
| **Paradigm** | Flanker task (3 versions), error monitoring |
| **Line freq** | 60 Hz (USA) |
| **Sites** | 2 |

**Why it matters:** Error-Related Negativity (ERN) and Error Positivity (Pe) — fills the "Monitoring" stage in the AODEMR framework. 128 channels gives excellent spatial resolution for tPCA/sICA decomposition. No other CC0 dataset provides ERN norms at this scale.

```bash
python scripts/download_dataset.py ern_flanker ~/Data/ERP/ern_flanker/
python scripts/analyze_erp.py ~/Data/ERP/ern_flanker/ -o ./ern_flanker_output -j 4
```

### 6. Parkinson's Auditory Oddball (ds003490)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds003490 |
| **License** | CC0 |
| **Subjects** | 50 (25 PD + 25 controls) |
| **Format** | BIDS |
| **Channels** | 64 |
| **Paradigm** | 3-stimulus auditory oddball + resting state |
| **Age range** | 48-84 |
| **Line freq** | 60 Hz (USA) |
| **Sessions** | 2 |

**Why it matters:** Fills the older adult age gap (48-84) that our young-adult datasets miss entirely. Same 3-stim oddball paradigm as Nencki and TBI — directly comparable. PD patients enable another condition for ARCparam profiling. 25 healthy controls in the 48-84 range are immediately usable for norms.

```bash
python scripts/download_dataset.py parkinsons ~/Data/ERP/parkinsons/
python scripts/analyze_erp.py ~/Data/ERP/parkinsons/ -o ./parkinsons_output -j 4

# Build norms with older adult controls
python scripts/build_norms.py \
    -i ./nencki_output/subjects \
    -i ./isbell_output/subjects \
    -i ./parkinsons_output/subjects --control-group healthy \
    -o ./norms_with_older_adults
```

### 7. Auditory-Visual Shift / Aging (ds002893)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds002893 |
| **License** | CC0 |
| **Subjects** | 49 (19 younger + 30 older) |
| **Format** | BIDS |
| **Channels** | 33 |
| **Paradigm** | Dual-modality audio-visual oddball |
| **Age range** | 20-73 |
| **Line freq** | 60 Hz (USA) |

**Why it matters:** Bridges the young adult and older adult age ranges with a single dataset spanning 20-73. Dual-modality oddball tests cross-modal processing.

```bash
python scripts/download_dataset.py aging ~/Data/ERP/aging/
python scripts/analyze_erp.py ~/Data/ERP/aging/ -o ./aging_output -j 4
```

### 8. Young Adult Oddball + Rest (ds006480)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds006480 |
| **License** | CC0 |
| **Subjects** | 68 |
| **Format** | BIDS |
| **Channels** | 65 |
| **Paradigm** | Passive + active 3-stimulus auditory oddball, resting |
| **Age range** | 18-30 |
| **Line freq** | 50 Hz (Europe) |

**Why it matters:** Active and passive oddball in the same subjects — enables direct comparison of how paradigm type affects ARCparam. 65 channels, high density. Arousal manipulation (shock threat) condition.

```bash
python scripts/download_dataset.py young_adult_oddball ~/Data/ERP/young_adult_oddball/
python scripts/analyze_erp.py ~/Data/ERP/young_adult_oddball/ -o ./young_adult_oddball_output --line-freq 50 -j 4
```

### 9. SFARI Multi-Paradigm / Pediatric (ds006780)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds006780 |
| **License** | CC0 |
| **Subjects** | 136 children (ASD + TD + siblings) |
| **Format** | BIDS |
| **Channels** | 64 |
| **Paradigms** | ASSR, N170 (faces), beep-flash, illusory contours, motor, resting, AVSRT |
| **Age range** | 8-13 |
| **Line freq** | 60 Hz (USA) |

**Why it matters:** Only CC0 pediatric ERP dataset at scale. 7 different paradigms including face processing (N170) — a clinically important component not covered by oddball paradigms. ASD vs TD comparison enables condition profiling. Could establish pediatric ARCparam norms.

```bash
python scripts/download_dataset.py sfari ~/Data/ERP/sfari/
# Process N170 face task
python scripts/analyze_erp.py ~/Data/ERP/sfari/ -o ./sfari_output --task n170 -j 4
```

### 10. Runabout Mobile Oddball (ds003620)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds003620 |
| **License** | CC0 |
| **Subjects** | 44 |
| **Format** | BIDS |
| **Channels** | 32 |
| **Paradigm** | Auditory oddball in lab, field, and campus settings |
| **Age range** | 18-39 |
| **Line freq** | 50 Hz (Europe) |

**Why it matters:** Mobile EEG oddball — tests whether ARCparam norms generalize from lab to real-world settings. If TCI/GFP recovery is robust to recording context, this validates clinical portability.

```bash
python scripts/download_dataset.py mobile_oddball ~/Data/ERP/mobile_oddball/
python scripts/analyze_erp.py ~/Data/ERP/mobile_oddball/ -o ./mobile_oddball_output --line-freq 50 -j 4
```

---

## Restricted-License Datasets (Plugins)

These datasets require a Data Use Agreement or have ShareAlike licensing. They cannot be included in the CC0 core normative database but can be processed by the same pipeline and distributed as separate plugins.

### HBN-EEG — Healthy Brain Network (ds005505+)

| Field | Value |
|-------|-------|
| **OpenNeuro** | https://openneuro.org/datasets/ds005505 (Release 1) |
| **License** | CC-BY-SA-4.0 (EEG data). Phenotypic data requires separate DUA. |
| **Subjects** | ~2,500 with EEG across 10 releases |
| **Channels** | 128 (EGI) |
| **Paradigms** | Visual oddball (3-stim), contrast detection, sequence learning, symbol search, resting, movie |
| **Age range** | 5-21 |
| **Diagnoses** | ADHD, anxiety, depression, ASD, OCD, learning disorders (via DUA) |

**License note:** The EEG data itself is CC-BY-SA on OpenNeuro — you can download and process it, but any derived norms must also be CC-BY-SA (ShareAlike). The diagnostic labels require a separate DUA from Child Mind Institute (https://childmind.org/science/hbn/).

**Why it matters:** Largest developmental ERP dataset. 3-stim visual oddball maps to our P3a/P3b pipeline. With DUA, enables ADHD/anxiety/depression condition profiling — the primary target for ARCparam beyond TBI.

### ABCD Study

| Field | Value |
|-------|-------|
| **Access** | NDA (https://nda.nih.gov/abcd) |
| **License** | DUA-NDA (requires institutional signing official) |
| **Subjects** | ~8,000 with EEG |
| **Channels** | 64 |
| **Paradigms** | Monetary incentive delay (MID), stop-signal task (SST), emotional N-back |
| **Age range** | 9-13 (baseline) |

**License note:** Requires NDA Data Use Agreement with institutional signing official. 2-4 week approval. The paradigms are NOT oddball — would require new component definitions for reward positivity, stop-N2/P3, etc.

**Why it matters:** Largest ERP dataset in existence. Pediatric. But paradigm mismatch means significant pipeline work to support.

### B-SNIP — Bipolar-Schizophrenia Network

| Field | Value |
|-------|-------|
| **Access** | NDA (https://nda.nih.gov/) |
| **License** | DUA-NDA |
| **Subjects** | ~1,500 with EEG |
| **Channels** | 64 |
| **Paradigms** | Auditory oddball, paired-click (P50), antisaccade |
| **Age range** | 15-65 |
| **Groups** | Schizophrenia, bipolar, schizoaffective, controls, relatives |

**License note:** NDA DUA required. Auditory oddball paradigm aligns directly with our pipeline.

**Why it matters:** Clinical gold for psychosis spectrum. Same paradigm as our TBI and Nencki data. Would enable ARCparam profiling for schizophrenia/bipolar — predicted "Cannot Differentiate" pattern in CW framework.

---

## Dataset Summary

### CC0 Core (no restrictions)

| Dataset | ID | N | Paradigm | Age | Status |
|---------|-----|---|----------|-----|--------|
| Nencki | ds004621 | 42 | 3-stim oddball | 21-27 | **Processed** |
| Isbell | ds006018 | 127 | Auditory oddball | 18-30 | **Processed** |
| TBI | ds003522 | 96 | 3-stim aud. oddball | 18-55 | **Processed** |
| PURSUE | ds007056 | 286 | Visual oddball | 18-25 | Ready to download |
| ERN Flanker | ds004883 | 172 | Flanker | 18-35 | Ready to download |
| Parkinson's | ds003490 | 50 | 3-stim aud. oddball | 48-84 | Ready to download |
| Aging | ds002893 | 49 | Dual oddball | 20-73 | Ready to download |
| Young Adult | ds006480 | 68 | 3-stim oddball | 18-30 | Ready to download |
| SFARI | ds006780 | 136 | Multi-paradigm | 8-13 | Ready to download |
| Mobile Oddball | ds003620 | 44 | Auditory oddball | 18-39 | Ready to download |
| **TOTAL CC0** | | **1,070** | | **8-84** | |

### Restricted (plugins)

| Dataset | N | License | Status |
|---------|---|---------|--------|
| HBN-EEG | ~2,500 | CC-BY-SA + DUA | Need DUA for phenotypic |
| ABCD | ~8,000 | DUA-NDA | Need NDA + new paradigm support |
| B-SNIP | ~1,500 | DUA-NDA | Need NDA |
| **TOTAL restricted** | **~12,000** | | |
