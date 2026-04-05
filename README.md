# Open Normative ERP

Open-source normative ERP (Event-Related Potential) database builder with clinical-grade processing pipeline. Sibling project to [open-normative-eeg](https://github.com/jcroall/open-normative-eeg).

## What This Does

Builds population-level normative distributions for ERP components (N1, P2, N2, P3a, P3b, N450, MMN) from public datasets, then compares individual clinical recordings against those norms using z-scores, FDR correction, and severity labels.

Includes TCI/ARCparam (Temporal Coherence Index) ported from Coherence Workstation, and the AODEMR clinical staging framework.

## Datasets

All CC0 licensed from OpenNeuro:

| Dataset | ID | Subjects | Paradigm | Components |
|---------|-----|----------|----------|------------|
| Nencki-Symfonia | [ds004621](https://openneuro.org/datasets/ds004621) | 42 | 3-stim oddball + MSIT+ | N1, N2, P3a, P3b, N450 |
| Isbell | [ds006018](https://openneuro.org/datasets/ds006018) | 127 | Aud/vis oddball (ERP CORE) | N1, P2, N2, P3b |
| TBI (UNM) | [ds003522](https://openneuro.org/datasets/ds003522) | 96 | 3-stim aud oddball + rest | N1, P2, N2, P3a, P3b, MMN |

## Installation

```bash
python3.10 -m venv .venv
source .venv/bin/activate
pip install -e ".[datasets,dev]"
```

## Quick Start

### 1. Download Data

```bash
# Nencki
python scripts/download_nencki.py ~/Data/ERP/nencki/

# Isbell
python scripts/download_isbell.py ~/Data/ERP/isbell/

# TBI
python scripts/download_tbi.py ~/Data/ERP/tbi/
```

### 2. Run QC

```bash
python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output -j 4
python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output -j 4
python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output -j 4
```

### 3. Build Norms

```bash
python scripts/build_norms.py \
    --dataset nencki --data-dir ~/Data/ERP/nencki/ \
    --output ./norms_output/ \
    -j 4
```

### 4. Compare a Recording

```bash
python scripts/compare_recording.py \
    recording.vhdr \
    --norms ./norms_output/norms.json \
    --age 25 \
    --paradigm oddball_3stim \
    --condition target
```

## Documentation

- [Specification](docs/specs/open-normative-erp-spec.md) — full technical spec
- [Datasets](docs/datasets.md) — per-dataset details, event codes, download instructions
- [Process Log](docs/process-log.md) — decisions, lessons learned, status tracking

## Key Design Decisions

- **P3a and P3b are separate components** — never collapsed into a single "P300"
- **Filter: 0.1-40 Hz** — lower high-pass than resting EEG (0.5 Hz) to preserve slow ERP components
- **TCI/ARCparam** — fits impulse response models to GFP, measuring temporal coherence of the brain's response
- **AODEMR framework** — maps components to clinical processing stages (Arousal → Orientation → Detection → Execution → Monitoring → Reorganization)

## License

Apache-2.0
