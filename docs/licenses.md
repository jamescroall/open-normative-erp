# License Architecture

## Design Principle

**License is a first-order field in every normative cell.** Every record in the normative database carries a `license` field indicating the most restrictive license of the datasets that contributed to it. This lets consumers filter by license compatibility.

## How It Works

```
Dataset (CC0) ──┐
                 ├──> Subject JSON ──> build_norms.py ──> NormCell { license: "CC0", ... }
Dataset (CC0) ──┘

Dataset (DUA) ──> Subject JSON ──> build_norms.py ──> NormCell { license: "DUA-HBN", ... }
```

- Each dataset has a registered license in `open_normative_erp/datasets/registry.py`
- `analyze_erp.py` records the dataset name in each subject's JSON
- `build_norms.py` looks up the license from the registry and propagates it to NormCells
- If a cell combines data from multiple datasets with different licenses, the **most restrictive** license wins

## License Compatibility Rules

| Combination | Effective License | Rule |
|-------------|------------------|------|
| CC0 + CC0 | CC0 | No restrictions |
| CC0 + CC-BY | CC-BY-4.0 | Attribution required |
| CC0 + CC-BY-SA | CC-BY-SA-4.0 | ShareAlike is viral |
| CC0 + DUA-* | DUA-* | Most restrictive wins |
| Any + DUA-* | DUA-* | DUA always dominates |

## Core vs Plugins

### Core (CC0 — no restrictions)

The core normative database uses only CC0 datasets. Anyone can use, modify, and redistribute it without any restrictions. This is what ships with the open-source project.

| Dataset | ID | N | Paradigm | Age Range |
|---------|-----|---|----------|-----------|
| Nencki | ds004621 | 42 | 3-stim oddball | 21-27 |
| Isbell | ds006018 | 127 | Auditory oddball | 18-30 |
| TBI controls | ds003522 | 44 | 3-stim auditory oddball | 18-55 |
| PURSUE | ds007056 | 286 | Visual oddball P300 | 18-25 |
| ERN Flanker | ds004883 | 172 | Flanker (ERN/Pe) | 18-35 |
| Parkinson's controls | ds003490 | 25 | 3-stim auditory oddball | 48-84 |
| Aging | ds002893 | 49 | Dual oddball | 20-73 |
| SFARI | ds006780 | 136 | Multi-paradigm | 8-13 |
| Young Adult Oddball | ds006480 | 68 | 3-stim oddball | 18-30 |
| Mobile Oddball | ds003620 | 44 | Auditory oddball | 18-39 |

**Total CC0 healthy subjects: ~950+**

### Plugins (restricted license — separate distribution)

Restricted-license norms are built by the same pipeline but distributed separately. Users who have their own DUA/license agreement can regenerate from source.

| Plugin | Dataset | N | License | Access |
|--------|---------|---|---------|--------|
| `hbn` | HBN-EEG (ds005505) | ~2,500 | CC-BY-SA-4.0 + DUA | Child Mind Institute portal |
| `abcd` | ABCD Study | ~8,000 | DUA-NDA | NDA + institutional signing |
| `bsnip` | B-SNIP | ~1,500 | DUA-NDA | NDA application |

Plugin norms are stored in separate `norms_*.json` files with their license clearly marked. Consumers can merge them with core norms using `build_norms.py --input` if they hold the appropriate license.

## CLI Usage

```bash
# Build CC0-only norms (default for open distribution)
python scripts/build_norms.py \
    -i ./nencki_output/subjects \
    -i ./isbell_output/subjects \
    -o ./norms_cc0 --cc0-only

# Build norms including HBN (if you have the DUA)
python scripts/build_norms.py \
    -i ./nencki_output/subjects \
    -i ./isbell_output/subjects \
    -i ./hbn_output/subjects --license CC-BY-SA-4.0 \
    -o ./norms_with_hbn

# Override license for a custom dataset
python scripts/build_norms.py \
    -i ./my_clinic_data/subjects --license proprietary \
    -o ./my_private_norms
```

## Filtering by License

The `norms.json` output includes license metadata:

```json
{
  "version": "2.0",
  "licenses": ["CC0", "CC-BY-SA-4.0"],
  "license_note": "Each cell carries a 'license' field...",
  "cells": [
    {"license": "CC0", "age_bin": "18-24", "component": "P3b", ...},
    {"license": "CC-BY-SA-4.0", "age_bin": "8-12", "component": "P3b", ...}
  ]
}
```

Consumers can filter: `[c for c in cells if c["license"] == "CC0"]`

## For Coherence Workstation

CW can import multiple norm files and display license info to clinicians:
- Core CC0 norms: always available, no restrictions on clinical reports
- Plugin norms: available if clinic has the appropriate DUA, flagged in reports

This separation ensures clinics never accidentally use restricted data in reports they share externally.
