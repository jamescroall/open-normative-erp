# HBN (Healthy Brain Network) — Data Use Agreement Notes

## Overview

The Healthy Brain Network (HBN) is the single most valuable dataset for ARCparam condition profiling: ~2,500 subjects aged 5-21 with 128-channel EEG, 3-stim visual oddball, and full psychiatric diagnoses (ADHD, anxiety, depression, ASD, OCD, etc.).

The EEG data is on OpenNeuro (ds005505+) under CC-BY-SA-4.0. The phenotypic/diagnostic data requires a separate DUA from the Child Mind Institute.

## Two-Layer Access

| Data | Where | License | Access |
|------|-------|---------|--------|
| EEG recordings | OpenNeuro ds005505-ds005515 | CC-BY-SA-4.0 | Open download, no approval needed |
| Phenotypic data (diagnoses, demographics, clinical measures) | LORIS/COINS portal | DUA required | Apply at https://redcap.link/HBN_DUA |

**Without DUA:** Can download and process all EEG, run ARCparam on all subjects, build general normative distributions. Cannot group by diagnosis.

**With DUA:** Can link EEG results to ADHD, anxiety, depression, ASD diagnoses. Enables the condition profiling research plan.

## DUA Terms (Rev. August 2024)

### Application
- **URL:** https://redcap.link/HBN_DUA
- **Fee:** None
- **Approval time:** Up to 3 weeks
- **Duration:** 7 years from approval
- **Signatories required:** PI + authorized institutional official
- **Non-transferable:** Collaborators at different organizations need separate DUAs

### What You CAN Do
- Process EEG data through our pipeline (analyze_erp.py, tPCA, sICA, ARCparam)
- Link with phenotypic data for condition profiling research
- Publish research results (must acknowledge CMI, email CMIDataUsage@childmind.org before publishing)
- Use data from commercial-consent subjects in commercial products

### What You CANNOT Do
- Redistribute the raw Biobank Data (individual subject data)
- Re-identify subjects or attempt to establish individual identities
- Share data with anyone not covered by your DUA
- Use data outside the approved scope of work (must amend DUA if scope changes)
- Use in CMI-sponsored data science competitions
- Imply CMI endorses your project or commercial product

### Commercial Use
**Not a blanket ban — per-subject consent flag.** The phenotypic data includes a `Commercial_Use` column in the Basic_Demos instrument:
- `Commercial_Use = "Yes"` → that subject's data can be used commercially
- `Commercial_Use = "No"` → cannot be used commercially

For a normative database: filter to commercial-consent subjects before building norms intended for commercial use.

### The Critical Gray Area: Sharing Derived Norms

The DUA prohibits redistribution of "the Biobank Data" (Section 9b) and states CMI "exclusively retains all right, title and interest in and to the Biobank Data" (Section 8).

However, the DUA **does NOT explicitly address aggregate statistical derivatives** — normative cells like "P3b mean=4.2 µV, SD=2.1, N=300, age 8-12" from which no individual subject data can be recovered.

**Our position:** Aggregate normative statistics are not "Biobank Data" as defined — they are statistical summaries that cannot identify or reconstruct any individual's data. However, the DUA is conservatively worded.

**Action required before sharing HBN-derived norms publicly:**

Email CMIDataUsage@childmind.org with this request:

> Subject: Sharing aggregate normative statistics derived from HBN EEG data
>
> We are building an open normative ERP database (open-normative-erp) that
> aggregates EEG metrics across subjects into population-level statistics
> (means, standard deviations, percentiles by age bin). No individual
> subject data is recoverable from these aggregate statistics.
>
> May we publicly share these aggregate normative statistics derived from
> HBN EEG data? The statistics would be clearly attributed to HBN/CMI
> and distributed under CC-BY-SA-4.0 (matching the EEG data license).
>
> The normative database would be used for clinical comparison — comparing
> individual patients against population norms, similar to how growth
> charts work for pediatrics.

If they approve: HBN norms become a CC-BY-SA plugin.
If they decline: HBN is still useful for internal validation and published research, just not distributable as pre-computed norms.

## Integration With Our Pipeline

### Architecture
HBN norms are a **plugin**, not core:
- Processed by the same pipeline (analyze_erp.py → tPCA → sICA → build_norms.py)
- Stored in separate `norms_hbn.json` with `license: "CC-BY-SA-4.0"` (or `"DUA-HBN"` for phenotypic-derived norms)
- CW loads it as an optional additional norm source

### Processing Plan
```bash
# Download EEG (CC-BY-SA, no DUA needed for this part)
python scripts/download_dataset.py hbn ~/Data/ERP/hbn/

# Process — 128-ch EGI, visual oddball
python scripts/analyze_erp.py ~/Data/ERP/hbn/ -o ./hbn_output -j 4

# tPCA + sICA
python scripts/tpca_extract.py ./hbn_output/ --all-conditions
python scripts/spatial_ica_extract.py ./hbn_output/ --all-conditions

# Build norms (CC-BY-SA license)
python scripts/build_norms.py -i ./hbn_output/subjects --license CC-BY-SA-4.0 -o ./norms_hbn

# With phenotypic data (after DUA approved):
# Condition profiling — group by ADHD, anxiety, depression, ASD
python scripts/condition_classifier.py ./hbn_output/ ~/Data/ERP/hbn/ \
    -o ./hbn_adhd --group-col ADHD_Diagnosis --skip-slope
```

### What HBN Enables
1. **Pediatric norms (ages 5-21)** — our CC0 datasets are all 18+ adults
2. **Condition profiling** — test ARCparam predictions:
   - ADHD → high TCI variance ("Cannot Calibrate")
   - Anxiety → long GFP recovery ("Cannot Release")
   - Depression → long recovery, different gamma cascade ("Cannot Release" variant)
   - ASD → shifted model selection ("Cannot Differentiate")
3. **128-channel spatial resolution** — much cleaner tPCA/sICA decomposition
4. **N=2,500** — enough power to detect small effects in dimensional analyses
5. **Cross-paradigm validation** — 6 different tasks per subject

### Key References
- Alexander et al. (2017) "An open resource for transdiagnostic research in pediatric mental health." *Scientific Data* 4:170181
- HBN-EEG paper: bioRxiv 2024.10.03.615261v2
- CMI DUA template (Aug 2024): https://fcon_1000.projects.nitrc.org/indi/cmi_healthy_brain_network/File/DataUseAgreementTemplate2024b.pdf
- Access instructions: https://fcon_1000.projects.nitrc.org/indi/cmi_healthy_brain_network/Phenotypic.html
