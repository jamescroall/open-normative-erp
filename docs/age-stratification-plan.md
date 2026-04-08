# Age Stratification Plan for ERP Norms

## The Problem

CW's resting qEEG norms are age-stratified (per-decade bins with z-scores). CW's ERP norms are NOT — ARCparam norms are paradigm-stratified but pooled across ages, component detection uses fixed windows, and spatial priors don't shift with age.

This matters clinically:
- P300 latency increases ~1-2ms/year after age 20 (Polich 2007)
- P300 amplitude decreases ~0.1-0.2µV/year
- A 70-year-old with 390ms P300 is normal; a 20-year-old with 360ms P300 is abnormal
- Without age stratification, both get wrong z-scores

## What We Already Have (open-normative-erp)

**The architecture supports age stratification.** Every NormCell has an `age_bin` field. The norms.json is already structured as `(age_bin, paradigm, condition, channel, component, metric)`. The problem is data coverage, not architecture.

**Current age coverage (212 subjects in norms):**

| Age Bin | N | Source |
|---------|---|--------|
| 18-24 | 162 | Nencki, Isbell, TBI controls |
| 25-34 | 43 | Isbell, TBI controls |
| 35-44 | 2 | TBI controls only |
| 45-54 | 4 | TBI controls only |
| 55+ | 1 | TBI controls only |

**Expected coverage when all CC0 datasets processed (~1,863 subjects):**

| Age Bin | Expected N | Key Sources |
|---------|-----------|-------------|
| 18-24 | ~700+ | PURSUE, Isbell, Nencki, ERN Flanker, all young adult datasets |
| 25-34 | ~150+ | Isbell, TBI, Simon Drug, ERN Flanker |
| 35-44 | ~30 | TBI, DPX TBI, VWM TBI, Psychosis |
| 45-54 | ~40 | Parkinson's controls, Simon PD controls, Aging |
| 55-64 | ~30 | Parkinson's, Simon PD, Aging |
| 65-79 | ~20 | Parkinson's, Simon PD, Aging |
| 80+ | ~5 | Parkinson's (if any) |

The 18-34 range is solid. 35-44 is the weakest. 45-79 improves significantly with Parkinson's (ds003490, ds004580, ds003509) and Aging (ds002893).

## What's Validated vs What Needs Age Norms

### ARCparam metrics: Age-INDEPENDENT (validated)

Our TBI analysis confirmed:
- **TCI**: r=-0.20 with age in controls (ns) — no age correction needed
- **GFP recovery**: r=0.09 with age in controls (ns) — no age correction needed
- **Gamma cascade params**: not tested yet, but theoretically should be age-stable

**Implication:** CW's current pooled ARCparam norms (`arcparam_norms.py`) may be correct for TCI and GFP recovery. Pooling across ages gives a larger N without introducing bias.

**CAVEAT:** The age-independence finding is based on only 44 TBI controls (ages 18-55, most in 20s). N=23-38 with restricted age range has low power to detect age effects that may emerge in older adults. This conclusion MUST be re-validated once we have subjects aged 50-80 (from Parkinson's, Simon PD, Aging datasets).

**Action:**
1. Process Parkinson's, Simon PD, and Aging datasets (ages 20-84)
2. Re-run age correlation for TCI and GFP recovery across the full age range
3. If age-independent confirmed: keep pooled norms, document as clinical advantage
4. If age effects emerge: switch to age-stratified ARCparam norms
5. Validate gamma cascade params for age effects

### Traditional ERP components: Age-DEPENDENT (well-established)

- **P3b amplitude**: r=-0.34, p=0.025 in our data — CONFIRMED age-dependent
- **P3b latency**: ~1-2ms/year (Polich 2007) — ASSUMED, needs verification in our data
- **N1, P2**: relatively stable across adulthood
- **N2, P3a**: less studied, probably weak age effects

**Implication:** Component metrics MUST be age-stratified in the normative database. The norms.json already supports this — CW just needs to use the age_bin field when looking up cells.

**Action:** The CW Normative Overview plugin (spec at `docs/specs/cw-normative-overview-tab-spec.md`) already specifies age-bin lookup. Implementation needs to:
1. Get patient age → map to age bin
2. Look up norm cell for that age bin
3. If age bin has insufficient N (<10), fall back to nearest bin or show warning
4. Display coverage quality indicator

### Spatial priors and detection windows: Should be age-adjusted

CW's `spatial_priors.py` defines fixed windows (e.g., P3b: 250-700ms). These should shift with age:

| Component | Young adult (18-30) | Middle adult (35-55) | Older adult (55+) |
|-----------|--------------------|--------------------|-------------------|
| P3b | 280-450ms | 300-500ms | 330-550ms |
| N2 | 180-300ms | 200-320ms | 210-350ms |
| P3a | 200-350ms | 220-370ms | 240-390ms |
| N1 | 80-150ms | 80-160ms | 80-170ms |

**Action:** The norms database provides empirical data to derive these age-specific windows. After processing all datasets, compute grand-average peak latencies per age bin and use them to adjust spatial prior windows in CW.

## Three-Layer Implementation Plan

### Layer 1: ARCparam norms (lowest effort, highest impact)

**Status:** Already correct for TCI and GFP recovery (age-independent).

**Action:**
- Verify age-independence on larger dataset (all CC0 datasets)
- If confirmed: keep pooled norms, document as clinical advantage
- If not: add age bins to arcparam_norms.py
- Add GFP recovery and gamma cascade params to CW's ARCparam output (currently missing)

### Layer 2: Component amplitude/latency norms (medium effort)

**Status:** Architecture exists in open-normative-erp norms.json. CW doesn't consume it yet.

**Action:**
- Build norms from all CC0 datasets (process_all_cc0.sh)
- CW plugin loads norms.json and looks up by age bin
- For sparse age bins (35-44, 65+): 
  - Show coverage warning to clinician
  - Optionally fall back to adjacent bin
  - For ARCparam: use pooled norm (age-independent)
- Priority: P3b amplitude and latency (most clinically used, most age-dependent)

### Layer 3: Age-adjusted spatial priors (highest effort)

**Status:** Not started.

**Action:**
- After normative database is built with sufficient age coverage
- Compute empirical peak latency per component per age bin from norms
- Generate age-adjusted window configs for CW's spatial_priors.py
- This is a follow-up after Layers 1 and 2 are working

## Honest Assessment

| Metric | Age-stratified? | Adequate N? | Clinical risk |
|--------|:--------------:|:-----------:|--------------|
| TCI | Not needed (age-independent) | Yes (pooled) | Low |
| GFP recovery | Not needed (age-independent) | Yes (pooled) | Low |
| P3b amplitude | Yes (in norms.json) | 18-34: yes. 35+: thin | Medium |
| P3b latency | Yes (in norms.json) | 18-34: yes. 35+: thin | Medium |
| N1/P2 | Yes (in norms.json) | 18-34: yes. 35+: thin | Low (weak age effects) |
| Detection windows | No (fixed) | N/A | Low (wide windows compensate) |

**The critical gap is not architecture — it's data above age 34.** The Parkinson's, Simon PD, and Aging datasets are the highest-priority downloads to close this gap. With those processed, we'll have ~90 subjects in the 45-80 range, which is clinically usable for basic norms.

**The potential advantage:** ARCparam metrics (TCI, GFP recovery) appear age-independent based on initial data (N=44, ages 18-55). If this holds with broader age coverage, it means the most discriminative metrics (GFP recovery d=0.91 for TBI) can use the full pooled sample regardless of patient age. No other normative system would have this advantage.

**But this must be verified.** Our age-independence conclusion comes from a small sample with restricted age range. Non-significance at N=23-38 is not evidence of absence. The Parkinson's, Simon PD, and Aging datasets (ages 40-84) will provide the critical test. Until then, treat the age-independence claim as provisional.
