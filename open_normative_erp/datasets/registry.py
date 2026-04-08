"""Dataset registry — license, metadata, and configuration for all known datasets.

Every dataset that can be processed by the pipeline is registered here with
its license, paradigm details, and known quirks. This is the single source of
truth for license information.

License is a FIRST-ORDER field — it propagates through the entire pipeline:
    analyze_erp.py → subject JSON → build_norms.py → NormCell → norms.json

Consumers of the normative database can filter by license to get only CC0
cells, or include restricted-license cells for broader coverage.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class DatasetInfo:
    """Metadata for a registered dataset."""
    id: str                     # OpenNeuro ID (e.g., "ds004621")
    name: str                   # Short name (e.g., "Nencki")
    license: str                # SPDX-like license identifier
    license_url: str            # URL to license text
    n_subjects: int             # Approximate subject count
    paradigms: list             # e.g., ["oddball", "msit"]
    age_range: str              # e.g., "21-27" or "5-21"
    channels: int               # Number of EEG channels
    line_freq: int              # Line noise frequency (50 or 60 Hz)
    country: str                # Country of collection
    url: str                    # OpenNeuro or data source URL
    notes: str = ""             # Known quirks, special handling
    requires_dua: bool = False  # Whether a DUA is needed beyond the license
    plugin: str = "core"        # "core" for CC0, or plugin name for restricted
    download_method: str = "s3" # "s3" for OpenNeuro, "osf" for OSF, "manual" for other
    osf_components: dict = field(default_factory=dict)  # OSF component IDs per paradigm


# ── CC0 Datasets (Core — no restrictions) ───────────────────────────────────

NENCKI = DatasetInfo(
    id="ds004621",
    name="Nencki-Symfonia",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=42,
    paradigms=["oddball", "msit", "srt", "rest"],
    age_range="21-27",
    channels=62,
    line_freq=50,
    country="Poland",
    url="https://openneuro.org/datasets/ds004621",
    notes="3-stim oddball. Event codes: S5=standard, S6=target, S7=deviant.",
)

ISBELL = DatasetInfo(
    id="ds006018",
    name="Isbell (ERP CORE paradigms)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=127,
    paradigms=["auditoryoddball", "visualoddball", "flanker", "visualsearch"],
    age_range="18-30",
    channels=27,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds006018",
    notes="ERP CORE paradigms. Has ADHD_binary and ASRS scores. "
          "13 subjects lack auditory oddball. Ages are grouped ('18 to 22').",
)

TBI = DatasetInfo(
    id="ds003522",
    name="UNM TBI",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=96,
    paradigms=["ThreeStimAuditoryOddball"],
    age_range="18-55",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003522",
    notes="Controls (N=44) + mTBI (N=27) + chronic TBI (N=25). "
          ".set files have huge DC offsets — must re-reference before ASR/ICA. "
          "3 sessions (longitudinal), session 1 analyzed. "
          "Event codes: S200=standard, S201=novel, S202=target.",
)

PURSUE = DatasetInfo(
    id="ds007056",
    name="PURSUE P300 Visual Oddball",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=286,
    paradigms=["visualoddball"],
    age_range="18-25",
    channels=29,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds007056",
    notes="3 university sites. ERP CORE P300 paradigm design. "
          "Largest CC0 oddball dataset available.",
)

ERN_FLANKER = DatasetInfo(
    id="ds004883",
    name="ERN Flanker (Registered Report)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=172,
    paradigms=["flanker"],
    age_range="18-35",
    channels=128,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds004883",
    notes="Three flanker task versions. 128-ch. Error monitoring (ERN/Pe). "
          "Fills AODEMR 'Monitoring' stage.",
)

PARKINSONS = DatasetInfo(
    id="ds003490",
    name="Parkinson's Auditory Oddball",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=50,
    paradigms=["oddball"],
    age_range="48-84",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003490",
    notes="25 PD + 25 controls. 3-stim auditory oddball + rest. 2 sessions. "
          "Fills older adult age gap (48-84).",
)

AGING_ODDBALL = DatasetInfo(
    id="ds002893",
    name="Auditory-Visual Shift (Aging)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=49,
    paradigms=["oddball"],
    age_range="20-73",
    channels=33,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds002893",
    notes="19 younger + 30 older adults. Dual-modality oddball. "
          "Bridges young adult and older adult age ranges.",
)

YOUNG_ADULT_ODDBALL = DatasetInfo(
    id="ds006480",
    name="Young Adult Oddball + Rest",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=68,
    paradigms=["oddball"],
    age_range="18-30",
    channels=65,
    line_freq=50,
    country="Europe",
    url="https://openneuro.org/datasets/ds006480",
    notes="Passive + active 3-stim auditory oddball under control and "
          "arousal (shock threat) conditions.",
)

SFARI = DatasetInfo(
    id="ds006780",
    name="SFARI Multi-Paradigm (Pediatric)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=136,
    paradigms=["assr", "n170", "beepflash", "illusory", "motor", "rest"],
    age_range="8-13",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds006780",
    notes="ASD + TD + sibling children. 7 paradigms including face "
          "processing (N170). Pediatric norms potential.",
)

MOBILE_ODDBALL = DatasetInfo(
    id="ds003620",
    name="Runabout Mobile Oddball",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=44,
    paradigms=["oddball"],
    age_range="18-39",
    channels=32,
    line_freq=50,
    country="Europe",
    url="https://openneuro.org/datasets/ds003620",
    notes="Auditory oddball in lab, field, and campus settings. Mobile EEG.",
)


# ── Restricted-License Datasets (Plugins) ───────────────────────────────────

HBN = DatasetInfo(
    id="ds005505",
    name="Healthy Brain Network (HBN-EEG)",
    license="CC-BY-SA-4.0",
    license_url="https://creativecommons.org/licenses/by-sa/4.0/",
    n_subjects=2500,
    paradigms=["visualoddball", "contrast_detection", "sequence_learning",
               "symbol_search", "rest", "movie"],
    age_range="5-21",
    channels=128,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds005505",
    notes="EEG data is CC-BY-SA on OpenNeuro. Phenotypic data (diagnoses) "
          "requires separate DUA from Child Mind Institute. "
          "ADHD, anxiety, depression, ASD diagnoses available with DUA.",
    requires_dua=True,
    plugin="hbn",
)

ABCD = DatasetInfo(
    id="ABCD",
    name="ABCD Study",
    license="DUA-NDA",
    license_url="https://nda.nih.gov/abcd",
    n_subjects=8000,
    paradigms=["MID", "SST", "nback"],
    age_range="9-13",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://nda.nih.gov/abcd",
    notes="Largest ERP dataset in existence. Monetary incentive delay, "
          "stop-signal, N-back. NOT oddball — needs new component definitions. "
          "Requires NDA DUA with institutional signing official.",
    requires_dua=True,
    plugin="abcd",
)

# ── New CC0 ERP Datasets ────────────────────────────────────────────────────

SIMON_PD = DatasetInfo(
    id="ds004580",
    name="Simon Conflict in Parkinson's (large)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=147,
    paradigms=["simon"],
    age_range="40-80",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds004580",
    notes="98 PD patients + 48 controls. Simon conflict task. "
          "N2, ERN, conflict-related components. 64ch BrainVision.",
)

PROB_SELECTION_DEPRESSION = DatasetInfo(
    id="ds003474",
    name="Probabilistic Selection + Depression",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=122,
    paradigms=["probabilistic_learning"],
    age_range="18-25",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003474",
    notes="Probabilistic learning/selection task. FRN (feedback-related "
          "negativity), P3. 64ch. Depression measured by BDI scores.",
)

SIMON_DRUG = DatasetInfo(
    id="ds003518",
    name="Simon Conflict + Cabergoline",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=110,
    paradigms=["simon"],
    age_range="18-35",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003518",
    notes="83 healthy + 27 drug challenge (cabergoline). Simon conflict task. "
          "N2, ERN, conflict-related components.",
)

DPX_TBI = DatasetInfo(
    id="ds005114",
    name="DPX Cognitive Control in mTBI",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=91,
    paradigms=["dpx"],
    age_range="18-55",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds005114",
    notes="Dot Probe Expectancy (DPX) task. P3b, CNV, N2. "
          "Controls + mTBI, longitudinal. Same UNM lab as ds003522. "
          "Validates ARCparam on a different paradigm in same TBI population.",
)

VWM_TBI = DatasetInfo(
    id="ds003523",
    name="Visual Working Memory in mTBI",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=91,
    paradigms=["vwm"],
    age_range="18-55",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003523",
    notes="Visual working memory + mind wandering. P3, CDA (contralateral "
          "delay activity). Controls + mTBI. Same UNM lab as ds003522. Unpublished.",
)

DIGIT_SPAN = DatasetInfo(
    id="ds003838",
    name="Digit Span Working Memory",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=65,
    paradigms=["digit_span"],
    age_range="18-35",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003838",
    notes="Modified Sternberg working memory (digit span). P3, late positive "
          "component. 64ch. Also ECG, pupillometry.",
)

CODE_READING_N400 = DatasetInfo(
    id="ds004771",
    name="Python Code Reading N400",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=61,
    paradigms=["code_reading"],
    age_range="18-35",
    channels=62,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds004771",
    notes="Code reading acceptability judgments. N400, P600. "
          "Language/semantics processing.",
)

SIMON_PD_SMALL = DatasetInfo(
    id="ds003509",
    name="Simon Conflict in Parkinson's (small)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=56,
    paradigms=["simon"],
    age_range="50-80",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003509",
    notes="28 PD + 28 controls. Simon conflict. N2, ERN.",
)

THINGS_RSVP = DatasetInfo(
    id="ds003825",
    name="THINGS RSVP Object Recognition",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=50,
    paradigms=["rsvp"],
    age_range="18-35",
    channels=64,
    line_freq=60,
    country="Germany",
    url="https://openneuro.org/datasets/ds003825",
    notes="RSVP with 1,854 object concepts (22,248 images). "
          "N1, P1, N170, N400. 10 Hz presentation.",
)

# ── CC-BY-SA Datasets (compatible with open-source plugin) ──────────────────

ERP_CORE = DatasetInfo(
    id="ERP-CORE",
    name="ERP CORE (Kappenman/Luck)",
    license="CC-BY-SA-4.0",
    license_url="https://creativecommons.org/licenses/by-sa/4.0/",
    n_subjects=40,
    paradigms=["n170", "mmn", "n2pc", "n400", "p3", "ern"],
    age_range="18-30",
    channels=30,
    line_freq=60,
    country="USA",
    url="https://osf.io/thsqg/",
    notes="THE reference ERP dataset. 6 paradigms per subject: N170 (faces), "
          "MMN (auditory), N2pc (visual search), N400 (words), P3 (oddball), "
          "ERN (flanker). CC-BY-SA on OSF, not OpenNeuro. 30ch, .set format. "
          "Kappenman & Luck (2021) NeuroImage. "
          "Download with: pip install osfclient && osf -p <component> clone",
    requires_dua=False,
    plugin="erp_core",
    download_method="osf",
    osf_components={
        "n170": "pfde9",
        "p3": "etdkz",
        "n400": "29xpq",
        "lrp": "28e6c",
        "n2pc": "yefrq",
        "ern": "q6gwp",
        "mmn": "5q4xs",
    },
)

# ── Clinical Datasets (Open Access — No Institutional DUA) ──────────────────

TDBRAIN = DatasetInfo(
    id="TDBRAIN",
    name="TDBRAIN (Brainclinics)",
    license="open-DUA",
    license_url="https://synapse.org/TDBRAIN",
    n_subjects=1274,
    paradigms=["rest"],
    age_range="5-89",
    channels=26,
    line_freq=50,
    country="Netherlands",
    url="https://synapse.org/TDBRAIN",
    notes="Largest open psychiatric EEG dataset. 1,274 patients: MDD (426), "
          "ADHD (271), SMC (119), OCD (75), anxiety, addiction, trauma/stress, "
          "personality disorders. DSM-5 diagnoses. Resting-state only (no ERP). "
          "Register on Synapse or ORCID at brainclinics.com/resources. "
          "No institutional affiliation required.",
    requires_dua=False,
    plugin="tdbrain",
)

ASZED = DatasetInfo(
    id="ASZED-153",
    name="ASZED Schizophrenia (Zenodo)",
    license="CC-BY-4.0",
    license_url="https://creativecommons.org/licenses/by/4.0/",
    n_subjects=153,
    paradigms=["oddball", "mmn", "assr", "rest"],
    age_range="18-65",
    channels=16,
    line_freq=50,
    country="Nigeria",
    url="https://zenodo.org/records/14178398",
    notes="76 schizophrenia patients + 77 healthy controls from two Nigerian "
          "sites. Has auditory oddball (MMN) — runs through our pipeline. "
          "CC-BY license (attribution required, no ShareAlike). "
          "Direct download from Zenodo, no registration needed.",
    requires_dua=False,
    plugin="core",
)

ADHD_CHILDREN_IEEE = DatasetInfo(
    id="IEEE-ADHD",
    name="ADHD Children EEG (IEEE)",
    license="open-access",
    license_url="https://ieee-dataport.org/open-access/eeg-data-adhd-control-children",
    n_subjects=121,
    paradigms=["visual_attention"],
    age_range="7-12",
    channels=19,
    line_freq=50,
    country="Iran",
    url="https://ieee-dataport.org/open-access/eeg-data-adhd-control-children",
    notes="61 ADHD children + 60 healthy controls, ages 7-12. DSM-IV diagnosed "
          "by psychiatrist. Visual attention task (counting cartoon characters). "
          "19-channel 10-20 system. Free IEEE account, no institutional affiliation. "
          "The ADHD test Isbell couldn't provide — real diagnosed kids with active task.",
    requires_dua=False,
    plugin="core",
)

BUTTON_TONE_SZ = DatasetInfo(
    id="button-tone-sz",
    name="Button-Tone Schizophrenia (NIMH/Kaggle)",
    license="open-access",
    license_url="https://www.kaggle.com/datasets/broach/button-tone-sz",
    n_subjects=81,
    paradigms=["sensory_prediction"],
    age_range="18-65",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://www.kaggle.com/datasets/broach/button-tone-sz",
    notes="49 schizophrenia + 32 healthy controls. ERP paradigm: button press "
          "to generate tone, passive listening, button press without tone. "
          "64 channels + 6 peripheral, 1024 Hz. NIMH-funded (R01MH058262). "
          "Free Kaggle account, no institutional affiliation.",
    requires_dua=False,
    plugin="core",
)

DEPRESSION_EEG = DatasetInfo(
    id="ds003478",
    name="Depression EEG (OpenNeuro)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=122,
    paradigms=["rest"],
    age_range="18-25",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003478",
    notes="122 college-age participants scored high/low on Beck Depression "
          "Inventory (BDI), some with clinical interviews. Resting-state "
          "(eyes open/closed, 6-minute blocks). 64 channels. "
          "Dimensional depression measure in healthy-ish sample.",
    requires_dua=False,
    plugin="core",
)

AD_FTD = DatasetInfo(
    id="ds004504",
    name="Alzheimer's / FTD (OpenNeuro)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=88,
    paradigms=["rest"],
    age_range="55-90",
    channels=19,
    line_freq=50,
    country="Europe",
    url="https://openneuro.org/datasets/ds004504",
    notes="36 Alzheimer's + 23 frontotemporal dementia + 29 healthy controls. "
          "Resting-state, eyes closed. 19-channel 10-20 system. "
          "Older adult clinical population. CC0.",
    requires_dua=False,
    plugin="core",
)

PSYCHOSIS_FEP = DatasetInfo(
    id="ds003944",
    name="First Episode Psychosis (OpenNeuro)",
    license="CC0",
    license_url="https://creativecommons.org/publicdomain/zero/1.0/",
    n_subjects=60,
    paradigms=["rest"],
    age_range="18-45",
    channels=60,
    line_freq=60,
    country="USA",
    url="https://openneuro.org/datasets/ds003944",
    notes="First-episode psychosis patients + matched controls. Rich clinical "
          "measures: BPRS, SANS, SAPS, GAF, MATRICS cognitive battery. "
          "Resting-state EEG. 60 channels, 1000 Hz. CC0.",
    requires_dua=False,
    plugin="core",
)

MOSCOW_SZ = DatasetInfo(
    id="moscow-sz",
    name="Moscow Adolescent Schizophrenia",
    license="open-access",
    license_url="http://brain.bio.msu.ru/eeg_schizophrenia.htm",
    n_subjects=84,
    paradigms=["rest"],
    age_range="12-18",
    channels=16,
    line_freq=50,
    country="Russia",
    url="http://brain.bio.msu.ru/eeg_schizophrenia.htm",
    notes="45 adolescents with schizophrenia symptoms + 39 healthy controls. "
          "Resting-state. 16 channels, 128 Hz. Psychiatrist-screened. "
          "Direct download, no registration.",
    requires_dua=False,
    plugin="core",
)

# ── Restricted (Institutional DUA Required) ─────────────────────────────────

BSNIP = DatasetInfo(
    id="B-SNIP",
    name="Bipolar-Schizophrenia Network (B-SNIP)",
    license="DUA-NDA",
    license_url="https://nda.nih.gov/",
    n_subjects=1500,
    paradigms=["oddball", "paired_click", "antisaccade"],
    age_range="15-65",
    channels=64,
    line_freq=60,
    country="USA",
    url="https://nda.nih.gov/",
    notes="Auditory oddball aligns with our pipeline. "
          "Schizophrenia + bipolar + controls. NDA DUA required.",
    requires_dua=True,
    plugin="bsnip",
)


# ── Registry ────────────────────────────────────────────────────────────────

DATASET_REGISTRY = {
    # CC0 (core)
    "nencki": NENCKI,
    "ds004621": NENCKI,
    "isbell": ISBELL,
    "ds006018": ISBELL,
    "tbi": TBI,
    "ds003522": TBI,
    "pursue": PURSUE,
    "ds007056": PURSUE,
    "ern_flanker": ERN_FLANKER,
    "ds004883": ERN_FLANKER,
    "parkinsons": PARKINSONS,
    "ds003490": PARKINSONS,
    "aging": AGING_ODDBALL,
    "ds002893": AGING_ODDBALL,
    "young_adult_oddball": YOUNG_ADULT_ODDBALL,
    "ds006480": YOUNG_ADULT_ODDBALL,
    "sfari": SFARI,
    "ds006780": SFARI,
    "mobile_oddball": MOBILE_ODDBALL,
    "ds003620": MOBILE_ODDBALL,
    # New CC0 ERP datasets
    "simon_pd": SIMON_PD,
    "ds004580": SIMON_PD,
    "prob_selection": PROB_SELECTION_DEPRESSION,
    "ds003474": PROB_SELECTION_DEPRESSION,
    "simon_drug": SIMON_DRUG,
    "ds003518": SIMON_DRUG,
    "dpx_tbi": DPX_TBI,
    "ds005114": DPX_TBI,
    "vwm_tbi": VWM_TBI,
    "ds003523": VWM_TBI,
    "digit_span": DIGIT_SPAN,
    "ds003838": DIGIT_SPAN,
    "code_reading": CODE_READING_N400,
    "ds004771": CODE_READING_N400,
    "simon_pd_small": SIMON_PD_SMALL,
    "ds003509": SIMON_PD_SMALL,
    "things_rsvp": THINGS_RSVP,
    "ds003825": THINGS_RSVP,
    # CC-BY-SA (open-source compatible)
    "erp_core": ERP_CORE,
    # Clinical (open access — no institutional DUA)
    "tdbrain": TDBRAIN,
    "aszed": ASZED,
    "aszed-153": ASZED,
    "adhd_children": ADHD_CHILDREN_IEEE,
    "ieee_adhd": ADHD_CHILDREN_IEEE,
    "button_tone_sz": BUTTON_TONE_SZ,
    "depression": DEPRESSION_EEG,
    "ds003478": DEPRESSION_EEG,
    "ad_ftd": AD_FTD,
    "ds004504": AD_FTD,
    "psychosis": PSYCHOSIS_FEP,
    "ds003944": PSYCHOSIS_FEP,
    "moscow_sz": MOSCOW_SZ,
    # Restricted (institutional DUA required)
    "hbn": HBN,
    "ds005505": HBN,
    "abcd": ABCD,
    "bsnip": BSNIP,
}


def lookup_dataset(name_or_path):
    """Look up dataset info by name, OpenNeuro ID, or directory name.

    Returns DatasetInfo or None.
    """
    key = str(name_or_path).lower().strip("/").split("/")[-1]
    return DATASET_REGISTRY.get(key)


def get_license(name_or_path):
    """Get the license for a dataset. Returns 'CC0' if unknown."""
    info = lookup_dataset(name_or_path)
    return info.license if info else "CC0"


def list_cc0_datasets():
    """Return all CC0 datasets."""
    seen = set()
    result = []
    for info in DATASET_REGISTRY.values():
        if info.license == "CC0" and info.id not in seen:
            seen.add(info.id)
            result.append(info)
    return result


def list_open_datasets():
    """Return all datasets accessible without institutional DUA.

    Includes CC0, CC-BY, open-access, and open-DUA (individual registration).
    Excludes datasets requiring institutional signing officials.
    """
    seen = set()
    result = []
    for info in DATASET_REGISTRY.values():
        if not info.requires_dua and info.id not in seen:
            seen.add(info.id)
            result.append(info)
    return result


def list_clinical_datasets():
    """Return datasets with clinical diagnoses/groups."""
    seen = set()
    result = []
    clinical_ids = {
        "ds003522",     # TBI
        "TDBRAIN",      # MDD, ADHD, OCD, anxiety
        "ASZED-153",    # Schizophrenia
        "IEEE-ADHD",    # ADHD children
        "button-tone-sz",  # Schizophrenia
        "ds003478",     # Depression
        "ds004504",     # Alzheimer's, FTD
        "ds003944",     # First-episode psychosis
        "moscow-sz",    # Adolescent schizophrenia
        "ds003490",     # Parkinson's
        "ds004580",     # Parkinson's Simon conflict (large)
        "ds003509",     # Parkinson's Simon conflict (small)
        "ds005114",     # mTBI DPX
        "ds003523",     # mTBI VWM
        "ds006780",     # ASD (SFARI)
        "ds005505",     # HBN (ADHD, anxiety, depression, ASD)
        "B-SNIP",       # Schizophrenia, bipolar
    }
    for info in DATASET_REGISTRY.values():
        if info.id in clinical_ids and info.id not in seen:
            seen.add(info.id)
            result.append(info)
    return result


def list_all_datasets():
    """Return all registered datasets."""
    seen = set()
    result = []
    for info in DATASET_REGISTRY.values():
        if info.id not in seen:
            seen.add(info.id)
            result.append(info)
    return result
