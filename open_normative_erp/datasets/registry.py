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
    # Restricted (plugins)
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


def list_all_datasets():
    """Return all registered datasets."""
    seen = set()
    result = []
    for info in DATASET_REGISTRY.values():
        if info.id not in seen:
            seen.add(info.id)
            result.append(info)
    return result
