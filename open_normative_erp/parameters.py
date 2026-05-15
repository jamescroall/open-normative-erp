"""ERP-specific parameter constants used by analyze_erp.py and analyze_tbi.py.

These are *configuration*, not computed values — extracting them into a
library module lets cw_eeg and other consumers reuse the same definitions
without copy-pasting.
"""

from __future__ import annotations

EPOCH_PARAMS = {
    "tmin": -0.2,
    "tmax": 0.8,
    "baseline": (-0.2, 0.0),
    "reject_uv": 200.0,
    "min_epochs": 20,
}

# Component definitions — P3a and P3b always separate
# "channels" lists ALL standard sites for each component (measured at all available)
# "primary" is the canonical site used for the main norm metric
COMPONENT_DEFS = {
    "N1": {
        "tmin": 80, "tmax": 150, "polarity": "negative",
        "channels": ["Cz", "Fz", "FCz", "C3", "C4"],
        "primary": "Cz",
    },
    "P2": {
        "tmin": 150, "tmax": 250, "polarity": "positive",
        "channels": ["Cz", "Fz", "FCz"],
        "primary": "Cz",
    },
    "N2": {
        "tmin": 180, "tmax": 350, "polarity": "negative",
        "channels": ["Fz", "FCz", "Cz"],
        "primary": "Fz",
    },
    "P3a": {
        "tmin": 200, "tmax": 350, "polarity": "positive",
        "channels": ["Fz", "FCz", "Cz", "F3", "F4"],
        "primary": "Fz",
    },
    "P3b": {
        "tmin": 300, "tmax": 500, "polarity": "positive",
        "channels": ["Pz", "CPz", "Cz", "P3", "P4"],
        "primary": "Pz",
    },
}

# TCI parameters (from Coherence Workstation)
TCI_PARAMS = {
    "initial_cutoff_hz": 5.0,
    "cutoff_multiplier": 7.5,
    "cutoff_min_hz": 1.5,
    "cutoff_max_hz": 5.0,
    "fallback_cutoff_hz": 3.0,
    "r2_threshold": 0.30,
}

# Non-EEG channels to exclude
NON_EEG_CHANNELS = {"VEOG", "EKG", "ECG", "EMG", "HEOG", "VREF", "Status",
                     "STI 014", "STI014", "GSR", "RESP", "TEMP"}
