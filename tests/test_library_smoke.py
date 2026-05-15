"""Smoke tests for the open_normative_erp library surface."""

import numpy as np


def test_parameters_module_constants():
    from open_normative_erp.parameters import (
        COMPONENT_DEFS,
        EPOCH_PARAMS,
        NON_EEG_CHANNELS,
        TCI_PARAMS,
    )

    # EPOCH_PARAMS — the basic epoch contract
    assert EPOCH_PARAMS["tmin"] == -0.2
    assert EPOCH_PARAMS["tmax"] == 0.8
    assert EPOCH_PARAMS["baseline"] == (-0.2, 0.0)
    assert EPOCH_PARAMS["reject_uv"] == 200.0
    assert EPOCH_PARAMS["min_epochs"] == 20

    # COMPONENT_DEFS — N1/P2/N2/P3a/P3b each present with required keys
    for comp in ("N1", "P2", "N2", "P3a", "P3b"):
        d = COMPONENT_DEFS[comp]
        assert "tmin" in d and "tmax" in d
        assert d["polarity"] in ("positive", "negative")
        assert isinstance(d["channels"], list) and d["channels"]
        assert d["primary"] in d["channels"]

    # TCI_PARAMS — required keys
    for k in (
        "initial_cutoff_hz",
        "cutoff_multiplier",
        "cutoff_min_hz",
        "cutoff_max_hz",
        "fallback_cutoff_hz",
        "r2_threshold",
    ):
        assert k in TCI_PARAMS

    # NON_EEG_CHANNELS — a set
    assert isinstance(NON_EEG_CHANNELS, (set, frozenset))
    assert "VEOG" in NON_EEG_CHANNELS
