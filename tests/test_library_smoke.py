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


def test_components_alpha_func_evaluates():
    from open_normative_erp.components import _alpha_func

    t = np.array([0.1, 0.2, 0.3])
    y = _alpha_func(t, A=1.0, tau=0.2)
    assert y.shape == (3,)
    assert np.all(np.isfinite(y))
    # Peak occurs at t == tau by construction; value should be near A * e * (1/e) = A
    peak = _alpha_func(np.array([0.2]), A=1.0, tau=0.2)
    assert abs(peak[0] - 1.0) < 1e-9


def test_components_compute_r_squared():
    from open_normative_erp.components import _compute_r_squared

    y_true = np.array([1.0, 2.0, 3.0])
    y_pred = np.array([1.0, 2.0, 3.0])
    assert _compute_r_squared(y_true, y_pred) == 1.0

    y_pred = np.array([2.0, 2.0, 2.0])  # mean of y_true
    assert _compute_r_squared(y_true, y_pred) == 0.0


def test_components_extract_component_on_synthetic_evoked():
    import mne
    from open_normative_erp.components import extract_component
    from open_normative_erp.parameters import COMPONENT_DEFS

    sfreq = 256.0
    times = np.arange(-0.2, 0.8, 1.0 / sfreq)
    n_samples = len(times)
    # synthetic N1: small negative bump 80-150 ms at Cz
    data = np.zeros((1, n_samples))
    mask = (times >= 0.08) & (times <= 0.15)
    data[0, mask] = -5e-6  # -5 µV
    info = mne.create_info(ch_names=["Cz"], sfreq=sfreq, ch_types=["eeg"])
    ev = mne.EvokedArray(data, info, tmin=-0.2)

    result = extract_component(ev, "N1", COMPONENT_DEFS["N1"])
    assert isinstance(result, dict)
    # At least one of the expected keys should be present
    assert any(k in result for k in ("amplitude", "latency", "amplitude_uv"))


def test_preprocessing_module_imports():
    from open_normative_erp.preprocessing import (
        PREPROCESS_PARAMS,
        _build_preprocess_params,
        preprocess_raw,
    )

    # _build_preprocess_params returns a dict with resample enabled at 256 Hz
    params = _build_preprocess_params()
    assert params["resample"]["enabled"] is True
    assert params["resample"]["target_sfreq"] == 256.0

    # PREPROCESS_PARAMS is the module-level canonical instance
    assert PREPROCESS_PARAMS == params

    # preprocess_raw is callable (signature smoke check only — full
    # behavior is gated by Phase C parity)
    import inspect
    sig = inspect.signature(preprocess_raw)
    assert list(sig.parameters.keys()) == ["raw", "params"]
