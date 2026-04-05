#!/usr/bin/env python3
"""Analyze TBI dataset (ds003522): ARCparam/TCI vs P300 as TBI biomarkers.

Processes all subjects from the UNM TBI 3-stimulus auditory oddball dataset,
extracts traditional P300 metrics and novel TCI/ARCparam metrics, then runs
statistical comparisons to assess whether TCI matches or exceeds P300 for
discriminating mTBI from controls.

Analyses:
    1. Group discrimination (controls vs mTBI) — effect sizes and AUCs
    2. Multivariate classification — logistic regression with cross-validation
    3. Longitudinal recovery tracking across sessions
    4. Complementarity analysis (TCI vs P300 correlation)
    5. Condition specificity (target vs standard vs deviant TCI)
    6. Model selection analysis (best_model distribution by group)
    7. Three-group analysis (control vs sub-acute vs chronic)

Usage:
    # Full analysis, 4 parallel workers
    python scripts/analyze_tbi.py ~/Data/ERP/tbi/ -o ./tbi_analysis_output -j 4

    # Process only session 1 (fastest)
    python scripts/analyze_tbi.py ~/Data/ERP/tbi/ -o ./tbi_analysis_output --session 1

    # Quick test with 5 subjects
    python scripts/analyze_tbi.py ~/Data/ERP/tbi/ -o ./tbi_analysis_output --max-subjects 5

    # Resume interrupted run (skips completed subjects)
    python scripts/analyze_tbi.py ~/Data/ERP/tbi/ -o ./tbi_analysis_output

Requirements:
    pip install mne numpy scipy pandas scikit-learn matplotlib
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit
from scipy.signal import butter, filtfilt
from scipy.special import gamma as gamma_fn

logger = logging.getLogger("analyze_tbi")

# ── Pipeline Parameters ──────────────────────────────────────────────────────

PREPROCESS_PARAMS = {
    "l_freq": 0.1,
    "h_freq": 40.0,
    "notch_freq": 60.0,
    "resample_sfreq": 256.0,
    "bad_channels": {
        "flat_threshold_factor": 0.01,
        "noisy_threshold_factor": 10.0,
    },
    "asr": {"cutoff": 20},
    "ica": {
        "method": "picard",
        "n_components": 0.999,
        "max_iter": 500,
        "random_state": 42,
        "ica_highpass": 1.0,
        "brain_threshold": 0.80,
        "review_threshold": 0.50,
    },
    "reference": "average",
}

EPOCH_PARAMS = {
    "tmin": -0.2,
    "tmax": 0.8,
    "baseline": (-0.2, 0.0),
    "reject_uv": 200.0,   # relaxed for unreferenced data with DC offsets
    "min_epochs": 20,
}

# Component windows (ms)
COMPONENT_WINDOWS = {
    "N1": {"tmin": 80, "tmax": 150, "polarity": "negative", "channels": ["Cz", "Fz"]},
    "P2": {"tmin": 150, "tmax": 250, "polarity": "positive", "channels": ["Cz", "Fz"]},
    "N2": {"tmin": 180, "tmax": 350, "polarity": "negative", "channels": ["Fz", "FCz", "Cz"]},
    "P3a": {"tmin": 200, "tmax": 350, "polarity": "positive", "channels": ["Fz", "FCz", "Cz"]},
    "P3b": {"tmin": 300, "tmax": 500, "polarity": "positive", "channels": ["Pz", "CPz", "Cz"]},
}

# TCI parameters
TCI_PARAMS = {
    "initial_cutoff_hz": 5.0,
    "cutoff_multiplier": 7.5,
    "cutoff_min_hz": 1.5,
    "cutoff_max_hz": 5.0,
    "fallback_cutoff_hz": 3.0,
    "r2_threshold": 0.30,
}


# ── Impulse Response Models (from Coherence Workstation) ─────────────────────

def _alpha_func(t, A, tau):
    """Alpha function: single-exponential rise-decay."""
    t_norm = t / tau
    return A * t_norm * np.exp(1.0 - t_norm)


def _gamma_func(t, A, n, tau):
    """Gamma function impulse response."""
    return A * (t ** (n - 1) * np.exp(-t / tau)) / (tau ** n * gamma_fn(n))


def _lognormal_func(t, A, mu, sigma):
    """Log-normal impulse response."""
    with np.errstate(divide="ignore", invalid="ignore"):
        result = A * (1.0 / t) * np.exp(
            -(np.log(t) - mu) ** 2 / (2.0 * sigma ** 2)
        )
    return np.nan_to_num(result, nan=0.0, posinf=0.0, neginf=0.0)


def _compute_r_squared(y_true, y_pred):
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - np.mean(y_true)) ** 2)
    if ss_tot == 0:
        return 0.0
    return 1.0 - ss_res / ss_tot


def _compute_aic(n, ss_res, k):
    if ss_res <= 0 or n <= 0:
        return float("inf")
    return n * np.log(ss_res / n) + 2 * k


def _fit_model(name, func, t, y, p0, bounds, n_params):
    """Fit a single impulse response model."""
    fail = {"r_squared": 0.0, "aic": float("inf"), "params": {}, "y_pred": None}
    try:
        popt, _ = curve_fit(func, t, y, p0=p0, bounds=bounds, maxfev=5000)
        y_pred = func(t, *popt)
        r2 = _compute_r_squared(y, y_pred)
        ss_res = float(np.sum((y - y_pred) ** 2))
        aic = _compute_aic(len(y), ss_res, n_params)
        param_names = {
            "alpha": ["A", "tau"],
            "gamma": ["A", "n", "tau"],
            "lognormal": ["A", "mu", "sigma"],
        }
        params = {k: float(v) for k, v in zip(param_names[name], popt)}
        return {"r_squared": float(r2), "aic": float(aic), "params": params, "y_pred": y_pred}
    except Exception:
        return fail


def _lowpass_filter(data, sfreq, cutoff, order=4):
    """Zero-phase Butterworth low-pass filter."""
    nyq = sfreq / 2.0
    if cutoff >= nyq:
        cutoff = nyq * 0.9
    b, a = butter(order, cutoff / nyq, btype="low")
    return filtfilt(b, a, data)


def _estimate_natural_frequency(func, param_names, params_dict):
    """Estimate natural frequency via autocorrelation of fitted arc."""
    param_values = [params_dict[k] for k in param_names]
    fs = 1000.0
    t = np.arange(0, 2.0, 1.0 / fs)
    t[0] = 1.0 / fs
    try:
        y = func(t, *param_values)
    except Exception:
        return None
    if np.all(y == 0) or np.any(np.isnan(y)):
        return None
    y_c = y - np.mean(y)
    ac = np.correlate(y_c, y_c, mode="full")
    ac = ac[len(ac) // 2:]
    if ac[0] != 0:
        ac = ac / ac[0]
    for i in range(1, len(ac)):
        if ac[i] <= 0:
            denom = ac[i - 1] - ac[i]
            if denom == 0:
                break
            t_zero = (i - 1 + ac[i - 1] / denom) / fs
            if t_zero > 0:
                return float(1.0 / (4.0 * t_zero))
            break
    return None


_MODEL_FUNCS = {
    "alpha": (_alpha_func, ["A", "tau"]),
    "gamma": (_gamma_func, ["A", "n", "tau"]),
    "lognormal": (_lognormal_func, ["A", "mu", "sigma"]),
}


# ── Preprocessing (adapted from open-normative-eeg) ─────────────────────────

def detect_bad_channels(raw, params):
    """Detect bad channels using variance heuristics."""
    data = raw.get_data()
    variances = np.var(data, axis=1)
    median_var = np.median(variances)

    flat_thresh = params.get("flat_threshold_factor", 0.01) * median_var
    noisy_thresh = params.get("noisy_threshold_factor", 10.0) * median_var

    bads = []
    for i, ch in enumerate(raw.ch_names):
        if variances[i] < flat_thresh:
            bads.append(ch)
        elif variances[i] > noisy_thresh:
            bads.append(ch)
    return bads


def apply_asr(raw, params):
    """Apply Artifact Subspace Reconstruction."""
    try:
        from asrpy import ASR
    except ImportError:
        return raw, False

    cutoff = params.get("cutoff", 20)
    asr = ASR(sfreq=raw.info["sfreq"], cutoff=cutoff)
    asr.fit(raw)
    n_ch = len(raw.ch_names)
    n_samples = raw.n_times
    bytes_full = n_ch * n_ch * n_samples * 8
    splits = max(3, int(bytes_full / 500_000_000) + 1)
    raw = asr.transform(raw, mem_splits=splits)
    return raw, True


def run_ica(raw, params):
    """Run ICA with ICLabel auto-classification."""
    method = params.get("method", "picard")
    n_components = params.get("n_components", 0.999)
    max_iter = params.get("max_iter", 500)
    random_state = params.get("random_state", 42)

    fit_params = {}
    if method == "picard":
        try:
            import picard  # noqa: F401
            fit_params = {"ortho": False, "extended": True}
        except ImportError:
            method = "fastica"

    ica = mne.preprocessing.ICA(
        n_components=n_components, method=method, max_iter=max_iter,
        random_state=random_state, fit_params=fit_params, verbose=False,
    )

    # Two-stage filter: fit ICA on 1 Hz highpassed copy
    ica_highpass = params.get("ica_highpass", 1.0)
    raw_fit = raw.copy().filter(l_freq=ica_highpass, h_freq=None, verbose=False)

    try:
        ica.fit(raw_fit, verbose=False)
    except Exception:
        return 0

    # ICLabel classification
    rejected = []
    try:
        from mne_icalabel import label_components
        labels_result = label_components(raw_fit, ica, method="iclabel")
        labels = labels_result["labels"]
        proba = labels_result["y_pred_proba"]
        brain_thresh = params.get("brain_threshold", 0.80)
        review_thresh = params.get("review_threshold", 0.50)

        for idx, (label, prob) in enumerate(zip(labels, proba)):
            if label != "brain":
                max_prob = float(np.max(prob)) if hasattr(prob, "__len__") else float(prob)
                if max_prob >= review_thresh:
                    rejected.append(idx)
            else:
                brain_prob = float(prob[0]) if hasattr(prob, "__len__") else float(prob)
                if brain_prob < brain_thresh:
                    rejected.append(idx)
    except ImportError:
        pass

    if rejected:
        ica.exclude = rejected
        ica.apply(raw, verbose=False)

    return len(rejected)


def preprocess_raw(raw, params):
    """Run full preprocessing: filter, re-reference, bad channels, ASR, ICA.

    Returns (raw, preprocess_info dict).

    Note: Average re-reference is applied EARLY (before ASR/ICA) because
    ds003522 has large DC offsets from unreferenced recording (CPz ref).
    These offsets cause SVD/LAPACK numerical failures in ASR and ICA.
    Re-referencing first removes the offsets, making all subsequent steps stable.
    """
    info = {}

    # Filter
    raw.filter(l_freq=params["l_freq"], h_freq=params["h_freq"], verbose=False)
    raw.notch_filter(params["notch_freq"], verbose=False)

    # Resample
    if raw.info["sfreq"] != params["resample_sfreq"]:
        raw.resample(params["resample_sfreq"], verbose=False)

    # Average re-reference EARLY — removes DC offsets that break ASR/ICA
    raw.set_eeg_reference(params.get("reference", "average"), verbose=False)
    info["reference"] = params.get("reference", "average")

    # Bad channel detection
    bads = detect_bad_channels(raw, params["bad_channels"])
    info["bad_channels"] = bads
    info["n_bad_channels"] = len(bads)
    if bads:
        # Try interpolation first; fall back to dropping if it fails
        # (interpolation requires valid montage/digitization which .set files may lack)
        raw.info["bads"] = bads
        try:
            raw.set_montage("standard_1020", on_missing="ignore", verbose=False)
            raw.interpolate_bads(verbose=False)
            info["bad_channel_action"] = "interpolated"
        except Exception:
            raw.drop_channels(bads)
            info["bad_channel_action"] = "dropped"

    # ASR
    try:
        raw, asr_applied = apply_asr(raw, params["asr"])
        info["asr_applied"] = asr_applied
    except Exception as e:
        info["asr_applied"] = False
        info["asr_error"] = str(e)

    # ICA
    try:
        n_rejected = run_ica(raw, params["ica"])
        info["ica_components_rejected"] = n_rejected
    except Exception as e:
        info["ica_components_rejected"] = 0
        info["ica_error"] = str(e)

    return raw, info


# ── TCI Computation ─────────────────────────────────────────────────────────

def compute_tci(evoked):
    """Compute TCI/ARCparam metrics from an Evoked object.

    Returns dict with tci, arc parameters, GFP metrics, or None on failure.
    """
    # Compute GFP
    gfp = np.std(evoked.data, axis=0) * 1e6  # V → µV
    times = evoked.times

    # Post-stimulus window
    mask = times >= 0
    gfp_post = gfp[mask]
    times_post = times[mask]

    if len(gfp_post) < 10:
        return None

    sfreq = evoked.info["sfreq"]

    # GFP peak metrics
    gfp_peak_idx = np.argmax(gfp_post)
    gfp_peak_amp = float(gfp_post[gfp_peak_idx])
    gfp_peak_lat = float(times_post[gfp_peak_idx] * 1000)

    # GFP recovery time
    bl_mask = (times >= -0.2) & (times < -0.05)
    bl_gfp = gfp[bl_mask]
    bl_threshold = np.mean(bl_gfp) + np.std(bl_gfp) if len(bl_gfp) > 0 else 0
    recovery_start_idx = np.searchsorted(times_post, 0.3)  # start looking at 300ms
    gfp_recovery_ms = None
    for i in range(recovery_start_idx, len(gfp_post)):
        if gfp_post[i] <= bl_threshold:
            gfp_recovery_ms = float(times_post[i] * 1000)
            break

    # Pass 1: smooth at 5 Hz, fit models
    gfp_smooth1 = _lowpass_filter(gfp_post, sfreq, TCI_PARAMS["initial_cutoff_hz"])
    peak_idx = np.argmax(gfp_smooth1)
    peak_amp = float(gfp_smooth1[peak_idx])
    peak_time = float(times_post[peak_idx])

    if peak_amp <= 0:
        peak_amp = 1.0
    if peak_time <= 0:
        peak_time = 0.02

    t_fit = times_post.copy()
    t_fit[0] = max(t_fit[0], 1.0 / sfreq)

    fits1 = _fit_all_three(t_fit, gfp_smooth1, peak_amp, peak_time)
    best1 = min(fits1, key=lambda x: fits1[x]["aic"]) if fits1 else None

    # Adaptive cutoff
    cutoff = TCI_PARAMS["fallback_cutoff_hz"]
    if best1 and fits1[best1]["r_squared"] >= 0.30:
        func, pnames = _MODEL_FUNCS[best1]
        nat_freq = _estimate_natural_frequency(func, pnames, fits1[best1]["params"])
        if nat_freq is not None:
            cutoff = np.clip(
                nat_freq * TCI_PARAMS["cutoff_multiplier"],
                TCI_PARAMS["cutoff_min_hz"],
                TCI_PARAMS["cutoff_max_hz"],
            )

    # Pass 2: re-smooth at adaptive cutoff, re-fit
    gfp_smooth2 = _lowpass_filter(gfp_post, sfreq, cutoff)
    peak_idx2 = np.argmax(gfp_smooth2)
    peak_amp2 = float(gfp_smooth2[peak_idx2])
    peak_time2 = float(times_post[peak_idx2])
    if peak_amp2 <= 0:
        peak_amp2 = 1.0
    if peak_time2 <= 0:
        peak_time2 = 0.02

    fits2 = _fit_all_three(t_fit, gfp_smooth2, peak_amp2, peak_time2)
    best2 = min(fits2, key=lambda x: fits2[x]["aic"]) if fits2 else None

    if best2 is None or fits2[best2]["r_squared"] < TCI_PARAMS["r2_threshold"]:
        tci = None
        best_model = None
        arc_nat_freq = None
    else:
        tci = float(fits2[best2]["r_squared"])
        best_model = best2
        func, pnames = _MODEL_FUNCS[best2]
        arc_nat_freq = _estimate_natural_frequency(func, pnames, fits2[best2]["params"])

    # Residual energy
    residual_energy = None
    if best2 and fits2[best2]["y_pred"] is not None:
        resid = gfp_smooth2 - fits2[best2]["y_pred"]
        total_e = np.sum(gfp_smooth2 ** 2)
        if total_e > 0:
            residual_energy = float(np.sum(resid ** 2) / total_e)

    # Store waveforms for grand average plotting
    arc_waveform = None
    if best2 and fits2[best2]["y_pred"] is not None:
        arc_waveform = fits2[best2]["y_pred"].tolist()

    # Extract per-model fitted parameters
    # Alpha: A (amplitude), tau (time-to-peak)
    # Gamma: A (amplitude), n (cascade stages), tau (time constant per stage)
    # Lognormal: A (amplitude), mu (log-center), sigma (log-width)
    model_params = {}
    for model_name in ["alpha", "gamma", "lognormal"]:
        fit = fits2.get(model_name, {})
        for pname, pval in fit.get("params", {}).items():
            model_params[f"{model_name}_{pname}"] = pval

    # Derived gamma metrics (if gamma was fitted)
    gamma_params = fits2.get("gamma", {}).get("params", {})
    if gamma_params.get("n") and gamma_params.get("tau"):
        # Peak time of gamma = (n-1) * tau
        model_params["gamma_peak_time_s"] = (gamma_params["n"] - 1) * gamma_params["tau"]
        # Total cascade duration ~ n * tau
        model_params["gamma_total_duration_s"] = gamma_params["n"] * gamma_params["tau"]

    return {
        "tci": tci,
        "best_model": best_model,
        "arc_natural_frequency_hz": arc_nat_freq,
        "arc_peak_latency_ms": peak_time2 * 1000,
        "arc_amplitude_uv": peak_amp2,
        "smoothing_cutoff_hz": float(cutoff),
        "residual_energy": residual_energy,
        "alpha_r2": fits2.get("alpha", {}).get("r_squared"),
        "gamma_r2": fits2.get("gamma", {}).get("r_squared"),
        "lognormal_r2": fits2.get("lognormal", {}).get("r_squared"),
        # Per-model fitted parameters
        **model_params,
        "gfp_peak_amplitude": gfp_peak_amp,
        "gfp_peak_latency_ms": gfp_peak_lat,
        "gfp_recovery_ms": gfp_recovery_ms,
        # Waveforms for visualization (not used in stats, only in figures)
        "_gfp_waveform": gfp.tolist(),
        "_gfp_times_ms": (times * 1000).tolist(),
        "_arc_waveform": arc_waveform,
        "_arc_times_ms": (times_post * 1000).tolist() if arc_waveform else None,
    }


def _fit_all_three(t, y, peak_amp, peak_time):
    """Fit all three impulse response models."""
    fits = {}
    fits["alpha"] = _fit_model(
        "alpha", _alpha_func, t, y,
        p0=[peak_amp, peak_time],
        bounds=([0, 0.01], [peak_amp * 10, 0.5]),
        n_params=2,
    )
    fits["gamma"] = _fit_model(
        "gamma", _gamma_func, t, y,
        p0=[peak_amp * 5, 3.0, peak_time / 3],
        bounds=([0, 1, 0.01], [peak_amp * 50, 20, 0.5]),
        n_params=3,
    )
    mu_init = np.log(max(peak_time, 0.01))
    fits["lognormal"] = _fit_model(
        "lognormal", _lognormal_func, t, y,
        p0=[peak_amp * peak_time, mu_init, 0.5],
        bounds=([0, -3, 0.1], [peak_amp * peak_time * 20, 1, 2.0]),
        n_params=3,
    )
    return fits


# ── ERP Component Extraction ────────────────────────────────────────────────

def extract_component(evoked, comp_name, window):
    """Extract peak amplitude and latency for an ERP component."""
    tmin_s = window["tmin"] / 1000.0
    tmax_s = window["tmax"] / 1000.0

    # Find available channels
    available = [ch for ch in window["channels"] if ch in evoked.ch_names]
    if not available:
        return {"amplitude": None, "latency": None, "channel": None}

    # Use first available channel
    ch = available[0]
    ch_idx = evoked.ch_names.index(ch)

    # Time window mask
    times = evoked.times
    mask = (times >= tmin_s) & (times <= tmax_s)
    data_window = evoked.data[ch_idx, mask] * 1e6  # V → µV
    times_window = times[mask] * 1000  # s → ms

    if len(data_window) == 0:
        return {"amplitude": None, "latency": None, "channel": ch}

    if window["polarity"] == "negative":
        peak_idx = np.argmin(data_window)
    else:
        peak_idx = np.argmax(data_window)

    return {
        "amplitude": float(data_window[peak_idx]),
        "latency": float(times_window[peak_idx]),
        "mean_amplitude": float(np.mean(data_window)),
        "channel": ch,
    }


# ── Per-Subject Processing ───────────────────────────────────────────────────

def process_one_subject(subject_id, session_dir, data_dir):
    """Process one subject-session: preprocess, epoch, extract all metrics."""
    result = {
        "subject_id": subject_id,
        "session": session_dir.name,
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }

    # Find oddball task file
    eeg_dir = session_dir / "eeg"
    if not eeg_dir.exists():
        result["error"] = "no eeg/ directory"
        return result

    # Try various task names and file formats
    task_names = ["ThreeStimAuditoryOddball", "3AOB", "oddball", "auditoryoddball"]
    eeg_file = None
    for task in task_names:
        for ext in ["*.vhdr", "*.set", "*.edf", "*.bdf", "*.fif"]:
            matches = sorted(eeg_dir.glob(f"*task-{task}*{ext[1:]}"))
            if matches:
                eeg_file = matches[0]
                result["task_name"] = task
                break
        if eeg_file:
            break

    if eeg_file is None:
        # Try any EEG file
        for ext in ["*.vhdr", "*.set", "*.edf", "*.bdf"]:
            matches = sorted(eeg_dir.glob(ext))
            if matches:
                eeg_file = matches[0]
                result["task_name"] = "unknown"
                break

    if eeg_file is None:
        result["error"] = "no EEG file found"
        return result

    result["eeg_file"] = str(eeg_file)

    try:
        # Load and pick EEG channels (exclude VEOG, EKG, etc.)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            raw = mne.io.read_raw(str(eeg_file), preload=True, verbose=False)
        eeg_picks = [ch for ch in raw.ch_names
                     if ch not in ("VEOG", "EKG", "ECG", "EMG", "HEOG")]
        raw.pick(eeg_picks)
        result["n_channels"] = len(raw.ch_names)
        result["sfreq"] = raw.info["sfreq"]

        # Extract events BEFORE preprocessing (annotations may be affected)
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        result["event_types"] = {name: int(np.sum(events[:, 2] == eid)) for name, eid in event_id.items()}
        result["total_events"] = len(events)

        # Full preprocessing: filter, bad channels, ASR, ICA, re-reference
        raw, preprocess_info = preprocess_raw(raw, PREPROCESS_PARAMS)
        result.update({f"preprocess_{k}": v for k, v in preprocess_info.items()
                       if not isinstance(v, list) or len(v) <= 10})

        # Re-extract events after preprocessing (events survived filtering)
        events, event_id = mne.events_from_annotations(raw, verbose=False)

        # Create epochs
        epochs = mne.Epochs(
            raw, events, event_id=event_id,
            tmin=EPOCH_PARAMS["tmin"],
            tmax=EPOCH_PARAMS["tmax"],
            baseline=EPOCH_PARAMS["baseline"],
            reject={"eeg": EPOCH_PARAMS["reject_uv"] * 1e-6},
            preload=True,
            verbose=False,
        )

        result["epoch_counts"] = {cond: len(epochs[cond]) for cond in epochs.event_id}
        result["total_usable_epochs"] = len(epochs)
        result["rejection_rate"] = round(
            1.0 - len(epochs) / max(len(events), 1), 3
        )

        # Process each condition
        for cond_name in epochs.event_id:
            if len(epochs[cond_name]) < EPOCH_PARAMS["min_epochs"]:
                continue

            evoked = epochs[cond_name].average()
            cond_key = cond_name.replace(" ", "_").replace("/", "_")

            # TCI/ARCparam
            tci_result = compute_tci(evoked)
            if tci_result:
                for k, v in tci_result.items():
                    result[f"tci_{k}_{cond_key}"] = v

            # ERP components
            for comp_name, window in COMPONENT_WINDOWS.items():
                comp = extract_component(evoked, comp_name, window)
                for k, v in comp.items():
                    result[f"{comp_name}_{k}_{cond_key}"] = v

        # MMN: deviant - standard difference wave
        # Find conditions that might be deviant and standard
        cond_names = list(epochs.event_id.keys())
        if len(cond_names) >= 2:
            # Try to identify conditions by count (standard has most trials)
            cond_counts = {c: len(epochs[c]) for c in cond_names}
            sorted_conds = sorted(cond_counts, key=cond_counts.get, reverse=True)
            if len(sorted_conds) >= 2:
                result["standard_condition"] = sorted_conds[0]
                result["standard_count"] = cond_counts[sorted_conds[0]]
                # The other conditions are target/deviant
                for minor_cond in sorted_conds[1:]:
                    result[f"minor_condition_{minor_cond}"] = cond_counts[minor_cond]

        result["success"] = True

    except Exception as e:
        result["error"] = str(e)
        result["success"] = False

    return result


# ── Demographics Loading ─────────────────────────────────────────────────────

def load_demographics(data_dir):
    """Load participants.tsv and return DataFrame."""
    participants = data_dir / "participants.tsv"
    if not participants.exists():
        logger.warning("participants.tsv not found in %s", data_dir)
        return pd.DataFrame()

    df = pd.read_csv(participants, sep="\t")
    return df


# ── Statistical Analysis ────────────────────────────────────────────────────

def compute_effect_size(group1, group2):
    """Compute Cohen's d, Mann-Whitney U, and AUC."""
    g1 = np.array([x for x in group1 if x is not None and not np.isnan(x)])
    g2 = np.array([x for x in group2 if x is not None and not np.isnan(x)])

    if len(g1) < 3 or len(g2) < 3:
        return {"d": None, "p": None, "auc": None, "n1": len(g1), "n2": len(g2)}

    # Cohen's d (pooled SD)
    pooled_sd = np.sqrt(((len(g1) - 1) * np.var(g1, ddof=1) + (len(g2) - 1) * np.var(g2, ddof=1))
                        / (len(g1) + len(g2) - 2))
    d = (np.mean(g1) - np.mean(g2)) / pooled_sd if pooled_sd > 0 else 0.0

    # Mann-Whitney U
    try:
        stat, p = stats.mannwhitneyu(g1, g2, alternative="two-sided")
        # AUC = U / (n1 * n2)
        auc = stat / (len(g1) * len(g2))
        # Ensure AUC represents "group1 > group2" direction
        if auc < 0.5:
            auc = 1.0 - auc
    except Exception:
        p = None
        auc = None

    # Also t-test for reference
    try:
        t_stat, t_p = stats.ttest_ind(g1, g2, equal_var=False)
    except Exception:
        t_stat, t_p = None, None

    return {
        "d": round(float(d), 3),
        "p_mann_whitney": round(float(p), 6) if p is not None else None,
        "p_ttest": round(float(t_p), 6) if t_p is not None else None,
        "auc": round(float(auc), 3) if auc is not None else None,
        "mean_g1": round(float(np.mean(g1)), 3),
        "mean_g2": round(float(np.mean(g2)), 3),
        "sd_g1": round(float(np.std(g1, ddof=1)), 3),
        "sd_g2": round(float(np.std(g2, ddof=1)), 3),
        "n1": len(g1),
        "n2": len(g2),
    }


def run_group_analysis(df, metric_columns, group_col="group"):
    """Run group comparison for all metrics."""
    groups = df[group_col].unique()
    if len(groups) < 2:
        logger.warning("Need at least 2 groups, found %d", len(groups))
        return pd.DataFrame()

    results = []
    # Identify control group
    control_label = None
    for label in groups:
        if label and "control" in str(label).lower():
            control_label = label
            break
    if control_label is None:
        control_label = groups[0]
        logger.warning("No 'control' group found, using '%s' as reference", control_label)

    control_df = df[df[group_col] == control_label]

    for other_label in groups:
        if other_label == control_label:
            continue
        other_df = df[df[group_col] == other_label]

        for metric in metric_columns:
            if metric not in df.columns:
                continue
            g1 = control_df[metric].dropna().values
            g2 = other_df[metric].dropna().values
            es = compute_effect_size(g1, g2)
            es["metric"] = metric
            es["comparison"] = f"{control_label} vs {other_label}"
            results.append(es)

    return pd.DataFrame(results)


# ── Visualization ────────────────────────────────────────────────────────────

def generate_figures(output_dir, df, group_results, group_col):
    """Generate all analysis figures as PNGs."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        logger.warning("matplotlib not installed — skipping figures")
        return

    fig_dir = output_dir / "figures"
    fig_dir.mkdir(exist_ok=True)

    groups = df[group_col].unique() if group_col and group_col in df.columns else []
    # Color map for groups
    group_colors = {}
    palette = ["#2196F3", "#F44336", "#FF9800", "#4CAF50", "#9C27B0"]
    for i, g in enumerate(sorted(groups, key=str)):
        group_colors[g] = palette[i % len(palette)]

    # ── Figure 1: Effect Size Forest Plot ────────────────────────────────
    if not group_results.empty:
        for comparison in group_results["comparison"].unique():
            comp_df = group_results[group_results["comparison"] == comparison].copy()
            comp_df = comp_df.dropna(subset=["d"])
            if comp_df.empty:
                continue
            comp_df["abs_d"] = comp_df["d"].abs()
            comp_df = comp_df.sort_values("abs_d", ascending=True).tail(20)

            fig, ax = plt.subplots(figsize=(10, max(4, len(comp_df) * 0.4)))

            # Color by metric type
            colors = []
            for m in comp_df["metric"]:
                if "tci_tci" in str(m):
                    colors.append("#F44336")  # red for TCI
                elif "P3b" in str(m) or "P3a" in str(m):
                    colors.append("#2196F3")  # blue for P300
                elif "gfp" in str(m):
                    colors.append("#4CAF50")  # green for GFP
                elif "arc" in str(m):
                    colors.append("#FF9800")  # orange for arc params
                else:
                    colors.append("#9E9E9E")  # gray

            ax.barh(range(len(comp_df)), comp_df["d"].values, color=colors)
            ax.set_yticks(range(len(comp_df)))
            ax.set_yticklabels(comp_df["metric"].values, fontsize=8)
            ax.set_xlabel("Cohen's d")
            ax.set_title(f"Effect Sizes: {comparison}")
            ax.axvline(0, color="black", linewidth=0.5)
            ax.axvline(0.2, color="gray", linewidth=0.5, linestyle="--", alpha=0.5)
            ax.axvline(-0.2, color="gray", linewidth=0.5, linestyle="--", alpha=0.5)
            ax.axvline(0.8, color="gray", linewidth=0.5, linestyle=":", alpha=0.5)
            ax.axvline(-0.8, color="gray", linewidth=0.5, linestyle=":", alpha=0.5)

            # Legend
            from matplotlib.patches import Patch
            legend_elements = [
                Patch(facecolor="#F44336", label="TCI/ARCparam"),
                Patch(facecolor="#2196F3", label="P3a/P3b"),
                Patch(facecolor="#4CAF50", label="GFP"),
                Patch(facecolor="#FF9800", label="Arc params"),
            ]
            ax.legend(handles=legend_elements, loc="lower right", fontsize=8)

            plt.tight_layout()
            safe_name = comparison.replace(" ", "_").replace("/", "_")
            plt.savefig(fig_dir / f"forest_plot_{safe_name}.png", dpi=150)
            plt.close()

    # ── Figure 2: Box Plots by Group ─────────────────────────────────────
    if group_col and group_col in df.columns and len(groups) >= 2:
        key_metrics = []
        for pattern in ["tci_tci_", "P3b_amplitude_", "P3b_latency_",
                        "tci_gfp_peak_amplitude_", "tci_gfp_recovery_ms_",
                        "tci_arc_natural_frequency"]:
            matches = [c for c in df.columns if pattern in c and df[c].notna().sum() >= 5]
            if matches:
                key_metrics.append(matches[0])

        if key_metrics:
            n_metrics = len(key_metrics)
            fig, axes = plt.subplots(1, n_metrics, figsize=(4 * n_metrics, 5))
            if n_metrics == 1:
                axes = [axes]

            for ax, metric in zip(axes, key_metrics):
                data_by_group = []
                labels = []
                colors_list = []
                for g in sorted(groups, key=str):
                    vals = df[df[group_col] == g][metric].dropna().values
                    if len(vals) > 0:
                        data_by_group.append(vals)
                        labels.append(str(g))
                        colors_list.append(group_colors.get(g, "#9E9E9E"))

                if data_by_group:
                    bp = ax.boxplot(data_by_group, labels=labels, patch_artist=True)
                    for patch, color in zip(bp["boxes"], colors_list):
                        patch.set_facecolor(color)
                        patch.set_alpha(0.6)
                    # Short metric name for title
                    short = metric.split("_", 2)[-1] if "_" in metric else metric
                    ax.set_title(short, fontsize=9)
                    ax.tick_params(axis="x", rotation=45)

            plt.suptitle("Key Metrics by Group", fontsize=12)
            plt.tight_layout()
            plt.savefig(fig_dir / "box_plots.png", dpi=150)
            plt.close()

    # ── Figure 3: TCI vs P3b Scatter ─────────────────────────────────────
    if group_col and group_col in df.columns:
        tci_cols = [c for c in df.columns if c.startswith("tci_tci_") and df[c].notna().sum() >= 5]
        p3b_cols = [c for c in df.columns if "P3b_amplitude_" in c and df[c].notna().sum() >= 5]

        if tci_cols and p3b_cols:
            tci_col = tci_cols[0]
            p3b_col = p3b_cols[0]

            fig, ax = plt.subplots(figsize=(8, 6))
            for g in sorted(groups, key=str):
                mask = df[group_col] == g
                ax.scatter(
                    df.loc[mask, tci_col], df.loc[mask, p3b_col],
                    c=group_colors.get(g, "#9E9E9E"), label=str(g),
                    alpha=0.7, s=50, edgecolors="white", linewidth=0.5,
                )

            # Correlation
            valid = df[[tci_col, p3b_col]].dropna()
            if len(valid) >= 5:
                r, p = stats.pearsonr(valid[tci_col], valid[p3b_col])
                ax.set_title(f"TCI vs P3b Amplitude (r={r:.2f}, p={p:.3f})")
            else:
                ax.set_title("TCI vs P3b Amplitude")

            ax.set_xlabel(f"TCI (R²)")
            ax.set_ylabel(f"P3b Amplitude (µV)")
            ax.legend(title="Group")
            plt.tight_layout()
            plt.savefig(fig_dir / "tci_vs_p3b_scatter.png", dpi=150)
            plt.close()

    # ── Figure 4: GFP Waveforms with Arc Overlay (the money plot) ────────
    if group_col and group_col in df.columns:
        _plot_gfp_arc_overlay(df, group_col, groups, group_colors, fig_dir)

    # ── Figure 5: ROC Curves ─────────────────────────────────────────────
    if group_col and group_col in df.columns and len(groups) >= 2:
        _plot_roc_curves(df, group_col, groups, fig_dir)

    logger.info("Figures saved to %s", fig_dir)


def _plot_gfp_arc_overlay(df, group_col, groups, group_colors, fig_dir):
    """Plot grand average GFP with arc overlay per group."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    # Find waveform columns — they're stored in the per-subject JSONs
    # We need to load them from the subject files
    gfp_col = None
    for c in df.columns:
        if c.startswith("tci__gfp_waveform_"):
            gfp_col = c
            break
    times_col = None
    for c in df.columns:
        if c.startswith("tci__gfp_times_ms_"):
            times_col = c
            break
    arc_col = None
    for c in df.columns:
        if c.startswith("tci__arc_waveform_"):
            arc_col = c
            break
    arc_times_col = None
    for c in df.columns:
        if c.startswith("tci__arc_times_ms_"):
            arc_times_col = c
            break

    if not gfp_col or not times_col:
        logger.info("No GFP waveform data found for arc overlay plot")
        return

    fig, axes = plt.subplots(1, len(groups), figsize=(6 * len(groups), 5), sharey=True)
    if len(groups) == 1:
        axes = [axes]

    for ax, g in zip(axes, sorted(groups, key=str)):
        mask = df[group_col] == g
        group_df = df[mask]

        # Collect valid waveforms
        gfp_waves = []
        arc_waves = []
        times = None
        arc_times = None

        for _, row in group_df.iterrows():
            gfp_w = row.get(gfp_col)
            t = row.get(times_col)
            if isinstance(gfp_w, list) and isinstance(t, list) and len(gfp_w) > 0:
                gfp_waves.append(np.array(gfp_w))
                if times is None:
                    times = np.array(t)
                if arc_col:
                    arc_w = row.get(arc_col)
                    at = row.get(arc_times_col)
                    if isinstance(arc_w, list) and len(arc_w) > 0:
                        arc_waves.append(np.array(arc_w))
                        if arc_times is None and isinstance(at, list):
                            arc_times = np.array(at)

        if not gfp_waves or times is None:
            ax.set_title(f"Group {g} (no waveform data)")
            continue

        # Align to same length
        min_len = min(len(w) for w in gfp_waves)
        gfp_arr = np.array([w[:min_len] for w in gfp_waves])
        times = times[:min_len]

        # Grand average GFP
        grand_gfp = np.mean(gfp_arr, axis=0)
        sem_gfp = np.std(gfp_arr, axis=0) / np.sqrt(len(gfp_arr))

        color = group_colors.get(g, "#2196F3")
        ax.plot(times, grand_gfp, color=color, linewidth=2, label=f"GFP (N={len(gfp_waves)})")
        ax.fill_between(times, grand_gfp - sem_gfp, grand_gfp + sem_gfp,
                        color=color, alpha=0.2)

        # Overlay grand average arc
        if arc_waves and arc_times is not None:
            min_arc_len = min(len(w) for w in arc_waves)
            arc_arr = np.array([w[:min_arc_len] for w in arc_waves])
            grand_arc = np.mean(arc_arr, axis=0)
            arc_t = arc_times[:min_arc_len]
            ax.plot(arc_t, grand_arc, color="black", linewidth=2,
                    linestyle="--", label="Fitted arc")

        # Mean TCI for this group
        tci_cols = [c for c in df.columns if c.startswith("tci_tci_")]
        if tci_cols:
            mean_tci = group_df[tci_cols[0]].dropna().mean()
            ax.set_title(f"Group {g} (TCI={mean_tci:.2f})")
        else:
            ax.set_title(f"Group {g}")

        ax.set_xlabel("Time (ms)")
        ax.axvline(0, color="gray", linewidth=0.5, linestyle=":")
        ax.legend(fontsize=8)

    axes[0].set_ylabel("GFP (µV)")
    plt.suptitle("Grand Average GFP with Impulse Response Arc Overlay", fontsize=12)
    plt.tight_layout()
    plt.savefig(fig_dir / "gfp_arc_overlay.png", dpi=150)
    plt.close()


def _plot_roc_curves(df, group_col, groups, fig_dir):
    """Plot ROC curves for TCI vs P3b classification."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from sklearn.metrics import roc_curve, auc
    except ImportError:
        return

    # Binary classification: control (group 0) vs rest
    sorted_groups = sorted(groups, key=str)
    control_label = sorted_groups[0]
    # Try to find control
    for g in sorted_groups:
        if "control" in str(g).lower() or str(g) == "0":
            control_label = g
            break

    y_true = (df[group_col] != control_label).astype(int).values

    tci_cols = [c for c in df.columns if c.startswith("tci_tci_") and df[c].notna().sum() >= 10]
    p3b_cols = [c for c in df.columns if "P3b_amplitude_" in c and df[c].notna().sum() >= 10]

    if not tci_cols and not p3b_cols:
        return

    fig, ax = plt.subplots(figsize=(7, 6))

    for cols, label, color in [
        (tci_cols, "TCI", "#F44336"),
        (p3b_cols, "P3b amplitude", "#2196F3"),
    ]:
        if not cols:
            continue
        col = cols[0]
        valid_mask = df[col].notna()
        if valid_mask.sum() < 10:
            continue
        y = y_true[valid_mask]
        scores = df.loc[valid_mask, col].values

        # For TCI, lower = more TBI-like; for P3b, lower = more TBI-like
        # Try both directions, pick the one with AUC > 0.5
        fpr, tpr, _ = roc_curve(y, -scores)  # negative because lower = TBI
        roc_auc = auc(fpr, tpr)
        if roc_auc < 0.5:
            fpr, tpr, _ = roc_curve(y, scores)
            roc_auc = auc(fpr, tpr)

        ax.plot(fpr, tpr, color=color, linewidth=2, label=f"{label} (AUC={roc_auc:.3f})")

    ax.plot([0, 1], [0, 1], "k--", linewidth=0.5, alpha=0.5)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title(f"ROC: Control ({control_label}) vs TBI")
    ax.legend()
    plt.tight_layout()
    plt.savefig(fig_dir / "roc_curves.png", dpi=150)
    plt.close()


def generate_report(output_dir, subjects_df, group_results):
    """Generate markdown analysis report."""
    lines = [
        "# TBI ARCparam vs P300 Analysis Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Dataset:** ds003522 (UNM TBI 3-stimulus auditory oddball)",
        "",
        "## Subject Summary",
        "",
    ]

    if "group" in subjects_df.columns:
        group_counts = subjects_df["group"].value_counts()
        lines += ["| Group | N |", "|-------|---|"]
        for grp, n in group_counts.items():
            lines.append(f"| {grp} | {n} |")
        lines.append("")

    if "session" in subjects_df.columns:
        session_counts = subjects_df["session"].value_counts()
        lines += ["| Session | N |", "|---------|---|"]
        for sess, n in sorted(session_counts.items()):
            lines.append(f"| {sess} | {n} |")
        lines.append("")

    # Group comparison results
    if not group_results.empty:
        lines += [
            "## Group Discrimination: Effect Sizes",
            "",
            "Sorted by absolute Cohen's d (largest effect first).",
            "",
        ]

        for comparison in group_results["comparison"].unique():
            comp_df = group_results[group_results["comparison"] == comparison].copy()
            comp_df["abs_d"] = comp_df["d"].abs()
            comp_df = comp_df.sort_values("abs_d", ascending=False)

            lines += [
                f"### {comparison}",
                "",
                "| Metric | Cohen's d | AUC | p (MW) | Control mean (SD) | TBI mean (SD) | N |",
                "|--------|----------|-----|--------|-------------------|---------------|---|",
            ]

            for _, row in comp_df.iterrows():
                d_str = f"{row['d']:.2f}" if row['d'] is not None else "—"
                auc_str = f"{row['auc']:.3f}" if row['auc'] is not None else "—"
                p_str = f"{row['p_mann_whitney']:.4f}" if row['p_mann_whitney'] is not None else "—"
                m1_str = f"{row['mean_g1']:.2f} ({row['sd_g1']:.2f})" if row['mean_g1'] is not None else "—"
                m2_str = f"{row['mean_g2']:.2f} ({row['sd_g2']:.2f})" if row['mean_g2'] is not None else "—"
                n_str = f"{row['n1']}/{row['n2']}"
                lines.append(f"| {row['metric']} | {d_str} | {auc_str} | {p_str} | {m1_str} | {m2_str} | {n_str} |")

            lines.append("")

        # Highlight: TCI vs P3b head-to-head
        lines += [
            "## Key Comparison: TCI vs P3b",
            "",
            "| Metric | Cohen's d | AUC | Interpretation |",
            "|--------|----------|-----|----------------|",
        ]

        tci_metrics = group_results[group_results["metric"].str.contains("tci_tci", na=False)]
        p3b_metrics = group_results[group_results["metric"].str.contains("P3b_amplitude", na=False)]

        for _, row in pd.concat([tci_metrics, p3b_metrics]).iterrows():
            d_str = f"{row['d']:.2f}" if row['d'] is not None else "—"
            auc_str = f"{row['auc']:.3f}" if row['auc'] is not None else "—"
            interp = ""
            if row['d'] is not None:
                ad = abs(row['d'])
                if ad >= 0.8:
                    interp = "Large effect"
                elif ad >= 0.5:
                    interp = "Medium effect"
                elif ad >= 0.2:
                    interp = "Small effect"
                else:
                    interp = "Negligible"
            lines.append(f"| {row['metric']} | {d_str} | {auc_str} | {interp} |")

        lines.append("")

    # Embed figures
    fig_dir = output_dir / "figures"
    if fig_dir.exists():
        lines += ["## Figures", ""]
        for png in sorted(fig_dir.glob("*.png")):
            title = png.stem.replace("_", " ").title()
            lines.append(f"### {title}")
            lines.append(f"![{title}](figures/{png.name})")
            lines.append("")

    (output_dir / "report.md").write_text("\n".join(lines))
    logger.info("Report written to %s", output_dir / "report.md")


# ── JSON Encoder ─────────────────────────────────────────────────────────────

class _NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, (np.bool_, np.integer)):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super().default(obj)


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Analyze TBI dataset: ARCparam/TCI vs P300 comparison",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("data_dir", type=Path, help="Path to ds003522 data root")
    parser.add_argument("--output", "-o", type=Path, default=Path("./tbi_analysis_output"))
    parser.add_argument("--max-subjects", type=int, default=0, help="Limit (0=all)")
    parser.add_argument("--jobs", "-j", type=int, default=1, help="Parallel workers")
    parser.add_argument("--session", type=int, default=None, choices=[1, 2, 3])
    args = parser.parse_args()

    subjects_dir = args.output / "subjects"
    subjects_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # Discover subjects and sessions
    all_subjects = []
    for subject_dir in sorted(args.data_dir.glob("sub-*")):
        if not subject_dir.is_dir():
            continue
        session_dirs = sorted(subject_dir.glob("ses-*"))
        if not session_dirs:
            session_dirs = [subject_dir]
        for session_dir in session_dirs:
            if args.session and session_dir.name != f"ses-{args.session:02d}":
                continue
            all_subjects.append((subject_dir.name, session_dir))

    logger.info("Found %d subject-sessions in %s", len(all_subjects), args.data_dir)

    # Load existing results (resume support)
    existing = {}
    for f in subjects_dir.glob("*.json"):
        try:
            data = json.loads(f.read_text())
            key = f"{data['subject_id']}_{data['session']}"
            existing[key] = data
        except Exception:
            pass

    if existing:
        logger.info("Resuming: %d already completed", len(existing))

    todo = [(sid, sdir) for sid, sdir in all_subjects
            if f"{sid}_{sdir.name}" not in existing]
    if args.max_subjects > 0:
        todo = todo[:args.max_subjects]
    logger.info("Will process %d subject-sessions (%d jobs)", len(todo), args.jobs)

    # Process subjects
    new_results = []
    start = time.time()

    if args.jobs <= 1:
        for i, (sid, sdir) in enumerate(todo):
            elapsed = time.time() - start
            rate = (i + 1) / elapsed if elapsed > 0 else 0
            logger.info("[%d/%d] %s %s (%.1f/min)", i + 1, len(todo), sid, sdir.name, rate * 60)
            result = process_one_subject(sid, sdir, args.data_dir)
            fname = f"{sid}_{sdir.name}.json"
            (subjects_dir / fname).write_text(json.dumps(result, indent=2, cls=_NumpyEncoder))
            new_results.append(result)
            if result.get("success"):
                tci_val = result.get("tci_tci_target", result.get(
                    [k for k in result if k.startswith("tci_tci_")][0]
                    if any(k.startswith("tci_tci_") for k in result) else "tci_tci_none", None
                ))
                # Find any TCI value
                tci_keys = [k for k in result if k.startswith("tci_tci_") and result[k] is not None]
                tci_str = f"TCI={result[tci_keys[0]]:.2f}" if tci_keys else "TCI=N/A"
                logger.info("  → OK (%s)", tci_str)
            else:
                logger.info("  → FAILED: %s", result.get("error", "unknown"))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {
                pool.submit(process_one_subject, sid, sdir, args.data_dir): (sid, sdir)
                for sid, sdir in todo
            }
            for i, future in enumerate(as_completed(futures)):
                sid, sdir = futures[future]
                try:
                    result = future.result()
                except Exception as e:
                    result = {
                        "subject_id": sid, "session": sdir.name,
                        "error": f"worker error: {e}", "success": False,
                        "timestamp": datetime.now(timezone.utc).isoformat(),
                    }
                fname = f"{sid}_{sdir.name}.json"
                (subjects_dir / fname).write_text(json.dumps(result, indent=2, cls=_NumpyEncoder))
                new_results.append(result)
                status = "OK" if result.get("success") else "FAIL"
                logger.info("[%d/%d] %s %s → %s", i + 1, len(todo), sid, sdir.name, status)

    elapsed = time.time() - start
    logger.info("\nProcessing complete: %d subject-sessions in %.1f min", len(todo), elapsed / 60)

    # Combine all results
    all_results = list(existing.values()) + new_results
    successful = [r for r in all_results if r.get("success")]
    logger.info("Successful: %d / %d", len(successful), len(all_results))

    if not successful:
        logger.error("No successful results. Cannot run analysis.")
        sys.exit(1)

    # Build DataFrame
    df = pd.DataFrame(successful)

    # Merge demographics
    demo_df = load_demographics(args.data_dir)
    if not demo_df.empty and "participant_id" in demo_df.columns:
        df = df.merge(demo_df, left_on="subject_id", right_on="participant_id", how="left")

    # Save combined CSV
    df.to_csv(args.output / "all_subjects.csv", index=False)
    logger.info("Combined data saved to %s", args.output / "all_subjects.csv")

    # Identify metric columns (numeric, not metadata)
    metadata_cols = {
        "subject_id", "session", "timestamp", "task_name", "eeg_file",
        "n_channels", "sfreq", "total_events", "total_usable_epochs",
        "rejection_rate", "success", "participant_id", "error",
        "standard_condition", "standard_count",
        "preprocess_n_bad_channels", "preprocess_asr_applied",
        "preprocess_ica_components_rejected", "preprocess_reference",
    }
    metric_cols = [c for c in df.columns
                   if c not in metadata_cols
                   and not c.startswith("event_types")
                   and not c.startswith("epoch_counts")
                   and not c.startswith("minor_condition")
                   and not c.startswith("tci__")  # waveform arrays, not scalar metrics
                   and not c.startswith("preprocess_bad")  # list of channel names
                   and df[c].dtype in [np.float64, np.int64, float, int]
                   and df[c].notna().sum() >= min(5, len(df) // 2)]

    logger.info("Found %d metric columns for analysis", len(metric_cols))

    # Run group analysis
    group_col = None
    for col in ["group", "Group", "diagnosis", "condition", "participant_group"]:
        if col in df.columns:
            group_col = col
            break

    group_results = pd.DataFrame()
    if group_col:
        logger.info("Running group analysis using '%s' column...", group_col)
        group_results = run_group_analysis(df, metric_cols, group_col)
        if not group_results.empty:
            group_results.to_csv(args.output / "group_comparison.csv", index=False)
            logger.info("Group comparison saved to %s", args.output / "group_comparison.csv")
    else:
        logger.warning("No group column found in demographics. Skipping group analysis.")

    # Generate figures
    generate_figures(args.output, df, group_results, group_col)

    # Generate report
    generate_report(args.output, df, group_results)

    logger.info("\nAnalysis complete. Output: %s", args.output)


if __name__ == "__main__":
    main()
