#!/usr/bin/env python3
"""General-purpose ERP + ARCparam analysis pipeline.

Processes any BIDS-formatted ERP dataset: preprocessing with ASR/ICA,
TCI/ARCparam computation, ERP component extraction (N1, P2, N2, P3a, P3b),
GFP metrics, and per-subject JSON output.

Generalized from analyze_tbi.py — works for Nencki, Isbell, TBI, HBN, etc.

Usage:
    # Process Nencki oddball (50 Hz line noise, Poland)
    python scripts/analyze_erp.py ~/Data/ERP/nencki/ -o ./nencki_output --task oddball --line-freq 50

    # Process TBI session 1 (60 Hz, US)
    python scripts/analyze_erp.py ~/Data/ERP/tbi/ -o ./tbi_output --session 1

    # Auto-discover tasks, 4 workers
    python scripts/analyze_erp.py ~/Data/ERP/nencki/ -o ./nencki_output -j 4

    # Quick test with 3 subjects
    python scripts/analyze_erp.py ~/Data/ERP/nencki/ -o ./nencki_output --max-subjects 3

    # Resume interrupted run (skips completed subjects)
    python scripts/analyze_erp.py ~/Data/ERP/nencki/ -o ./nencki_output

Requirements:
    pip install mne numpy scipy pandas mne-icalabel python-picard asrpy
    pip install scikit-learn matplotlib  # for figures/classification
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

logger = logging.getLogger("analyze_erp")


# ── Pipeline Parameters ──────────────────────────────────────────────────────

PREPROCESS_PARAMS = {
    "l_freq": 0.1,
    "h_freq": 40.0,
    "notch_freq": 60.0,        # overridden by --line-freq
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


# ── Preprocessing ─────────────────────────────────────────────────────────────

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

    ica_highpass = params.get("ica_highpass", 1.0)
    raw_fit = raw.copy().filter(l_freq=ica_highpass, h_freq=None, verbose=False)

    try:
        ica.fit(raw_fit, verbose=False)
    except Exception:
        return 0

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

    Average re-reference is applied EARLY (before ASR/ICA) to remove DC offsets
    that cause SVD/LAPACK numerical failures. This is critical for .set files
    (e.g., ds003522) with unreferenced recording.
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


# ── TCI Computation ──────────────────────────────────────────────────────────

def compute_tci(evoked):
    """Compute TCI/ARCparam metrics from an Evoked object.

    Returns dict with tci, arc parameters, GFP metrics, or None on failure.
    """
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
    recovery_start_idx = np.searchsorted(times_post, 0.3)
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

    # Residual analysis — what the impulse response model doesn't explain
    residual_energy = None
    residual_metrics = {}
    if best2 and fits2[best2]["y_pred"] is not None:
        resid = gfp_smooth2 - fits2[best2]["y_pred"]
        total_e = np.sum(gfp_smooth2 ** 2)
        if total_e > 0:
            residual_energy = float(np.sum(resid ** 2) / total_e)

        # ── Temporal complexity of the residual ─────────────────────
        # These metrics capture the structure BEYOND the smooth impulse
        # response — individual component peaks, oscillatory bursts,
        # or temporal disorganization.

        if len(resid) > 5:
            # Zero crossings: how many times the residual crosses zero
            # More crossings = more temporal complexity / oscillatory content
            zero_crossings = int(np.sum(np.diff(np.sign(resid)) != 0))
            residual_metrics["residual_zero_crossings"] = zero_crossings

            # Peak count: number of local maxima in absolute residual
            # More peaks = more distinct sub-components deviating from arc
            abs_resid = np.abs(resid)
            peaks = []
            for i in range(1, len(abs_resid) - 1):
                if abs_resid[i] > abs_resid[i-1] and abs_resid[i] > abs_resid[i+1]:
                    peaks.append(i)
            residual_metrics["residual_peak_count"] = len(peaks)

            # Residual RMS (root mean square) — overall magnitude of deviations
            residual_metrics["residual_rms"] = float(np.sqrt(np.mean(resid ** 2)))

            # Temporal entropy (sample entropy approximation)
            # High entropy = unstructured/noisy residual
            # Low entropy = structured/predictable residual (clear component peaks)
            resid_norm = resid / (np.std(resid) + 1e-10)
            # Use binned histogram as entropy estimate
            hist, _ = np.histogram(resid_norm, bins=20, density=True)
            hist = hist[hist > 0]  # remove zeros for log
            if len(hist) > 0:
                entropy = -float(np.sum(hist * np.log2(hist + 1e-10)) * (resid_norm.max() - resid_norm.min()) / 20)
                residual_metrics["residual_entropy"] = entropy

            # Autocorrelation at lag 1 — how structured/smooth is the residual?
            # High autocorrelation = smooth structured residual (components)
            # Low/zero = noise-like
            if np.std(resid) > 0:
                resid_centered = resid - np.mean(resid)
                ac = np.correlate(resid_centered, resid_centered, mode="full")
                ac = ac[len(ac) // 2:]
                if ac[0] > 0:
                    residual_metrics["residual_autocorr_lag1"] = float(ac[1] / ac[0])

            # Maximum residual deviation and its latency
            # Where does the arc model most disagree with the actual GFP?
            # This often corresponds to the strongest individual component peak
            max_dev_idx = np.argmax(np.abs(resid))
            residual_metrics["residual_max_deviation_uv"] = float(resid[max_dev_idx])
            residual_metrics["residual_max_deviation_latency_ms"] = float(
                times_post[max_dev_idx] * 1000
            )

            # Ratio of structured vs unstructured residual
            # Smooth the residual and compare energy of smoothed vs raw
            # High ratio = residual is mostly smooth (component peaks)
            # Low ratio = residual is mostly noise
            if sfreq > 0:
                try:
                    resid_smooth = _lowpass_filter(resid, sfreq, 3.0)
                    smooth_e = np.sum(resid_smooth ** 2)
                    raw_e = np.sum(resid ** 2)
                    if raw_e > 0:
                        residual_metrics["residual_structure_ratio"] = float(smooth_e / raw_e)
                except Exception:
                    pass

    # Store waveforms for grand average plotting
    arc_waveform = None
    if best2 and fits2[best2]["y_pred"] is not None:
        arc_waveform = fits2[best2]["y_pred"].tolist()

    # Extract per-model fitted parameters
    model_params = {}
    for model_name in ["alpha", "gamma", "lognormal"]:
        fit = fits2.get(model_name, {})
        for pname, pval in fit.get("params", {}).items():
            model_params[f"{model_name}_{pname}"] = pval

    # Derived gamma metrics
    gamma_params = fits2.get("gamma", {}).get("params", {})
    if gamma_params.get("n") and gamma_params.get("tau"):
        model_params["gamma_peak_time_s"] = (gamma_params["n"] - 1) * gamma_params["tau"]
        model_params["gamma_total_duration_s"] = gamma_params["n"] * gamma_params["tau"]

    return {
        "tci": tci,
        "best_model": best_model,
        "arc_natural_frequency_hz": arc_nat_freq,
        "arc_peak_latency_ms": peak_time2 * 1000,
        "arc_amplitude_uv": peak_amp2,
        "smoothing_cutoff_hz": float(cutoff),
        "residual_energy": residual_energy,
        # Residual temporal complexity metrics
        **residual_metrics,
        "alpha_r2": fits2.get("alpha", {}).get("r_squared"),
        "gamma_r2": fits2.get("gamma", {}).get("r_squared"),
        "lognormal_r2": fits2.get("lognormal", {}).get("r_squared"),
        **model_params,
        "gfp_peak_amplitude": gfp_peak_amp,
        "gfp_peak_latency_ms": gfp_peak_lat,
        "gfp_recovery_ms": gfp_recovery_ms,
        "_gfp_waveform": gfp.tolist(),
        "_gfp_times_ms": (times * 1000).tolist(),
        "_arc_waveform": arc_waveform,
        "_arc_times_ms": (times_post * 1000).tolist() if arc_waveform else None,
    }


# ── ERP Component Extraction (research-grade) ───────────────────────────────
#
# Following Luck (2014) and Kappenman et al. (2021, ERP CORE) recommendations:
#   - Mean amplitude in window: primary metric (most reliable across subjects)
#   - 50% fractional area latency: more stable than peak latency
#   - Peak amplitude/latency: secondary, for backwards compatibility
#   - Measured at ALL available component channels, not just one
#   - Primary channel reported separately for the canonical norm metric

def _fractional_area_latency(data, times_ms, polarity, fraction=0.5):
    """Compute 50% fractional area latency.

    The latency at which the integral of the rectified (polarity-correct)
    waveform reaches 50% of its total area. More reliable than peak latency
    because it's less sensitive to noise (Luck, 2014, ch. 9).

    Args:
        data: amplitude values in µV within the component window
        times_ms: corresponding time values in ms
        polarity: "positive" or "negative"
        fraction: area fraction (default 0.5 = 50%)

    Returns:
        Fractional area latency in ms, or None if undetermined.
    """
    if len(data) < 2:
        return None

    # Rectify according to polarity (so we're integrating the component, not noise)
    if polarity == "negative":
        rectified = np.maximum(-data, 0)
    else:
        rectified = np.maximum(data, 0)

    total_area = np.trapz(rectified, times_ms)
    if total_area <= 0:
        return None

    # Cumulative integral
    cumulative = np.zeros(len(rectified))
    for i in range(1, len(rectified)):
        cumulative[i] = cumulative[i - 1] + np.trapz(
            rectified[i - 1:i + 1], times_ms[i - 1:i + 1]
        )

    # Find where cumulative reaches fraction of total
    threshold = fraction * total_area
    for i in range(len(cumulative)):
        if cumulative[i] >= threshold:
            # Linear interpolation for sub-sample precision
            if i > 0 and cumulative[i] != cumulative[i - 1]:
                frac = (threshold - cumulative[i - 1]) / (cumulative[i] - cumulative[i - 1])
                return float(times_ms[i - 1] + frac * (times_ms[i] - times_ms[i - 1]))
            return float(times_ms[i])

    return float(times_ms[-1])


def extract_component(evoked, comp_name, comp_def):
    """Extract comprehensive metrics for an ERP component.

    Measures at ALL available channels for the component, reports:
    - Mean amplitude in window (primary metric for norms)
    - 50% fractional area latency (primary latency for norms)
    - Peak amplitude and latency (secondary, for compatibility)
    - Per-channel measurements
    - Cross-channel average

    Args:
        evoked: MNE Evoked object
        comp_name: Component name (e.g., "P3b")
        comp_def: Component definition dict from COMPONENT_DEFS

    Returns:
        Dict of metrics, including per-channel and summary values.
    """
    tmin_s = comp_def["tmin"] / 1000.0
    tmax_s = comp_def["tmax"] / 1000.0
    polarity = comp_def["polarity"]
    primary_ch = comp_def["primary"]

    times = evoked.times
    mask = (times >= tmin_s) & (times <= tmax_s)
    times_window = times[mask] * 1000  # ms

    if len(times_window) == 0:
        return {"mean_amplitude": None, "fal50": None, "peak_amplitude": None,
                "peak_latency": None, "primary_channel": None, "n_channels": 0}

    available = [ch for ch in comp_def["channels"] if ch in evoked.ch_names]
    if not available:
        return {"mean_amplitude": None, "fal50": None, "peak_amplitude": None,
                "peak_latency": None, "primary_channel": None, "n_channels": 0}

    result = {"n_channels": len(available)}

    # ── Measure at each available channel ──────────────────────────────
    ch_mean_amps = []
    ch_peak_amps = []
    ch_peak_lats = []
    ch_fal50s = []

    for ch in available:
        ch_idx = evoked.ch_names.index(ch)
        data_ch = evoked.data[ch_idx, mask] * 1e6  # V → µV

        # Mean amplitude in window (primary metric)
        mean_amp = float(np.mean(data_ch))
        ch_mean_amps.append(mean_amp)

        # Peak amplitude and latency
        if polarity == "negative":
            peak_idx = np.argmin(data_ch)
        else:
            peak_idx = np.argmax(data_ch)
        peak_amp = float(data_ch[peak_idx])
        peak_lat = float(times_window[peak_idx])
        ch_peak_amps.append(peak_amp)
        ch_peak_lats.append(peak_lat)

        # 50% fractional area latency
        fal = _fractional_area_latency(data_ch, times_window, polarity)
        if fal is not None:
            ch_fal50s.append(fal)

        # Store per-channel results
        result[f"mean_amp_{ch}"] = mean_amp
        result[f"peak_amp_{ch}"] = peak_amp
        result[f"peak_lat_{ch}"] = peak_lat
        if fal is not None:
            result[f"fal50_{ch}"] = fal

    # ── Primary channel metrics (the canonical measurement site) ──────
    if primary_ch in available:
        ch_idx = available.index(primary_ch)
        result["mean_amplitude"] = ch_mean_amps[ch_idx]
        result["peak_amplitude"] = ch_peak_amps[ch_idx]
        result["peak_latency"] = ch_peak_lats[ch_idx]
        if ch_idx < len(ch_fal50s):
            result["fal50"] = ch_fal50s[ch_idx]
        else:
            result["fal50"] = ch_fal50s[0] if ch_fal50s else None
        result["primary_channel"] = primary_ch
    else:
        # Primary not available — use first available channel
        result["mean_amplitude"] = ch_mean_amps[0]
        result["peak_amplitude"] = ch_peak_amps[0]
        result["peak_latency"] = ch_peak_lats[0]
        result["fal50"] = ch_fal50s[0] if ch_fal50s else None
        result["primary_channel"] = available[0]

    # ── Cross-channel average (robust against single-channel noise) ───
    result["mean_amplitude_avg"] = float(np.mean(ch_mean_amps))
    result["peak_amplitude_avg"] = float(np.mean(ch_peak_amps))
    if ch_fal50s:
        result["fal50_avg"] = float(np.mean(ch_fal50s))

    # ── Legacy fields for backwards compatibility ─────────────────────
    result["amplitude"] = result["peak_amplitude"]  # old name
    result["latency"] = result["peak_latency"]      # old name
    result["channel"] = result["primary_channel"]    # old name

    return result


# ── BIDS Discovery ──────────────────────────────────────────────────────────

def discover_tasks(data_dir):
    """Auto-discover task names from BIDS filenames."""
    tasks = set()
    for eeg_dir in data_dir.rglob("eeg"):
        for f in eeg_dir.iterdir():
            name = f.name
            if "_task-" in name:
                task = name.split("_task-")[1].split("_")[0]
                tasks.add(task)
    return sorted(tasks)


def discover_events_from_tsv(events_tsv_path):
    """Read BIDS events.tsv and map event types to roles.

    Returns a dict mapping event_type strings to condition labels.
    Uses trial counts: most frequent = standard, others = deviant/target.
    """
    try:
        df = pd.read_csv(events_tsv_path, sep="\t")
    except Exception:
        return {}

    # Find the event type column
    type_col = None
    for col in ["event_type", "trial_type", "value", "stim_type"]:
        if col in df.columns:
            type_col = col
            break
    if type_col is None:
        return {}

    # Count events per type (exclude responses)
    counts = {}
    for val in df[type_col].dropna().unique():
        val_str = str(val).strip()
        # Skip response markers
        if val_str in ("S  1", "S 1", "response", "resp", "button"):
            continue
        # Skip boundary/start markers
        if val_str in ("S 10", "S 12", "S10", "S12", "boundary", "New Segment"):
            continue
        n = len(df[df[type_col] == val])
        if n > 0:
            counts[val_str] = n

    if not counts:
        return {}

    # Sort by count descending
    sorted_events = sorted(counts.items(), key=lambda x: x[1], reverse=True)

    # Assign roles: most frequent = standard, rest by count
    event_map = {}
    if len(sorted_events) == 1:
        event_map[sorted_events[0][0]] = "stimulus"
    elif len(sorted_events) == 2:
        event_map[sorted_events[0][0]] = "standard"
        event_map[sorted_events[1][0]] = "target"
    else:
        # 3+ event types: standard (most), target (2nd), deviant(s)
        event_map[sorted_events[0][0]] = "standard"
        # For 3-stimulus oddball: 2nd most frequent is often deviant, 3rd is target
        # But this varies — use count ratios to decide
        # If counts are roughly 70%/15%/15%, it's standard/deviant/target
        total = sum(counts.values())
        for i, (evt, cnt) in enumerate(sorted_events[1:], 1):
            ratio = cnt / total
            if i == 1 and ratio < 0.25:
                # Second most frequent but rare → deviant
                event_map[evt] = "deviant"
            elif i == 1:
                event_map[evt] = "target"
            elif i == 2:
                # Third: if first non-standard was deviant, this is target
                prev_role = list(event_map.values())[-1]
                if prev_role == "deviant":
                    event_map[evt] = "target"
                else:
                    event_map[evt] = "deviant"
            else:
                event_map[evt] = f"condition_{i}"

    return event_map


def find_eeg_file(eeg_dir, task=None):
    """Find the EEG file for a given task in a BIDS eeg directory.

    Returns (filepath, task_name) or (None, None).
    """
    extensions = ["*.vhdr", "*.set", "*.edf", "*.bdf", "*.fif"]

    if task:
        # Look for specific task
        for ext in extensions:
            matches = sorted(eeg_dir.glob(f"*task-{task}*{ext[1:]}"))
            if matches:
                return matches[0], task

    # Auto-discover: try known ERP task names first, then any file
    erp_tasks = [
        "oddball", "ThreeStimAuditoryOddball", "3AOB", "auditoryoddball",
        "visualoddball", "gonogo", "GoNoGo", "msit", "MSIT",
        "MMN", "mmn", "flanker", "Flanker", "stroop", "Stroop",
        "P300", "p300", "ERP", "erp",
    ]
    for task_name in erp_tasks:
        for ext in extensions:
            matches = sorted(eeg_dir.glob(f"*task-{task_name}*{ext[1:]}"))
            if matches:
                return matches[0], task_name

    # Fall back to any EEG file
    for ext in extensions:
        matches = sorted(eeg_dir.glob(ext))
        if matches:
            # Extract task name from filename
            fname = matches[0].name
            if "_task-" in fname:
                task_name = fname.split("_task-")[1].split("_")[0]
            else:
                task_name = "unknown"
            return matches[0], task_name

    return None, None


# ── Per-Subject Processing ──────────────────────────────────────────────────

def process_one_subject(subject_id, session_dir, data_dir, task_filter,
                        preprocess_params, demographics=None):
    """Process one subject-session: preprocess, epoch, extract all metrics.

    Args:
        subject_id: BIDS subject ID (e.g., "sub-01")
        session_dir: Path to session directory (or subject dir if no sessions)
        data_dir: Path to dataset root (for loading events.tsv)
        task_filter: Specific task to process, or None for auto-discover
        preprocess_params: Preprocessing parameter dict
        demographics: Optional dict with age, sex, group, handedness for this subject
    """
    demo = demographics or {}
    result = {
        "subject_id": subject_id,
        "session": session_dir.name if "ses-" in session_dir.name else "none",
        "dataset": data_dir.name,
        "timestamp": datetime.now(timezone.utc).isoformat(),
        # Demographics — stored in subject JSON for self-contained norms
        "age": demo.get("age"),
        "sex": demo.get("sex"),
        "group": demo.get("group"),
        "handedness": demo.get("handedness"),
    }

    # Find eeg directory
    eeg_dir = session_dir / "eeg"
    if not eeg_dir.exists():
        # Some datasets put EEG directly in subject dir
        eeg_dir = session_dir
        if not any(eeg_dir.glob("*.vhdr")) and not any(eeg_dir.glob("*.set")):
            result["error"] = "no eeg/ directory"
            return result

    # Find EEG file
    eeg_file, task_name = find_eeg_file(eeg_dir, task_filter)
    if eeg_file is None:
        result["error"] = f"no EEG file found (task_filter={task_filter})"
        return result

    result["eeg_file"] = str(eeg_file)
    result["task_name"] = task_name

    # Look for events.tsv
    events_tsv = None
    for f in eeg_dir.glob(f"*task-{task_name}*events.tsv"):
        events_tsv = f
        break
    if events_tsv is None:
        for f in eeg_dir.glob("*events.tsv"):
            events_tsv = f
            break

    # Discover event roles from events.tsv
    event_roles = {}
    if events_tsv:
        event_roles = discover_events_from_tsv(events_tsv)
        result["event_roles"] = event_roles

    try:
        # Load raw
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            raw = mne.io.read_raw(str(eeg_file), preload=True, verbose=False)

        # Pick EEG channels only
        eeg_picks = [ch for ch in raw.ch_names if ch not in NON_EEG_CHANNELS]
        raw.pick(eeg_picks)
        result["n_channels"] = len(raw.ch_names)
        result["sfreq"] = raw.info["sfreq"]

        # Extract events BEFORE preprocessing
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        result["event_types"] = {
            name: int(np.sum(events[:, 2] == eid))
            for name, eid in event_id.items()
        }
        result["total_events"] = len(events)

        # Full preprocessing
        raw, preprocess_info = preprocess_raw(raw, preprocess_params)
        result.update({
            f"preprocess_{k}": v for k, v in preprocess_info.items()
            if not isinstance(v, list) or len(v) <= 10
        })

        # Re-extract events after preprocessing
        events, event_id = mne.events_from_annotations(raw, verbose=False)

        # Create epochs (event_repeated="merge" handles duplicate timestamps)
        epochs = mne.Epochs(
            raw, events, event_id=event_id,
            tmin=EPOCH_PARAMS["tmin"],
            tmax=EPOCH_PARAMS["tmax"],
            baseline=EPOCH_PARAMS["baseline"],
            reject={"eeg": EPOCH_PARAMS["reject_uv"] * 1e-6},
            preload=True,
            verbose=False,
            event_repeated="merge",
        )

        result["epoch_counts"] = {
            cond: len(epochs[cond]) for cond in epochs.event_id
        }
        result["total_usable_epochs"] = len(epochs)
        result["rejection_rate"] = round(
            1.0 - len(epochs) / max(len(events), 1), 3
        )

        # Map MNE event names to roles if we have them
        # MNE creates annotations like "Stimulus/S  5" from BrainVision,
        # or "S  5" from EEGLAB .set — match against event_roles flexibly
        cond_to_role = {}
        for mne_name in epochs.event_id:
            matched = False
            for evt_str, role in event_roles.items():
                evt_stripped = evt_str.strip()
                mne_stripped = mne_name.strip()
                # Direct match
                if evt_stripped == mne_stripped:
                    cond_to_role[mne_name] = role
                    matched = True
                    break
                # MNE wraps BrainVision annotations: "Stimulus/S  5" contains "S  5"
                if evt_stripped in mne_stripped:
                    cond_to_role[mne_name] = role
                    matched = True
                    break
            if not matched:
                cond_to_role[mne_name] = mne_name.replace(" ", "_").replace("/", "_")

        result["condition_map"] = cond_to_role

        # Process each condition
        for cond_name in epochs.event_id:
            if len(epochs[cond_name]) < EPOCH_PARAMS["min_epochs"]:
                continue

            evoked = epochs[cond_name].average()
            # Use role name if available, else sanitized event name
            cond_key = cond_to_role.get(cond_name, cond_name)
            cond_key = cond_key.replace(" ", "_").replace("/", "_")

            # TCI/ARCparam
            tci_result = compute_tci(evoked)
            if tci_result:
                for k, v in tci_result.items():
                    result[f"tci_{k}_{cond_key}"] = v

            # ERP components (research-grade extraction)
            for comp_name, comp_def in COMPONENT_DEFS.items():
                comp = extract_component(evoked, comp_name, comp_def)
                for k, v in comp.items():
                    result[f"{comp_name}_{k}_{cond_key}"] = v

            # Save evoked waveform for tPCA post-processing
            # Stored as _evoked_{condition} with channels and times
            result[f"_evoked_data_{cond_key}"] = (evoked.data * 1e6).tolist()  # V → µV
            result[f"_evoked_ch_names_{cond_key}"] = list(evoked.ch_names)
            result[f"_evoked_times_{cond_key}"] = evoked.times.tolist()

        # Identify standard/target/deviant by epoch count
        cond_names = list(epochs.event_id.keys())
        if len(cond_names) >= 2:
            cond_counts = {c: len(epochs[c]) for c in cond_names}
            sorted_conds = sorted(cond_counts, key=cond_counts.get, reverse=True)
            result["standard_condition"] = sorted_conds[0]
            result["standard_count"] = cond_counts[sorted_conds[0]]
            for minor_cond in sorted_conds[1:]:
                result[f"minor_condition_{minor_cond}"] = cond_counts[minor_cond]

        result["success"] = True

    except Exception as e:
        result["error"] = str(e)
        result["success"] = False

    return result


# ── Demographics Loading ────────────────────────────────────────────────────

def load_demographics(data_dir):
    """Load participants.tsv and return DataFrame with normalized columns."""
    participants = data_dir / "participants.tsv"
    if not participants.exists():
        logger.warning("participants.tsv not found in %s", data_dir)
        return pd.DataFrame()

    df = pd.read_csv(participants, sep="\t")

    # Normalize group column name
    for col in ["Group", "group", "diagnosis", "condition", "participant_group"]:
        if col in df.columns and col != "group":
            df.rename(columns={col: "group"}, inplace=True)
            break

    return df


# ── Statistical Analysis ────────────────────────────────────────────────────

def compute_effect_size(group1, group2):
    """Compute Cohen's d, Mann-Whitney U, and AUC."""
    g1 = np.array([x for x in group1 if x is not None and not np.isnan(x)])
    g2 = np.array([x for x in group2 if x is not None and not np.isnan(x)])

    if len(g1) < 3 or len(g2) < 3:
        return {"d": None, "p": None, "auc": None, "n1": len(g1), "n2": len(g2)}

    pooled_sd = np.sqrt(
        ((len(g1) - 1) * np.var(g1, ddof=1) + (len(g2) - 1) * np.var(g2, ddof=1))
        / (len(g1) + len(g2) - 2)
    )
    d = (np.mean(g1) - np.mean(g2)) / pooled_sd if pooled_sd > 0 else 0.0

    try:
        stat, p = stats.mannwhitneyu(g1, g2, alternative="two-sided")
        auc = stat / (len(g1) * len(g2))
        if auc < 0.5:
            auc = 1.0 - auc
    except Exception:
        p = None
        auc = None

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
    control_label = None
    for label in groups:
        if label and "control" in str(label).lower():
            control_label = label
            break
    if control_label is None:
        # Try numeric: 0 often = control
        for label in groups:
            if str(label) == "0":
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

def generate_figures(output_dir, df, group_results, group_col, dataset_name):
    """Generate analysis figures."""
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
    group_colors = {}
    palette = ["#2196F3", "#F44336", "#FF9800", "#4CAF50", "#9C27B0"]
    for i, g in enumerate(sorted(groups, key=str)):
        group_colors[g] = palette[i % len(palette)]

    # Forest plot
    if not group_results.empty:
        for comparison in group_results["comparison"].unique():
            comp_df = group_results[group_results["comparison"] == comparison].copy()
            comp_df = comp_df.dropna(subset=["d"])
            if comp_df.empty:
                continue
            comp_df["abs_d"] = comp_df["d"].abs()
            comp_df = comp_df.sort_values("abs_d", ascending=True).tail(20)

            fig, ax = plt.subplots(figsize=(10, max(4, len(comp_df) * 0.4)))
            colors = []
            for m in comp_df["metric"]:
                if "tci_tci" in str(m):
                    colors.append("#F44336")
                elif "P3b" in str(m) or "P3a" in str(m):
                    colors.append("#2196F3")
                elif "gfp" in str(m):
                    colors.append("#4CAF50")
                elif "arc" in str(m):
                    colors.append("#FF9800")
                else:
                    colors.append("#9E9E9E")

            ax.barh(range(len(comp_df)), comp_df["d"].values, color=colors)
            ax.set_yticks(range(len(comp_df)))
            ax.set_yticklabels(comp_df["metric"].values, fontsize=8)
            ax.set_xlabel("Cohen's d")
            ax.set_title(f"Effect Sizes: {comparison} ({dataset_name})")
            ax.axvline(0, color="black", linewidth=0.5)
            ax.axvline(0.2, color="gray", linewidth=0.5, linestyle="--", alpha=0.5)
            ax.axvline(-0.2, color="gray", linewidth=0.5, linestyle="--", alpha=0.5)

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

    # Box plots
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
                    short = metric.split("_", 2)[-1] if "_" in metric else metric
                    ax.set_title(short, fontsize=9)
                    ax.tick_params(axis="x", rotation=45)

            plt.suptitle(f"Key Metrics by Group ({dataset_name})", fontsize=12)
            plt.tight_layout()
            plt.savefig(fig_dir / "box_plots.png", dpi=150)
            plt.close()

    # Distribution plots for healthy norms (no group col)
    if not group_col or group_col not in df.columns:
        _plot_distributions(df, fig_dir, dataset_name)

    logger.info("Figures saved to %s", fig_dir)


def _plot_distributions(df, fig_dir, dataset_name):
    """Plot metric distributions for normative datasets (no group comparison)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    # Find key metrics
    metrics = []
    for pattern in ["tci_tci_", "P3b_amplitude_", "P3a_amplitude_",
                    "N1_amplitude_", "N2_amplitude_",
                    "tci_gfp_recovery_ms_", "tci_gfp_peak_amplitude_"]:
        matches = [c for c in df.columns if pattern in c and df[c].notna().sum() >= 5]
        if matches:
            metrics.append(matches[0])

    if not metrics:
        return

    n = len(metrics)
    cols = min(4, n)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4 * cols, 3.5 * rows))
    if n == 1:
        axes = np.array([axes])
    axes = axes.flatten()

    for i, metric in enumerate(metrics):
        vals = df[metric].dropna().values
        ax = axes[i]
        ax.hist(vals, bins=20, color="#2196F3", alpha=0.7, edgecolor="white")
        ax.axvline(np.mean(vals), color="red", linestyle="--", linewidth=1.5,
                   label=f"mean={np.mean(vals):.2f}")
        ax.axvline(np.median(vals), color="green", linestyle=":", linewidth=1.5,
                   label=f"median={np.median(vals):.2f}")
        short = metric.split("_", 2)[-1] if "_" in metric else metric
        ax.set_title(short, fontsize=9)
        ax.legend(fontsize=7)

    for i in range(n, len(axes)):
        axes[i].set_visible(False)

    plt.suptitle(f"Metric Distributions ({dataset_name}, N={len(df)})", fontsize=12)
    plt.tight_layout()
    plt.savefig(fig_dir / "distributions.png", dpi=150)
    plt.close()


# ── Report Generation ────────────────────────────────────────────────────────

def generate_report(output_dir, df, group_results, dataset_name, group_col):
    """Generate markdown analysis report."""
    lines = [
        f"# ERP Analysis Report — {dataset_name}",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Pipeline:** analyze_erp.py (generalized ERP + ARCparam pipeline)",
        f"**Subjects processed:** {len(df)}",
        "",
    ]

    # Task summary
    if "task_name" in df.columns:
        task_counts = df["task_name"].value_counts()
        lines += ["## Tasks", "", "| Task | N |", "|------|---|"]
        for task, n in task_counts.items():
            lines.append(f"| {task} | {n} |")
        lines.append("")

    # Group summary
    if group_col and group_col in df.columns:
        group_counts = df[group_col].value_counts()
        lines += ["## Groups", "", "| Group | N |", "|-------|---|"]
        for grp, n in group_counts.items():
            lines.append(f"| {grp} | {n} |")
        lines.append("")

    # Session summary
    if "session" in df.columns:
        session_counts = df["session"].value_counts()
        if len(session_counts) > 1 or session_counts.index[0] != "none":
            lines += ["## Sessions", "", "| Session | N |", "|---------|---|"]
            for sess, n in sorted(session_counts.items()):
                lines.append(f"| {sess} | {n} |")
            lines.append("")

    # Summary statistics for key metrics
    lines += ["## Key Metrics Summary", ""]
    key_patterns = ["tci_tci_", "P3b_amplitude_", "P3a_amplitude_",
                    "tci_gfp_recovery_ms_", "tci_gfp_peak_amplitude_",
                    "tci_arc_natural_frequency"]
    lines += ["| Metric | N | Mean | SD | Min | Max |",
              "|--------|---|------|-----|-----|-----|"]
    for pattern in key_patterns:
        matches = [c for c in df.columns if pattern in c and df[c].notna().sum() >= 3]
        for col in matches[:1]:
            vals = df[col].dropna()
            short = col.split("_", 2)[-1] if "_" in col else col
            lines.append(
                f"| {short} | {len(vals)} | {vals.mean():.3f} | "
                f"{vals.std():.3f} | {vals.min():.3f} | {vals.max():.3f} |"
            )
    lines.append("")

    # Group comparison results
    if not group_results.empty:
        lines += [
            "## Group Discrimination: Effect Sizes",
            "",
            "Sorted by absolute Cohen's d.",
            "",
        ]
        for comparison in group_results["comparison"].unique():
            comp_df = group_results[group_results["comparison"] == comparison].copy()
            comp_df = comp_df.dropna(subset=["d"])
            if comp_df.empty:
                continue
            comp_df["abs_d"] = comp_df["d"].abs()
            comp_df = comp_df.sort_values("abs_d", ascending=False)

            lines += [
                f"### {comparison}",
                "",
                "| Metric | d | AUC | p (MW) | G1 mean (SD) | G2 mean (SD) | N |",
                "|--------|---|-----|--------|--------------|--------------|---|",
            ]
            for _, row in comp_df.head(30).iterrows():
                d_str = f"{row['d']:.2f}" if row['d'] is not None else "-"
                auc_str = f"{row['auc']:.3f}" if row['auc'] is not None else "-"
                p_str = f"{row['p_mann_whitney']:.4f}" if row['p_mann_whitney'] is not None else "-"
                m1 = f"{row['mean_g1']:.2f} ({row['sd_g1']:.2f})" if row['mean_g1'] is not None else "-"
                m2 = f"{row['mean_g2']:.2f} ({row['sd_g2']:.2f})" if row['mean_g2'] is not None else "-"
                lines.append(f"| {row['metric']} | {d_str} | {auc_str} | {p_str} | {m1} | {m2} | {row['n1']}/{row['n2']} |")
            lines.append("")

    # Figures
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


# ── JSON Encoder ────────────────────────────────────────────────────────────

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
        description="General-purpose ERP + ARCparam analysis pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("data_dir", type=Path,
                        help="Path to BIDS dataset root")
    parser.add_argument("--output", "-o", type=Path,
                        default=Path("./erp_analysis_output"),
                        help="Output directory")
    parser.add_argument("--task", "-t", type=str, default=None,
                        help="Task name to process (auto-discover if not set)")
    parser.add_argument("--session", "-s", type=int, default=None,
                        help="Session number to process (all if not set)")
    parser.add_argument("--line-freq", type=float, default=60.0,
                        help="Line noise frequency in Hz (60=US, 50=Europe)")
    parser.add_argument("--max-subjects", type=int, default=0,
                        help="Max subjects to process (0=all)")
    parser.add_argument("--jobs", "-j", type=int, default=1,
                        help="Parallel workers")
    parser.add_argument("--skip-group-analysis", action="store_true",
                        help="Skip group comparison (e.g., for healthy norms)")
    args = parser.parse_args()

    # Setup
    subjects_dir = args.output / "subjects"
    subjects_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # Configure preprocessing
    preprocess_params = PREPROCESS_PARAMS.copy()
    preprocess_params["notch_freq"] = args.line_freq

    # Dataset name for reports
    dataset_name = args.data_dir.name

    # Auto-discover tasks if not specified
    if args.task:
        logger.info("Task filter: %s", args.task)
    else:
        available_tasks = discover_tasks(args.data_dir)
        logger.info("Available tasks: %s", available_tasks)

    # Discover subjects and sessions
    all_subjects = []
    for subject_dir in sorted(args.data_dir.glob("sub-*")):
        if not subject_dir.is_dir():
            continue
        session_dirs = sorted(subject_dir.glob("ses-*"))
        if not session_dirs:
            # No sessions — subject dir contains eeg/ directly
            session_dirs = [subject_dir]
        for session_dir in session_dirs:
            if args.session is not None:
                # Support both zero-padded (ses-01) and unpadded (ses-1)
                expected = [f"ses-{args.session:02d}", f"ses-{args.session}"]
                if session_dir.name not in expected and session_dir != subject_dir:
                    continue
            all_subjects.append((subject_dir.name, session_dir))

    logger.info("Found %d subject-sessions in %s", len(all_subjects), args.data_dir)

    # Load existing results (resume support)
    existing = {}
    for f in subjects_dir.glob("*.json"):
        try:
            data = json.loads(f.read_text())
            key = f"{data['subject_id']}_{data['session']}"
            if args.task:
                key += f"_{args.task}"
            existing[key] = data
        except Exception:
            pass

    if existing:
        logger.info("Resuming: %d already completed", len(existing))

    def _make_key(sid, sdir):
        sess = sdir.name if "ses-" in sdir.name else "none"
        key = f"{sid}_{sess}"
        if args.task:
            key += f"_{args.task}"
        return key

    todo = [(sid, sdir) for sid, sdir in all_subjects
            if _make_key(sid, sdir) not in existing]
    if args.max_subjects > 0:
        todo = todo[:args.max_subjects]
    logger.info("Will process %d subject-sessions (%d jobs)", len(todo), args.jobs)

    # Load demographics for all subjects (age, sex, group, handedness)
    import re as _re
    demo_df = load_demographics(args.data_dir)
    demo_lookup = {}
    if not demo_df.empty and "participant_id" in demo_df.columns:
        for _, row in demo_df.iterrows():
            sid = row["participant_id"]
            age = row.get("age")
            # Handle grouped ages (e.g., "18 to 22")
            if age is None or (isinstance(age, float) and np.isnan(age)):
                age_grouped = row.get("Age_Grouped")
                if age_grouped and isinstance(age_grouped, str):
                    m = _re.match(r"(\d+)\s*to\s*(\d+)", str(age_grouped))
                    if m:
                        age = (int(m.group(1)) + int(m.group(2))) / 2.0
            sex = row.get("sex") or row.get("Gender")
            group = None
            for gcol in ["group", "Group", "diagnosis"]:
                if gcol in row.index and row.get(gcol) is not None:
                    gval = row[gcol]
                    if not (isinstance(gval, float) and np.isnan(gval)):
                        group = gval
                        break
            handedness = row.get("Handedness") or row.get("handedness")
            demo_lookup[sid] = {
                "age": float(age) if age is not None and not (isinstance(age, float) and np.isnan(age)) else None,
                "sex": str(sex) if sex is not None and not (isinstance(sex, float) and np.isnan(sex)) else None,
                "group": group,
                "handedness": str(handedness) if handedness is not None and not (isinstance(handedness, float) and np.isnan(handedness)) else None,
            }
        logger.info("Demographics loaded for %d subjects", len(demo_lookup))

    # Save run configuration
    run_config = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "data_dir": str(args.data_dir),
        "output": str(args.output),
        "task": args.task,
        "session": args.session,
        "line_freq": args.line_freq,
        "max_subjects": args.max_subjects,
        "jobs": args.jobs,
        "preprocess_params": preprocess_params,
        "epoch_params": EPOCH_PARAMS,
        "component_defs": COMPONENT_DEFS,
        "tci_params": TCI_PARAMS,
    }
    (args.output / "run_config.json").write_text(
        json.dumps(run_config, indent=2, cls=_NumpyEncoder)
    )

    # Process subjects
    new_results = []
    start = time.time()

    if args.jobs <= 1:
        for i, (sid, sdir) in enumerate(todo):
            elapsed = time.time() - start
            rate = (i + 1) / elapsed if elapsed > 0 else 0
            logger.info("[%d/%d] %s %s (%.1f/min)",
                        i + 1, len(todo), sid, sdir.name, rate * 60)
            result = process_one_subject(sid, sdir, args.data_dir, args.task,
                                         preprocess_params,
                                         demographics=demo_lookup.get(sid))
            sess = sdir.name if "ses-" in sdir.name else "none"
            task_suffix = f"_{args.task}" if args.task else ""
            fname = f"{sid}_{sess}{task_suffix}.json"
            (subjects_dir / fname).write_text(
                json.dumps(result, indent=2, cls=_NumpyEncoder)
            )
            new_results.append(result)
            if result.get("success"):
                tci_keys = [k for k in result
                            if k.startswith("tci_tci_") and result[k] is not None]
                tci_str = f"TCI={result[tci_keys[0]]:.2f}" if tci_keys else "TCI=N/A"
                logger.info("  -> OK (%s)", tci_str)
            else:
                logger.info("  -> FAILED: %s", result.get("error", "unknown"))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {
                pool.submit(process_one_subject, sid, sdir, args.data_dir,
                            args.task, preprocess_params,
                            demo_lookup.get(sid)): (sid, sdir)
                for sid, sdir in todo
            }
            for i, future in enumerate(as_completed(futures)):
                sid, sdir = futures[future]
                try:
                    result = future.result()
                except Exception as e:
                    result = {
                        "subject_id": sid,
                        "session": sdir.name if "ses-" in sdir.name else "none",
                        "dataset": dataset_name,
                        "error": f"worker error: {e}",
                        "success": False,
                        "timestamp": datetime.now(timezone.utc).isoformat(),
                    }
                sess = sdir.name if "ses-" in sdir.name else "none"
                task_suffix = f"_{args.task}" if args.task else ""
                fname = f"{sid}_{sess}{task_suffix}.json"
                (subjects_dir / fname).write_text(
                    json.dumps(result, indent=2, cls=_NumpyEncoder)
                )
                new_results.append(result)
                status = "OK" if result.get("success") else "FAIL"
                logger.info("[%d/%d] %s %s -> %s",
                            i + 1, len(todo), sid, sdir.name, status)

    elapsed = time.time() - start
    logger.info("\nProcessing complete: %d subject-sessions in %.1f min",
                len(todo), elapsed / 60)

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
        df = df.merge(demo_df, left_on="subject_id",
                      right_on="participant_id", how="left")

    # Save combined CSV
    csv_path = args.output / "all_subjects.csv"
    df.to_csv(csv_path, index=False)
    logger.info("Combined data saved to %s", csv_path)

    # Identify metric columns
    metadata_cols = {
        "subject_id", "session", "dataset", "timestamp", "task_name",
        "eeg_file", "n_channels", "sfreq", "total_events",
        "total_usable_epochs", "rejection_rate", "success",
        "participant_id", "error", "standard_condition", "standard_count",
        "preprocess_n_bad_channels", "preprocess_asr_applied",
        "preprocess_ica_components_rejected", "preprocess_reference",
    }
    metric_cols = [
        c for c in df.columns
        if c not in metadata_cols
        and not c.startswith("event_types")
        and not c.startswith("event_roles")
        and not c.startswith("epoch_counts")
        and not c.startswith("condition_map")
        and not c.startswith("minor_condition")
        and not c.startswith("tci__")  # waveform arrays
        and not c.startswith("preprocess_bad")
        and df[c].dtype in [np.float64, np.int64, float, int]
        and df[c].notna().sum() >= min(5, len(df) // 2)
    ]

    logger.info("Found %d metric columns for analysis", len(metric_cols))

    # Run group analysis (if groups exist and not skipped)
    group_col = None
    group_results = pd.DataFrame()

    if not args.skip_group_analysis:
        for col in ["group", "Group", "diagnosis", "condition", "participant_group"]:
            if col in df.columns and df[col].nunique() >= 2:
                group_col = col
                break

        if group_col:
            logger.info("Running group analysis using '%s' column...", group_col)
            group_results = run_group_analysis(df, metric_cols, group_col)
            if not group_results.empty:
                group_results.to_csv(
                    args.output / "group_comparison.csv", index=False
                )
                logger.info("Group comparison saved to %s",
                            args.output / "group_comparison.csv")
        else:
            logger.info("No group column found — treating as normative dataset.")

    # Generate figures and report
    generate_figures(args.output, df, group_results, group_col, dataset_name)
    generate_report(args.output, df, group_results, dataset_name, group_col)

    logger.info("\nAnalysis complete. Output: %s", args.output)


if __name__ == "__main__":
    main()
