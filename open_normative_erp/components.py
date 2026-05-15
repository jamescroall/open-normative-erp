"""ERP analysis primitives — impulse-response model fitters, TCI computation,
and ERP component extraction.

Moved here from scripts/analyze_erp.py as part of the library-surface
extraction (see docs/superpowers/specs/2026-05-15-on-erp-library-extraction-design.md
in coherence-workstation). Pure functions; no module-level side effects.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import butter, filtfilt
from scipy.special import gamma as gamma_fn

from open_normative_erp.parameters import TCI_PARAMS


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
