#!/usr/bin/env python3
"""Spatial ICA component extraction for normative ERP databases.

Implements the HBI/Kropotov approach: spatial ICA on grand-average ERPs
to derive spatially independent component templates, then projects each
subject's evoked data onto those templates to extract per-subject IC
amplitudes and latencies.

This is a post-processing step that runs after analyze_erp.py.

Method (following Kropotov et al., 2009, 2011):
    1. Load all subjects' evoked waveforms (channels x time)
    2. Build grand average across subjects
    3. Run ICA on the grand average (spatial decomposition)
    4. Identify ICs as ERP components by time course and topography
    5. Build spatial filters (unmixing matrix) from the grand average
    6. Project each subject's evoked data through the spatial filters
    7. Extract per-subject IC time courses, amplitudes, and latencies
    8. Save IC scores back to subject JSONs

Comparison with temporal PCA (tpca_extract.py):
    - tPCA decomposes TIME → temporal factors with spatial loadings
    - Spatial ICA decomposes CHANNELS → spatially independent sources
    - Both separate overlapping components; spatial ICA enforces spatial
      independence, tPCA enforces temporal orthogonality (before rotation)
    - Running both lets us compare which gives cleaner norms

Usage:
    # Run after analyze_erp.py
    python scripts/spatial_ica_extract.py ./nencki_output/ --condition target

    # All conditions
    python scripts/spatial_ica_extract.py ./nencki_output/ --all-conditions

    # Control number of ICs
    python scripts/spatial_ica_extract.py ./nencki_output/ --n-components 8

Requirements:
    pip install numpy scipy pandas scikit-learn matplotlib mne
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

logger = logging.getLogger("spatial_ica_extract")


# ── FastICA Implementation ──────────────────────────────────────────────────
# Using our own to avoid sklearn dependency issues with pickling.
# Standard deflation FastICA with tanh nonlinearity.

def _fastica(X, n_components, max_iter=500, tol=1e-4, random_state=42):
    """Run FastICA on data matrix X (n_observations x n_features).

    Returns:
        W: unmixing matrix (n_components x n_features)
        S: source signals (n_observations x n_components)
        A: mixing matrix (n_features x n_components)
    """
    rng = np.random.RandomState(random_state)
    n_obs, n_feat = X.shape

    # Center the data
    X_mean = X.mean(axis=0)
    X_centered = X - X_mean

    # Whiten
    cov = np.cov(X_centered, rowvar=False)
    cov = np.nan_to_num(cov, nan=0.0, posinf=0.0, neginf=0.0)
    cov += np.eye(cov.shape[0]) * 1e-10  # regularize

    eigenvalues, eigenvectors = np.linalg.eigh(cov)
    # Sort descending
    idx = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[idx]
    eigenvectors = eigenvectors[:, idx]

    # Keep top n_components
    n_components = min(n_components, n_feat, n_obs)
    D = np.diag(1.0 / np.sqrt(np.maximum(eigenvalues[:n_components], 1e-10)))
    K = (eigenvectors[:, :n_components] @ D).T  # whitening matrix
    X_white = (K @ X_centered.T).T  # (n_obs, n_components)

    # FastICA with deflation
    W = np.zeros((n_components, n_components))

    for i in range(n_components):
        w = rng.randn(n_components)
        w /= np.linalg.norm(w)

        for _ in range(max_iter):
            # tanh nonlinearity
            wx = X_white @ w
            g = np.tanh(wx)
            gp = 1 - g ** 2

            w_new = (X_white.T @ g) / n_obs - np.mean(gp) * w

            # Decorrelate with previous components
            for j in range(i):
                w_new -= np.dot(w_new, W[j]) * W[j]

            w_new /= np.linalg.norm(w_new) + 1e-10

            # Check convergence
            if abs(abs(np.dot(w_new, w)) - 1.0) < tol:
                w = w_new
                break
            w = w_new

        W[i] = w

    # Source signals
    S = (W @ X_white.T).T  # (n_obs, n_components)

    # Mixing matrix: A = K_inv @ W_inv
    # K @ X.T = X_white.T, so X.T = K_inv @ X_white.T
    # S.T = W @ X_white.T, so X_white.T = W_inv @ S.T
    # X.T = K_inv @ W_inv @ S.T = A @ S.T
    K_inv = np.linalg.pinv(K)
    W_inv = np.linalg.pinv(W)
    A = K_inv @ W_inv  # (n_feat, n_components) = mixing matrix

    # Unmixing in original space
    W_orig = W @ K  # (n_components, n_feat)

    return W_orig, S, A


# ── Load Evoked Data ────────────────────────────────────────────────────────

def load_evoked_data(subjects_dir, condition):
    """Load evoked waveform data from all subjects for a given condition.

    Returns:
        subject_data: list of (subject_id, evoked_matrix) where evoked_matrix
                      is (n_common_channels x n_timepoints) in uV
        ch_names: common channel names across all subjects
        times_ms: time vector in ms
    """
    json_files = sorted(subjects_dir.glob("*.json"))

    # First pass: find common channels
    all_ch_sets = []
    times_ms = None

    for jf in json_files:
        data = json.loads(jf.read_text())
        if not data.get("success"):
            continue

        ch_key = f"_evoked_ch_names_{condition}"
        t_key = f"_evoked_times_{condition}"

        if ch_key not in data or t_key not in data:
            continue

        all_ch_sets.append(set(data[ch_key]))
        if times_ms is None:
            times_ms = np.array(data[t_key]) * 1000  # s -> ms

    if not all_ch_sets or times_ms is None:
        return None, None, None

    common_chs = sorted(set.intersection(*all_ch_sets))
    if not common_chs:
        return None, None, None

    # Second pass: load subject data
    subject_data = []
    for jf in json_files:
        data = json.loads(jf.read_text())
        if not data.get("success"):
            continue

        evoked_key = f"_evoked_data_{condition}"
        ch_key = f"_evoked_ch_names_{condition}"

        if evoked_key not in data:
            continue

        evoked = np.array(data[evoked_key])  # (n_ch, n_time) in uV
        ch_names_subj = data[ch_key]

        # Extract common channels in consistent order
        ch_indices = [ch_names_subj.index(ch) for ch in common_chs
                      if ch in ch_names_subj]
        if len(ch_indices) != len(common_chs):
            continue

        evoked_common = evoked[ch_indices, :]  # (n_common_ch, n_time)
        subject_data.append((data["subject_id"], evoked_common))

    return subject_data, common_chs, times_ms


# ── Spatial ICA Pipeline ────────────────────────────────────────────────────

def run_spatial_ica(subject_data, ch_names, times_ms, n_components=None):
    """Run spatial ICA on evoked data.

    Steps:
        1. Build grand average across subjects
        2. Run ICA on grand average (channels x time → spatial decomposition)
        3. Get IC spatial maps (topographies) and time courses
        4. Project each subject's data through the unmixing matrix

    Args:
        subject_data: list of (subject_id, evoked_matrix) — (n_ch x n_time) each
        ch_names: channel names
        times_ms: time vector
        n_components: number of ICs (auto if None)

    Returns:
        ic_time_courses: (n_components x n_time) — grand average IC time courses
        ic_topographies: (n_channels x n_components) — mixing matrix = spatial maps
        unmixing: (n_components x n_channels) — spatial filters
        subject_ic_courses: dict of {subject_id: (n_components x n_time)}
        explained_variance: variance explained by each IC
    """
    n_channels = len(ch_names)
    n_time = len(times_ms)

    # Build grand average
    all_evoked = np.array([ev for _, ev in subject_data])  # (n_subj, n_ch, n_time)
    grand_avg = np.mean(all_evoked, axis=0)  # (n_ch, n_time)

    logger.info("Grand average: %d channels x %d timepoints from %d subjects",
                n_channels, n_time, len(subject_data))

    # Determine n_components
    if n_components is None:
        # Use enough to capture ~95% of variance, capped at reasonable range
        # For ERP data, 5-10 ICs typically suffice
        n_components = min(10, n_channels - 1, n_time - 1)
    n_components = max(2, min(n_components, n_channels - 1))

    logger.info("Extracting %d spatial ICs", n_components)

    # Run ICA on grand average
    # ICA input: (n_observations x n_features) = (n_time x n_channels)
    # We want to decompose the SPATIAL dimension (channels),
    # so observations = timepoints, features = channels
    X = grand_avg.T  # (n_time, n_channels)

    # Check for NaN/Inf
    if not np.all(np.isfinite(X)):
        logger.warning("Non-finite values in grand average — cleaning")
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

    unmixing, ic_sources, mixing = _fastica(X, n_components)
    # unmixing: (n_components, n_channels) — spatial filters
    # ic_sources: (n_time, n_components) — IC time courses
    # mixing: (n_channels, n_components) — IC topographies (spatial maps)

    ic_time_courses = ic_sources.T  # (n_components, n_time)
    ic_topographies = mixing  # (n_channels, n_components)

    # Compute variance explained by each IC
    total_var = np.var(grand_avg)
    explained_variance = np.zeros(n_components)
    for i in range(n_components):
        # Reconstruct this IC's contribution
        ic_contribution = np.outer(ic_topographies[:, i], ic_time_courses[i, :])
        explained_variance[i] = np.var(ic_contribution) / total_var

    # Sort ICs by variance explained (largest first)
    sort_idx = np.argsort(explained_variance)[::-1]
    ic_time_courses = ic_time_courses[sort_idx, :]
    ic_topographies = ic_topographies[:, sort_idx]
    unmixing = unmixing[sort_idx, :]
    explained_variance = explained_variance[sort_idx]

    logger.info("Variance explained: %s",
                ", ".join(f"{v*100:.1f}%" for v in explained_variance[:5]))

    # Project each subject's data through the spatial filters
    subject_ic_courses = {}
    for subject_id, evoked in subject_data:
        # subject evoked: (n_channels, n_time)
        # unmixing: (n_components, n_channels)
        subj_ics = unmixing @ evoked  # (n_components, n_time)
        subject_ic_courses[subject_id] = subj_ics

    return ic_time_courses, ic_topographies, unmixing, subject_ic_courses, explained_variance


# ── IC Identification ───────────────────────────────────────────────────────

def identify_ics(ic_time_courses, times_ms, ic_topographies, ch_names):
    """Identify which ERP component each IC corresponds to.

    Uses peak latency, polarity, and topography to match ICs to known components.

    Returns list of dicts with IC info.
    """
    # Known component signatures
    component_templates = {
        "N1": {
            "tmin": 60, "tmax": 180, "polarity": "negative",
            "expected_max_channels": ["Cz", "Fz", "FCz", "C3", "C4"],
        },
        "P2": {
            "tmin": 130, "tmax": 280, "polarity": "positive",
            "expected_max_channels": ["Cz", "Fz", "FCz"],
        },
        "N2": {
            "tmin": 160, "tmax": 380, "polarity": "negative",
            "expected_max_channels": ["Fz", "FCz", "Cz"],
        },
        "P3a": {
            "tmin": 200, "tmax": 400, "polarity": "positive",
            "expected_max_channels": ["Fz", "FCz", "Cz", "F3", "F4"],
        },
        "P3b": {
            "tmin": 250, "tmax": 600, "polarity": "positive",
            "expected_max_channels": ["Pz", "CPz", "P3", "P4", "Cz"],
        },
        "SW": {
            "tmin": 500, "tmax": 800, "polarity": "positive",
            "expected_max_channels": ["Pz", "Cz", "CPz"],
        },
        "LN": {
            "tmin": 400, "tmax": 800, "polarity": "negative",
            "expected_max_channels": ["Fz", "FCz", "Cz"],
        },
    }

    # Build channel index map
    ch_idx = {ch: i for i, ch in enumerate(ch_names)}

    n_components = ic_time_courses.shape[0]
    ics = []
    assigned = set()

    for ic_idx in range(n_components):
        tc = ic_time_courses[ic_idx, :]
        topo = ic_topographies[:, ic_idx]

        # Post-stimulus window (assume 0ms = stimulus onset)
        post_mask = times_ms >= 0
        tc_post = tc[post_mask]
        times_post = times_ms[post_mask]

        if len(tc_post) < 5:
            ics.append({
                "ic_idx": ic_idx,
                "component": f"IC_{ic_idx}",
                "peak_latency_ms": 0,
                "peak_amplitude": 0,
                "polarity": "unknown",
                "max_channel": "unknown",
            })
            continue

        # Find peaks
        pos_peak_idx = np.argmax(tc_post)
        neg_peak_idx = np.argmin(tc_post)
        pos_val = tc_post[pos_peak_idx]
        neg_val = tc_post[neg_peak_idx]

        if abs(pos_val) >= abs(neg_val):
            peak_idx = pos_peak_idx
            peak_val = pos_val
            polarity = "positive"
        else:
            peak_idx = neg_peak_idx
            peak_val = neg_val
            polarity = "negative"

        peak_latency = float(times_post[peak_idx])

        # Find channel with max topographic weight
        max_topo_idx = np.argmax(np.abs(topo))
        max_channel = ch_names[max_topo_idx] if max_topo_idx < len(ch_names) else "unknown"

        # Match to component template
        best_match = None
        best_score = -float("inf")

        for comp_name, template in component_templates.items():
            if comp_name in assigned:
                continue
            if template["polarity"] != polarity:
                continue

            score = 0.0

            # Latency match (higher score for being within window)
            if template["tmin"] <= peak_latency <= template["tmax"]:
                center = (template["tmin"] + template["tmax"]) / 2
                score += 10.0 - abs(peak_latency - center) / 50.0
            else:
                dist = min(abs(peak_latency - template["tmin"]),
                          abs(peak_latency - template["tmax"]))
                score -= dist / 50.0

            # Topography match (bonus if max channel is expected)
            expected_chs = template["expected_max_channels"]
            if max_channel in expected_chs:
                score += 5.0
            # Also check if any expected channel has high loading
            for ech in expected_chs:
                if ech in ch_idx:
                    loading = abs(topo[ch_idx[ech]])
                    max_loading = np.max(np.abs(topo))
                    if max_loading > 0:
                        score += 2.0 * (loading / max_loading)

            if score > best_score:
                best_score = score
                best_match = comp_name

        if best_match and best_score > 0:
            assigned.add(best_match)
            label = best_match
        else:
            label = f"IC_{ic_idx}"

        ics.append({
            "ic_idx": ic_idx,
            "component": label,
            "peak_latency_ms": float(peak_latency),
            "peak_amplitude": float(peak_val),
            "polarity": polarity,
            "max_channel": max_channel,
        })

    return ics


# ── Extract Per-Subject Metrics ─────────────────────────────────────────────

def extract_subject_metrics(subject_ic_courses, ics, times_ms):
    """Extract amplitude and latency from each subject's IC time courses.

    For each IC, measures:
    - Peak amplitude (in IC space)
    - Peak latency
    - Mean amplitude in the component's expected window
    - 50% fractional area latency
    """
    # Component windows for measurement
    comp_windows = {
        "N1": (60, 180), "P2": (130, 280), "N2": (160, 380),
        "P3a": (200, 400), "P3b": (250, 600), "SW": (500, 800), "LN": (400, 800),
    }

    subject_metrics = {}

    for subject_id, ic_courses in subject_ic_courses.items():
        metrics = {}

        for ic_info in ics:
            ic_idx = ic_info["ic_idx"]
            comp = ic_info["component"]
            polarity = ic_info["polarity"]
            tc = ic_courses[ic_idx, :]

            # Get measurement window
            if comp in comp_windows:
                tmin, tmax = comp_windows[comp]
            else:
                tmin, tmax = 0, 800

            mask = (times_ms >= tmin) & (times_ms <= tmax)
            tc_window = tc[mask]
            times_window = times_ms[mask]

            if len(tc_window) < 3:
                continue

            # Peak amplitude and latency
            if polarity == "negative":
                peak_idx = np.argmin(tc_window)
            else:
                peak_idx = np.argmax(tc_window)

            metrics[f"sica_{comp}_peak_amplitude"] = float(tc_window[peak_idx])
            metrics[f"sica_{comp}_peak_latency"] = float(times_window[peak_idx])

            # Mean amplitude in window
            metrics[f"sica_{comp}_mean_amplitude"] = float(np.mean(tc_window))

            # 50% fractional area latency
            if polarity == "negative":
                rectified = np.maximum(-tc_window, 0)
            else:
                rectified = np.maximum(tc_window, 0)

            total_area = np.trapz(rectified, times_window)
            if total_area > 0:
                cumulative = np.zeros(len(rectified))
                for i in range(1, len(rectified)):
                    cumulative[i] = cumulative[i-1] + np.trapz(
                        rectified[i-1:i+1], times_window[i-1:i+1])
                threshold = 0.5 * total_area
                for i in range(len(cumulative)):
                    if cumulative[i] >= threshold:
                        if i > 0 and cumulative[i] != cumulative[i-1]:
                            frac = ((threshold - cumulative[i-1]) /
                                    (cumulative[i] - cumulative[i-1]))
                            fal = times_window[i-1] + frac * (times_window[i] - times_window[i-1])
                        else:
                            fal = times_window[i]
                        metrics[f"sica_{comp}_fal50"] = float(fal)
                        break

        subject_metrics[subject_id] = metrics

    return subject_metrics


# ── Save Results ────────────────────────────────────────────────────────────

def save_to_subject_jsons(subjects_dir, condition, subject_metrics):
    """Update subject JSONs with spatial ICA metrics."""
    updated = 0
    for jf in sorted(subjects_dir.glob("*.json")):
        data = json.loads(jf.read_text())
        if not data.get("success"):
            continue
        sid = data["subject_id"]
        if sid not in subject_metrics:
            continue

        for key, value in subject_metrics[sid].items():
            data[f"{key}_{condition}"] = value

        jf.write_text(json.dumps(data, indent=2))
        updated += 1

    logger.info("Updated %d subject JSONs with spatial ICA scores", updated)


# ── Visualization ───────────────────────────────────────────────────────────

def plot_results(ic_time_courses, ic_topographies, ics, times_ms,
                 ch_names, explained_variance, output_dir, condition):
    """Plot IC time courses and topographies."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        logger.warning("matplotlib not installed — skipping plots")
        return

    fig_dir = output_dir / "figures"
    fig_dir.mkdir(exist_ok=True)

    n_ics = len(ics)
    colors = ["#2196F3", "#F44336", "#4CAF50", "#FF9800", "#9C27B0",
              "#E91E63", "#00BCD4", "#795548", "#607D8B", "#CDDC39"]

    # ── IC Time Courses ─────────────────────────────────────────────
    n_plot = min(n_ics, 8)
    fig, axes = plt.subplots(n_plot, 1, figsize=(10, 2.5 * n_plot), sharex=True)
    if n_plot == 1:
        axes = [axes]

    for i, (ax, ic_info) in enumerate(zip(axes, ics[:n_plot])):
        tc = ic_time_courses[ic_info["ic_idx"], :]
        color = colors[i % len(colors)]
        ax.plot(times_ms, tc, color=color, linewidth=2)
        ax.fill_between(times_ms, 0, tc, alpha=0.2, color=color)
        ax.axhline(0, color="gray", linewidth=0.5)
        ax.axvline(0, color="gray", linewidth=0.5, linestyle=":")

        var_pct = explained_variance[ic_info["ic_idx"]] * 100
        ax.set_ylabel(f"{ic_info['component']}", fontsize=10)
        ax.set_title(
            f"IC {ic_info['ic_idx']}: {ic_info['component']} "
            f"(peak={ic_info['peak_latency_ms']:.0f}ms, "
            f"max@{ic_info['max_channel']}, {var_pct:.1f}% var)",
            fontsize=9
        )

    axes[-1].set_xlabel("Time (ms)")
    plt.suptitle(f"Spatial ICA Components — {condition}", fontsize=13)
    plt.tight_layout()
    plt.savefig(fig_dir / f"sica_timecourses_{condition}.png", dpi=150)
    plt.close()

    # ── Topography bar plots ────────────────────────────────────────
    # Show top channels for each IC as a simple bar plot
    n_top_ch = 10
    fig, axes = plt.subplots(min(n_plot, 4), 1,
                              figsize=(10, 3 * min(n_plot, 4)))
    if min(n_plot, 4) == 1:
        axes = [axes]

    for i, (ax, ic_info) in enumerate(zip(axes, ics[:min(n_plot, 4)])):
        topo = ic_topographies[:, ic_info["ic_idx"]]
        # Sort by absolute loading
        sorted_idx = np.argsort(np.abs(topo))[::-1][:n_top_ch]
        top_chs = [ch_names[j] for j in sorted_idx]
        top_vals = [topo[j] for j in sorted_idx]

        color = colors[i % len(colors)]
        ax.barh(range(len(top_chs)), top_vals, color=color, alpha=0.7)
        ax.set_yticks(range(len(top_chs)))
        ax.set_yticklabels(top_chs, fontsize=8)
        ax.set_title(f"{ic_info['component']} — Spatial Map (top {n_top_ch} channels)",
                     fontsize=10)
        ax.axvline(0, color="gray", linewidth=0.5)
        ax.invert_yaxis()

    plt.suptitle(f"Spatial ICA Topographies — {condition}", fontsize=13)
    plt.tight_layout()
    plt.savefig(fig_dir / f"sica_topographies_{condition}.png", dpi=150)
    plt.close()

    logger.info("Plots saved to %s", fig_dir)


# ── Report ──────────────────────────────────────────────────────────────────

def generate_report(output_dir, condition, ics, explained_variance,
                    ic_topographies, ch_names, subject_metrics,
                    n_subjects, n_channels, n_timepoints):
    """Generate markdown report."""
    lines = [
        "# Spatial ICA Component Extraction Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Condition:** {condition}",
        f"**Subjects:** {n_subjects}",
        f"**Channels:** {n_channels}",
        f"**Timepoints:** {n_timepoints}",
        "",
        "## Method",
        "",
        "Spatial ICA (FastICA with tanh nonlinearity) on the grand-average ERP",
        "across all subjects. Following Kropotov et al. (2009, 2011). ICs identified",
        "by peak latency, polarity, and topographic distribution.",
        "",
        "## Components Identified",
        "",
        "| IC | Component | Peak (ms) | Polarity | Max Channel | Var. Explained |",
        "|----|-----------|-----------|----------|-------------|----------------|",
    ]

    for ic in ics:
        var_pct = explained_variance[ic["ic_idx"]] * 100
        lines.append(
            f"| {ic['ic_idx']} | {ic['component']} | "
            f"{ic['peak_latency_ms']:.0f} | {ic['polarity']} | "
            f"{ic['max_channel']} | {var_pct:.1f}% |"
        )

    total_var = sum(explained_variance[ic["ic_idx"]] for ic in ics) * 100
    lines.append(f"\n**Total variance explained:** {total_var:.1f}%")
    lines.append("")

    # Topographic summaries
    lines += ["## IC Topographies", ""]
    for ic in ics:
        topo = ic_topographies[:, ic["ic_idx"]]
        sorted_idx = np.argsort(np.abs(topo))[::-1][:5]
        top_chs = [f"{ch_names[j]}={topo[j]:.3f}" for j in sorted_idx]
        lines.append(f"**{ic['component']}:** {', '.join(top_chs)}")
    lines.append("")

    # Per-subject metric summary
    if subject_metrics:
        lines += ["## Subject Metric Summary", ""]
        # Collect all metric keys
        all_keys = set()
        for sm in subject_metrics.values():
            all_keys.update(sm.keys())

        for key in sorted(all_keys):
            vals = [sm[key] for sm in subject_metrics.values() if key in sm]
            if vals:
                arr = np.array(vals)
                lines.append(f"- **{key}:** mean={np.mean(arr):.2f}, "
                             f"SD={np.std(arr):.2f}, N={len(arr)}")
        lines.append("")

    # Figures
    fig_dir = output_dir / "figures"
    if fig_dir.exists():
        lines += ["## Figures", ""]
        for png in sorted(fig_dir.glob(f"sica_*{condition}*.png")):
            title = png.stem.replace("_", " ").title()
            lines.append(f"![{title}](figures/{png.name})")
            lines.append("")

    report_path = output_dir / f"sica_report_{condition}.md"
    report_path.write_text("\n".join(lines))
    logger.info("Report: %s", report_path)


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Spatial ICA component extraction (HBI/Kropotov method)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("analysis_dir", type=Path,
                        help="Output directory from analyze_erp.py")
    parser.add_argument("--output", "-o", type=Path, default=None,
                        help="Output directory (default: same as analysis_dir)")
    parser.add_argument("--condition", type=str, default=None,
                        help="Condition to analyze (e.g., 'target')")
    parser.add_argument("--all-conditions", action="store_true",
                        help="Run on all conditions")
    parser.add_argument("--n-components", type=int, default=None,
                        help="Number of ICs (default: auto, max 10)")
    args = parser.parse_args()

    output_dir = args.output or args.analysis_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    subjects_dir = args.analysis_dir / "subjects"
    if not subjects_dir.exists():
        logger.error("No subjects/ directory found in %s", args.analysis_dir)
        sys.exit(1)

    # Discover conditions (check multiple files in case some lack evoked data)
    conditions = set()
    for jf in sorted(subjects_dir.glob("*.json"))[:10]:
        data = json.loads(jf.read_text())
        for key in data:
            if key.startswith("_evoked_data_"):
                conditions.add(key[len("_evoked_data_"):])
        if conditions:
            break

    if not conditions:
        logger.error("No evoked waveform data found. Run analyze_erp.py first.")
        sys.exit(1)

    logger.info("Available conditions: %s", sorted(conditions))

    # Determine which conditions to process
    if args.condition:
        to_process = [args.condition]
    elif args.all_conditions:
        to_process = sorted(conditions)
    else:
        preferred = ["target", "deviant", "standard"]
        to_process = [c for c in preferred if c in conditions]
        if not to_process:
            to_process = [sorted(conditions)[0]]

    logger.info("Will process conditions: %s", to_process)

    for condition in to_process:
        logger.info("\n%s", "=" * 60)
        logger.info("Spatial ICA: condition = %s", condition)
        logger.info("%s", "=" * 60)

        # Load data
        subject_data, ch_names, times_ms = load_evoked_data(subjects_dir, condition)

        if subject_data is None or len(subject_data) < 3:
            logger.warning("Not enough data for condition '%s' (need >= 3 subjects)",
                          condition)
            continue

        n_subjects = len(subject_data)
        n_channels = len(ch_names)
        n_timepoints = len(times_ms)
        logger.info("Loaded: %d subjects, %d channels, %d timepoints",
                    n_subjects, n_channels, n_timepoints)

        # Run spatial ICA
        ic_time_courses, ic_topographies, unmixing, subject_ic_courses, \
            explained_variance = run_spatial_ica(
                subject_data, ch_names, times_ms,
                n_components=args.n_components
            )

        # Identify ICs
        ics = identify_ics(ic_time_courses, times_ms, ic_topographies, ch_names)
        logger.info("\nIdentified ICs:")
        for ic in ics:
            var_pct = explained_variance[ic["ic_idx"]] * 100
            logger.info("  IC %d -> %s (peak=%.0fms, %s, max@%s, %.1f%% var)",
                        ic["ic_idx"], ic["component"], ic["peak_latency_ms"],
                        ic["polarity"], ic["max_channel"], var_pct)

        # Extract per-subject metrics
        subject_metrics = extract_subject_metrics(
            subject_ic_courses, ics, times_ms
        )

        # Save to subject JSONs
        save_to_subject_jsons(subjects_dir, condition, subject_metrics)

        # Save IC templates for reproducibility
        np.savez_compressed(
            output_dir / f"sica_templates_{condition}.npz",
            unmixing=unmixing,
            ic_topographies=ic_topographies,
            ic_time_courses=ic_time_courses,
            times_ms=times_ms,
            ch_names=np.array(ch_names),
            explained_variance=explained_variance,
        )

        # Save IC info
        ic_df = pd.DataFrame(ics)
        ic_df["variance_explained"] = [explained_variance[ic["ic_idx"]] for ic in ics]
        ic_df.to_csv(output_dir / f"sica_components_{condition}.csv", index=False)

        # Plots
        plot_results(ic_time_courses, ic_topographies, ics, times_ms,
                     ch_names, explained_variance, output_dir, condition)

        # Report
        generate_report(output_dir, condition, ics, explained_variance,
                        ic_topographies, ch_names, subject_metrics,
                        n_subjects, n_channels, n_timepoints)

    logger.info("\nSpatial ICA extraction complete. Output: %s", output_dir)


if __name__ == "__main__":
    main()
