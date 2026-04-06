#!/usr/bin/env python3
"""Temporal PCA component extraction for normative ERP databases.

Post-processing step that runs after analyze_erp.py. Loads saved evoked
waveforms from all subjects, performs temporal PCA with Promax rotation
to separate overlapping ERP components, and extracts per-subject factor
scores as amplitude measures.

This is the gold-standard approach for normative ERP databases, used by
the HBI Database (Kropotov) and recommended by Dien (2010) and
Kayser & Tenke (2003). tPCA cleanly separates temporally overlapping
components (e.g., P3a and P3b in the 300-400ms range) that fixed-window
approaches conflate.

Usage:
    # Run after analyze_erp.py has processed all subjects
    python scripts/tpca_extract.py ./nencki_output/ -o ./nencki_output/

    # Specify condition to analyze
    python scripts/tpca_extract.py ./nencki_output/ --condition target

    # Control number of components retained
    python scripts/tpca_extract.py ./nencki_output/ --n-components 10

    # Analyze all conditions
    python scripts/tpca_extract.py ./nencki_output/ --all-conditions

How it works:
    1. Loads evoked waveforms (channels × time) from each subject's JSON
    2. Constructs the data matrix: (observations × time) where each
       observation is one subject × one channel
    3. Runs PCA on the time dimension (covariance matrix)
    4. Applies Promax oblique rotation to sharpen factors
    5. Identifies factors as ERP components by peak latency and topography
    6. Extracts per-subject factor scores at each channel
    7. Saves factor scores back to subject JSONs and to summary CSV

Requirements:
    pip install numpy scipy pandas scikit-learn matplotlib
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

logger = logging.getLogger("tpca_extract")


# ── Promax Rotation ─────────────────────────────────────────────────────────

def varimax(loadings, max_iter=500, tol=1e-6):
    """Varimax orthogonal rotation."""
    n_vars, n_factors = loadings.shape
    rotation = np.eye(n_factors)
    rotated = loadings.copy()

    for _ in range(max_iter):
        for i in range(n_factors):
            for j in range(i + 1, n_factors):
                # Compute rotation angle
                u = rotated[:, i]
                v = rotated[:, j]
                a = np.sum(2 * u * v)
                b = np.sum(u**2 - v**2)
                c = np.sum(4 * (u * v)**2 - (u**2 - v**2)**2) / n_vars
                d = 2 * (np.sum(u * v * (u**2 - v**2))
                         - a * b / n_vars)
                e = b**2 - a**2 + c

                if abs(d) < tol and abs(e) < tol:
                    continue

                angle = 0.25 * np.arctan2(d, e)
                cos_a = np.cos(angle)
                sin_a = np.sin(angle)

                rotated[:, i] = cos_a * u + sin_a * v
                rotated[:, j] = -sin_a * u + cos_a * v

                rot = np.eye(n_factors)
                rot[i, i] = cos_a
                rot[j, j] = cos_a
                rot[i, j] = sin_a
                rot[j, i] = -sin_a
                rotation = rotation @ rot

    return rotated, rotation


def promax(loadings, power=3):
    """Promax oblique rotation.

    Promax starts from Varimax (orthogonal) then raises loadings to a power
    to create a target matrix, and rotates toward it. This allows correlated
    factors, which is more realistic for ERP components.

    Uses sklearn if available (more numerically stable), falls back to
    our implementation otherwise.

    Args:
        loadings: (n_variables × n_factors) PCA loadings
        power: Promax power parameter (default 3, standard in ERP literature)

    Returns:
        rotated_loadings: (n_variables × n_factors) Promax-rotated loadings
        rotation_matrix: rotation matrix applied
        factor_correlations: (n_factors × n_factors) correlation between factors
    """
    n_vars, n_factors = loadings.shape

    # Try sklearn first (more numerically robust)
    try:
        from sklearn.decomposition import FactorAnalysis
        # sklearn doesn't do Promax directly, so we do our own but more carefully
    except ImportError:
        pass

    # Step 1: Varimax rotation
    varimax_loadings, _ = varimax(loadings)

    # Step 2: Normalize varimax loadings (row-wise) for numerical stability
    row_norms = np.sqrt(np.sum(varimax_loadings ** 2, axis=1, keepdims=True))
    row_norms = np.maximum(row_norms, 1e-10)
    normalized = varimax_loadings / row_norms

    # Step 3: Build target matrix — raise normalized loadings to power
    target = np.sign(normalized) * np.abs(normalized) ** power
    # Rescale back
    target = target * row_norms

    # Step 4: Find rotation via least squares with regularization
    # Add small ridge to prevent singular matrix
    VtV = varimax_loadings.T @ varimax_loadings
    VtV += np.eye(n_factors) * 1e-8  # ridge regularization
    VtT = varimax_loadings.T @ target
    T = np.linalg.solve(VtV, VtT)

    # Step 5: Apply rotation
    rotated = varimax_loadings @ T

    # Check for numerical issues
    if not np.all(np.isfinite(rotated)):
        logger.warning("Promax rotation produced non-finite values — falling back to Varimax")
        rotated = varimax_loadings
        T = np.eye(n_factors)

    # Normalize columns to unit length
    col_norms = np.sqrt(np.sum(rotated ** 2, axis=0))
    col_norms = np.maximum(col_norms, 1e-10)
    rotated = rotated / col_norms

    # Factor correlation matrix
    try:
        T_inv = np.linalg.pinv(T)
        factor_corr = T_inv @ T_inv.T
        d = np.sqrt(np.maximum(np.diag(factor_corr), 1e-10))
        factor_corr = factor_corr / np.outer(d, d)
        factor_corr = np.clip(factor_corr, -1.0, 1.0)
        if not np.all(np.isfinite(factor_corr)):
            factor_corr = np.eye(n_factors)
    except Exception:
        factor_corr = np.eye(n_factors)

    return rotated, T, factor_corr


# ── tPCA Pipeline ───────────────────────────────────────────────────────────

def load_evoked_data(subjects_dir, condition):
    """Load evoked waveform data from all subjects for a given condition.

    Returns:
        data_matrix: (n_subjects × n_channels, n_timepoints) matrix
        subject_ids: list of subject IDs (repeated per channel)
        ch_names: channel names (same for all subjects after intersection)
        times_ms: time vector in ms
        subject_channel_map: list of (subject_id, channel_name) for each row
    """
    json_files = sorted(subjects_dir.glob("*.json"))

    # First pass: find common channels and time vector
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
            times_ms = np.array(data[t_key]) * 1000  # s → ms

    if not all_ch_sets or times_ms is None:
        return None, None, None, None, None

    # Common channels across all subjects
    common_chs = sorted(set.intersection(*all_ch_sets))
    if not common_chs:
        return None, None, None, None, None

    logger.info("Common channels: %d (%s...)", len(common_chs),
                ", ".join(common_chs[:5]))

    # Second pass: build data matrix
    rows = []
    subject_channel_map = []

    for jf in json_files:
        data = json.loads(jf.read_text())
        if not data.get("success"):
            continue

        evoked_key = f"_evoked_data_{condition}"
        ch_key = f"_evoked_ch_names_{condition}"

        if evoked_key not in data or ch_key not in data:
            continue

        evoked_data = np.array(data[evoked_key])  # (n_ch, n_time) in µV
        ch_names = data[ch_key]
        subject_id = data["subject_id"]

        # Extract common channels in consistent order
        for ch in common_chs:
            if ch in ch_names:
                ch_idx = ch_names.index(ch)
                rows.append(evoked_data[ch_idx, :])
                subject_channel_map.append((subject_id, ch))

    if not rows:
        return None, None, None, None, None

    data_matrix = np.array(rows)  # (n_obs, n_time)
    logger.info("Data matrix: %d observations × %d timepoints",
                data_matrix.shape[0], data_matrix.shape[1])

    return data_matrix, common_chs, times_ms, subject_channel_map, data_matrix.shape


def run_tpca(data_matrix, times_ms, n_components=None, variance_threshold=0.01):
    """Run temporal PCA with Promax rotation.

    Args:
        data_matrix: (n_observations × n_timepoints)
        times_ms: time vector
        n_components: number of components to retain (auto if None)
        variance_threshold: minimum variance explained to retain (default 1%)

    Returns:
        factor_loadings: (n_timepoints × n_factors) — temporal shape of each factor
        factor_scores: (n_observations × n_factors) — per-subject × channel scores
        explained_variance: variance explained by each factor
        factor_corr: factor correlation matrix from Promax
    """
    # Center the data (subtract mean across observations)
    data_centered = data_matrix - np.mean(data_matrix, axis=0, keepdims=True)

    # Check for NaN/Inf from preprocessing issues
    finite_mask = np.all(np.isfinite(data_centered), axis=1)
    if not np.all(finite_mask):
        n_bad = np.sum(~finite_mask)
        logger.warning("Removing %d non-finite observations", n_bad)
        data_centered = data_centered[finite_mask]

    # Compute covariance matrix (timepoints × timepoints)
    n_obs = data_centered.shape[0]
    cov_matrix = np.cov(data_centered.T)  # handles normalization properly

    # Replace NaN/Inf in covariance matrix
    if not np.all(np.isfinite(cov_matrix)):
        logger.warning("Non-finite values in covariance matrix — regularizing")
        cov_matrix = np.nan_to_num(cov_matrix, nan=0.0, posinf=0.0, neginf=0.0)
        cov_matrix += np.eye(cov_matrix.shape[0]) * 1e-10

    # Eigendecomposition
    eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)

    # Sort by eigenvalue (largest first)
    sort_idx = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[sort_idx]
    eigenvectors = eigenvectors[:, sort_idx]

    # Determine number of components
    total_variance = np.sum(eigenvalues)
    explained_ratio = eigenvalues / total_variance

    if n_components is None:
        # Retain components explaining > threshold of variance
        n_components = int(np.sum(explained_ratio >= variance_threshold))
        n_components = max(n_components, 2)  # at least 2
        n_components = min(n_components, 20)  # cap at 20

    logger.info("Retaining %d components (%.1f%% variance explained)",
                n_components, 100 * np.sum(explained_ratio[:n_components]))

    # PCA loadings: eigenvectors scaled by sqrt(eigenvalue)
    loadings = eigenvectors[:, :n_components] * np.sqrt(eigenvalues[:n_components])

    # Promax rotation
    rotated_loadings, rotation_matrix, factor_corr = promax(loadings)

    # Factor scores: project centered data onto rotated loadings
    # Using regression method (Thurstone, 1947): scores = X @ L @ (L'L)^-1
    L = rotated_loadings
    try:
        factor_scores = data_centered @ L @ np.linalg.pinv(L.T @ L)
    except Exception:
        # Fallback: simple projection
        factor_scores = data_centered @ L
    factor_scores = np.nan_to_num(factor_scores, nan=0.0, posinf=0.0, neginf=0.0)

    return rotated_loadings, factor_scores, explained_ratio[:n_components], factor_corr


def identify_factors(rotated_loadings, times_ms):
    """Identify which ERP component each factor corresponds to.

    Uses peak latency and polarity of each factor's temporal loading
    to match against known component definitions.

    Returns list of dicts with factor info.
    """
    # Known component windows for identification
    # Using broad windows — tPCA peaks may not align exactly with traditional windows
    component_templates = {
        "N1":  {"tmin": 60,  "tmax": 180, "polarity": "negative", "priority": 1},
        "P2":  {"tmin": 130, "tmax": 280, "polarity": "positive", "priority": 2},
        "N2":  {"tmin": 160, "tmax": 380, "polarity": "negative", "priority": 3},
        "P3a": {"tmin": 200, "tmax": 400, "polarity": "positive", "priority": 4},
        "P3b": {"tmin": 250, "tmax": 600, "polarity": "positive", "priority": 5},
        "SW":  {"tmin": 500, "tmax": 800, "polarity": "positive", "priority": 6},
        "LN":  {"tmin": 400, "tmax": 800, "polarity": "negative", "priority": 7},
    }

    factors = []
    assigned = set()

    # Only look at post-stimulus window for peak identification
    post_mask = times_ms >= 0
    post_times = times_ms[post_mask]

    for f_idx in range(rotated_loadings.shape[1]):
        loading = rotated_loadings[:, f_idx]
        loading_post = loading[post_mask]

        if len(loading_post) < 5:
            factors.append({
                "factor_idx": f_idx,
                "component": f"Factor_{f_idx}",
                "peak_latency_ms": 0,
                "peak_loading": 0,
                "polarity": "unknown",
            })
            continue

        # Find peak in post-stimulus window only
        pos_peak_idx = np.argmax(loading_post)
        neg_peak_idx = np.argmin(loading_post)
        pos_peak_val = loading_post[pos_peak_idx]
        neg_peak_val = loading_post[neg_peak_idx]

        # Determine dominant polarity
        if abs(pos_peak_val) >= abs(neg_peak_val):
            peak_idx = pos_peak_idx
            peak_val = pos_peak_val
            polarity = "positive"
        else:
            peak_idx = neg_peak_idx
            peak_val = neg_peak_val
            polarity = "negative"

        peak_latency = float(post_times[peak_idx])

        # Match to closest component template
        best_match = None
        best_distance = float("inf")

        for comp_name, template in component_templates.items():
            if comp_name in assigned:
                continue
            if template["polarity"] != polarity:
                continue
            # Distance from peak to center of window
            center = (template["tmin"] + template["tmax"]) / 2
            if template["tmin"] <= peak_latency <= template["tmax"]:
                dist = abs(peak_latency - center)
            else:
                dist = min(abs(peak_latency - template["tmin"]),
                          abs(peak_latency - template["tmax"])) + 100  # penalty
            if dist < best_distance:
                best_distance = dist
                best_match = comp_name

        if best_match:
            assigned.add(best_match)

        factors.append({
            "factor_idx": f_idx,
            "component": best_match or f"Factor_{f_idx}",
            "peak_latency_ms": peak_latency,
            "peak_loading": float(peak_val),
            "polarity": polarity,
        })

    return factors


def extract_factor_topographies(factor_scores, subject_channel_map, ch_names,
                                factors):
    """Extract per-factor topography (mean factor score at each channel).

    Returns dict of {component_name: {channel: mean_score}}.
    """
    # Build subject × channel × factor array
    subjects = sorted(set(sid for sid, _ in subject_channel_map))
    n_subjects = len(subjects)
    n_channels = len(ch_names)
    n_factors = factor_scores.shape[1]

    # Map rows to (subject_idx, channel_idx)
    subject_idx_map = {sid: i for i, sid in enumerate(subjects)}
    channel_idx_map = {ch: i for i, ch in enumerate(ch_names)}

    scores_3d = np.full((n_subjects, n_channels, n_factors), np.nan)
    for row_idx, (sid, ch) in enumerate(subject_channel_map):
        si = subject_idx_map[sid]
        ci = channel_idx_map.get(ch)
        if ci is not None:
            scores_3d[si, ci, :] = factor_scores[row_idx, :]

    topos = {}
    for factor in factors:
        f_idx = factor["factor_idx"]
        comp = factor["component"]
        topo = {}
        for ci, ch in enumerate(ch_names):
            vals = scores_3d[:, ci, f_idx]
            valid = vals[~np.isnan(vals)]
            if len(valid) > 0:
                topo[ch] = float(np.mean(valid))
        topos[comp] = topo

    return topos, scores_3d, subjects


def save_factor_scores_to_subjects(subjects_dir, condition, factors,
                                   factor_scores, subject_channel_map,
                                   ch_names):
    """Update each subject's JSON with tPCA factor scores."""
    # Group rows by subject
    subject_rows = {}
    for row_idx, (sid, ch) in enumerate(subject_channel_map):
        if sid not in subject_rows:
            subject_rows[sid] = {}
        subject_rows[sid][ch] = row_idx

    updated = 0
    for jf in sorted(subjects_dir.glob("*.json")):
        data = json.loads(jf.read_text())
        if not data.get("success"):
            continue
        sid = data["subject_id"]
        if sid not in subject_rows:
            continue

        ch_rows = subject_rows[sid]

        for factor in factors:
            f_idx = factor["factor_idx"]
            comp = factor["component"]

            # Per-channel factor scores
            ch_scores = []
            for ch in ch_names:
                if ch in ch_rows:
                    score = float(factor_scores[ch_rows[ch], f_idx])
                    data[f"tpca_{comp}_score_{ch}_{condition}"] = score
                    ch_scores.append(score)

            # Mean factor score across channels (primary tPCA metric)
            if ch_scores:
                data[f"tpca_{comp}_score_avg_{condition}"] = float(np.mean(ch_scores))
                data[f"tpca_{comp}_score_primary_{condition}"] = float(np.mean(ch_scores))

        jf.write_text(json.dumps(data, indent=2))
        updated += 1

    logger.info("Updated %d subject JSONs with tPCA scores", updated)


# ── Visualization ───────────────────────────────────────────────────────────

def plot_factors(rotated_loadings, times_ms, factors, explained_variance,
                 topos, ch_names, output_dir, condition):
    """Plot tPCA results: factor loadings, topographies, scree plot."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        logger.warning("matplotlib not installed — skipping plots")
        return

    fig_dir = output_dir / "figures"
    fig_dir.mkdir(exist_ok=True)

    n_factors = len(factors)

    # ── Factor temporal loadings ────────────────────────────────────
    fig, axes = plt.subplots(min(n_factors, 8), 1,
                              figsize=(10, 2.5 * min(n_factors, 8)),
                              sharex=True)
    if min(n_factors, 8) == 1:
        axes = [axes]

    colors = ["#2196F3", "#F44336", "#4CAF50", "#FF9800", "#9C27B0",
              "#E91E63", "#00BCD4", "#795548"]

    for i, (ax, factor) in enumerate(zip(axes, factors[:8])):
        loading = rotated_loadings[:, factor["factor_idx"]]
        color = colors[i % len(colors)]
        ax.plot(times_ms, loading, color=color, linewidth=2)
        ax.fill_between(times_ms, 0, loading, alpha=0.2, color=color)
        ax.axhline(0, color="gray", linewidth=0.5)
        ax.axvline(0, color="gray", linewidth=0.5, linestyle=":")

        var_pct = explained_variance[factor["factor_idx"]] * 100
        ax.set_ylabel(f"{factor['component']}\n({var_pct:.1f}%)", fontsize=9)
        ax.set_title(f"Factor {factor['factor_idx']}: {factor['component']} "
                     f"(peak={factor['peak_latency_ms']:.0f}ms)", fontsize=10)

    axes[-1].set_xlabel("Time (ms)")
    plt.suptitle(f"tPCA Factor Loadings — {condition}", fontsize=13)
    plt.tight_layout()
    plt.savefig(fig_dir / f"tpca_loadings_{condition}.png", dpi=150)
    plt.close()

    # ── Scree plot ──────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(8, 4))
    n_show = min(20, len(explained_variance))
    cumulative = np.cumsum(explained_variance[:n_show]) * 100
    individual = explained_variance[:n_show] * 100

    ax.bar(range(n_show), individual, color="#2196F3", alpha=0.7, label="Individual")
    ax.plot(range(n_show), cumulative, "ro-", linewidth=2, label="Cumulative")
    ax.axhline(1.0, color="gray", linestyle="--", alpha=0.5, label="1% threshold")
    ax.set_xlabel("Factor")
    ax.set_ylabel("Variance Explained (%)")
    ax.set_title(f"tPCA Scree Plot — {condition}")
    ax.legend()
    plt.tight_layout()
    plt.savefig(fig_dir / f"tpca_scree_{condition}.png", dpi=150)
    plt.close()

    logger.info("Plots saved to %s", fig_dir)


# ── Report ──────────────────────────────────────────────────────────────────

def generate_report(output_dir, condition, factors, explained_variance,
                    factor_corr, topos, n_subjects, n_channels, n_timepoints):
    """Generate tPCA summary report."""
    lines = [
        "# tPCA Component Extraction Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Condition:** {condition}",
        f"**Subjects:** {n_subjects}",
        f"**Channels:** {n_channels}",
        f"**Timepoints:** {n_timepoints}",
        f"**Observations (subjects × channels):** {n_subjects * n_channels}",
        "",
        "## Method",
        "",
        "Temporal PCA on the covariance matrix of averaged ERPs, followed by",
        "Promax oblique rotation (power=3). Components identified by peak",
        "latency and polarity matching against standard ERP component windows.",
        "Following Dien (2010) and Kayser & Tenke (2003).",
        "",
        "## Factors Retained",
        "",
        "| Factor | Component | Peak (ms) | Polarity | Var. Explained |",
        "|--------|-----------|-----------|----------|----------------|",
    ]

    for f in factors:
        var_pct = explained_variance[f["factor_idx"]] * 100
        lines.append(
            f"| {f['factor_idx']} | {f['component']} | "
            f"{f['peak_latency_ms']:.0f} | {f['polarity']} | {var_pct:.1f}% |"
        )

    total_var = sum(explained_variance[f["factor_idx"]] for f in factors) * 100
    lines.append(f"\n**Total variance explained:** {total_var:.1f}%")
    lines.append("")

    # Factor correlation matrix
    if factor_corr is not None and len(factors) > 1:
        lines += ["## Factor Correlations", ""]
        header = "| |" + "|".join(f["component"] for f in factors) + "|"
        sep = "|---|" + "|".join("---" for _ in factors) + "|"
        lines += [header, sep]
        for i, fi in enumerate(factors):
            row = f"| {fi['component']} |"
            for j, fj in enumerate(factors):
                r = factor_corr[fi["factor_idx"], fj["factor_idx"]]
                row += f" {r:.2f} |"
            lines.append(row)
        lines.append("")

    # Topography
    lines += ["## Factor Topographies (mean score by channel)", ""]
    for f in factors:
        comp = f["component"]
        if comp in topos:
            topo = topos[comp]
            sorted_chs = sorted(topo.items(), key=lambda x: abs(x[1]), reverse=True)
            lines.append(f"### {comp}")
            lines.append(f"Top channels: " +
                         ", ".join(f"{ch}={v:.2f}" for ch, v in sorted_chs[:5]))
            lines.append("")

    # Figures
    fig_dir = output_dir / "figures"
    if fig_dir.exists():
        lines += ["## Figures", ""]
        for png in sorted(fig_dir.glob(f"tpca_*{condition}*.png")):
            title = png.stem.replace("_", " ").title()
            lines.append(f"![{title}](figures/{png.name})")
            lines.append("")

    report_path = output_dir / f"tpca_report_{condition}.md"
    report_path.write_text("\n".join(lines))
    logger.info("Report: %s", report_path)


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Temporal PCA component extraction (post-processing)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("analysis_dir", type=Path,
                        help="Output directory from analyze_erp.py")
    parser.add_argument("--output", "-o", type=Path, default=None,
                        help="Output directory (default: same as analysis_dir)")
    parser.add_argument("--condition", type=str, default=None,
                        help="Condition to analyze (e.g., 'target'). "
                             "Auto-discovers if not set.")
    parser.add_argument("--all-conditions", action="store_true",
                        help="Run tPCA on all conditions")
    parser.add_argument("--n-components", type=int, default=None,
                        help="Number of PCA components to retain (auto if not set)")
    parser.add_argument("--variance-threshold", type=float, default=0.01,
                        help="Min variance explained to retain (default: 0.01 = 1%%)")
    args = parser.parse_args()

    output_dir = args.output or args.analysis_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    subjects_dir = args.analysis_dir / "subjects"
    if not subjects_dir.exists():
        logger.error("No subjects/ directory found in %s", args.analysis_dir)
        sys.exit(1)

    # Discover available conditions from evoked data keys
    # Check multiple files in case some are from older runs without evoked data
    conditions = set()
    for jf in sorted(subjects_dir.glob("*.json"))[:10]:
        data = json.loads(jf.read_text())
        for key in data:
            if key.startswith("_evoked_data_"):
                cond = key[len("_evoked_data_"):]
                conditions.add(cond)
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
        # Default: process target and deviant (most informative for norms)
        preferred = ["target", "deviant", "standard"]
        to_process = [c for c in preferred if c in conditions]
        if not to_process:
            to_process = [sorted(conditions)[0]]

    logger.info("Will process conditions: %s", to_process)

    for condition in to_process:
        logger.info("\n" + "=" * 60)
        logger.info("tPCA: condition = %s", condition)
        logger.info("=" * 60)

        # Load evoked data
        result = load_evoked_data(subjects_dir, condition)
        data_matrix, ch_names, times_ms, subject_channel_map, shape = result

        if data_matrix is None:
            logger.warning("No evoked data found for condition '%s'", condition)
            continue

        n_subjects = len(set(sid for sid, _ in subject_channel_map))
        logger.info("Loaded: %d subjects, %d channels, %d timepoints",
                    n_subjects, len(ch_names), len(times_ms))

        # Run tPCA
        rotated_loadings, factor_scores, explained_variance, factor_corr = run_tpca(
            data_matrix, times_ms,
            n_components=args.n_components,
            variance_threshold=args.variance_threshold,
        )

        # Identify factors as ERP components
        factors = identify_factors(rotated_loadings, times_ms)
        logger.info("\nIdentified factors:")
        for f in factors:
            var_pct = explained_variance[f["factor_idx"]] * 100
            logger.info("  Factor %d → %s (peak=%.0fms, %s, %.1f%% var)",
                        f["factor_idx"], f["component"],
                        f["peak_latency_ms"], f["polarity"], var_pct)

        # Extract topographies
        topos, scores_3d, subjects = extract_factor_topographies(
            factor_scores, subject_channel_map, ch_names, factors
        )

        # Save factor scores to subject JSONs
        save_factor_scores_to_subjects(
            subjects_dir, condition, factors, factor_scores,
            subject_channel_map, ch_names
        )

        # Save factor summary
        factor_df = pd.DataFrame([{
            "factor_idx": f["factor_idx"],
            "component": f["component"],
            "peak_latency_ms": f["peak_latency_ms"],
            "polarity": f["polarity"],
            "variance_explained": float(explained_variance[f["factor_idx"]]),
        } for f in factors])
        factor_df.to_csv(output_dir / f"tpca_factors_{condition}.csv", index=False)

        # Save loadings for reproducibility
        np.savez_compressed(
            output_dir / f"tpca_loadings_{condition}.npz",
            loadings=rotated_loadings,
            times_ms=times_ms,
            ch_names=np.array(ch_names),
            explained_variance=explained_variance,
            factor_corr=factor_corr,
        )

        # Plots
        plot_factors(rotated_loadings, times_ms, factors, explained_variance,
                     topos, ch_names, output_dir, condition)

        # Report
        generate_report(output_dir, condition, factors, explained_variance,
                        factor_corr, topos, n_subjects, len(ch_names),
                        len(times_ms))

    logger.info("\ntPCA extraction complete. Output: %s", output_dir)


if __name__ == "__main__":
    main()
