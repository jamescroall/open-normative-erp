#!/usr/bin/env python3
"""General-purpose condition classifier using analyze_erp.py output.

Works with any dataset that has group labels in participants.tsv.
Compares ARCparam, ERP component, and combined feature sets using
leave-one-out cross-validated logistic regression.

Generalized from tbi_classifier.py — works for TBI, ADHD, anxiety, etc.

Usage:
    # TBI: control vs mTBI vs chronic
    python scripts/condition_classifier.py ./tbi_output/ \\
        /Volumes/dev/Data/ERP/tbi/ -o ./tbi_classifier

    # Any dataset with groups in participants.tsv
    python scripts/condition_classifier.py ./analysis_output/ \\
        /path/to/bids/dataset/ -o ./classifier_output

    # Custom group column and reference group
    python scripts/condition_classifier.py ./analysis_output/ \\
        /path/to/dataset/ -o ./output \\
        --group-col diagnosis --reference-group healthy

    # Skip spectral slope extraction (faster)
    python scripts/condition_classifier.py ./analysis_output/ \\
        /path/to/dataset/ -o ./output --skip-slope

Requirements:
    pip install mne numpy scipy pandas scikit-learn matplotlib
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.signal import welch

logger = logging.getLogger("condition_classifier")

NON_EEG_CHANNELS = {"VEOG", "EKG", "ECG", "EMG", "HEOG", "VREF", "Status",
                     "STI 014", "STI014", "GSR", "RESP", "TEMP"}


# ── Spectral Slope ──────────────────────────────────────────────────────────

def extract_baseline_slope(data_dir, subject_id, session=None):
    """Extract 1/f spectral slope from continuous EEG data.

    Searches for the subject's EEG file and computes spectral slope
    from 2-40 Hz log-log fit.
    """
    # Find subject directory
    sub_dir = data_dir / subject_id
    if not sub_dir.exists():
        return None

    # Find EEG files (with or without sessions)
    eeg_dirs = []
    if session:
        eeg_dirs.append(sub_dir / session / "eeg")
    else:
        for ses_dir in sorted(sub_dir.glob("ses-*")):
            eeg_dirs.append(ses_dir / "eeg")
        if not eeg_dirs:
            eeg_dirs.append(sub_dir / "eeg")

    for eeg_dir in eeg_dirs:
        if not eeg_dir.exists():
            continue

        # Find any EEG file
        eeg_file = None
        for ext in ["*.vhdr", "*.set", "*.edf", "*.bdf"]:
            files = sorted(eeg_dir.glob(ext))
            if files:
                eeg_file = files[0]
                break

        if eeg_file is None:
            continue

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                raw = mne.io.read_raw(str(eeg_file), preload=True, verbose=False)

            eeg_picks = [ch for ch in raw.ch_names if ch not in NON_EEG_CHANNELS]
            raw.pick(eeg_picks)
            raw.filter(l_freq=0.5, h_freq=50.0, verbose=False)
            raw.set_eeg_reference("average", verbose=False)

            if raw.info["sfreq"] != 256.0:
                raw.resample(256.0, verbose=False)

            sfreq = raw.info["sfreq"]
            data = raw.get_data()

            # Average across channels, compute PSD
            mean_signal = np.mean(data, axis=0)
            freqs, psd = welch(mean_signal, fs=sfreq, nperseg=int(sfreq * 2),
                              noverlap=int(sfreq), nfft=int(sfreq * 4))

            # Fit 1/f slope in 2-40 Hz
            mask = (freqs >= 2) & (freqs <= 40)
            log_freqs = np.log10(freqs[mask])
            log_psd = np.log10(psd[mask])
            slope_result = st.linregress(log_freqs, log_psd)

            return {
                "slope": float(slope_result.slope),
                "slope_intercept": float(slope_result.intercept),
                "slope_r2": float(slope_result.rvalue ** 2),
            }

        except Exception as e:
            logger.debug("Slope extraction failed for %s: %s", subject_id, e)

    return None


# ── Load Results ────────────────────────────────────────────────────────────

def load_results(analysis_dir, data_dir, group_col=None, extract_slopes=True):
    """Load per-subject results and demographics.

    Auto-discovers group column from participants.tsv if not specified.
    """
    # Load demographics
    participants_path = data_dir / "participants.tsv"
    demo = pd.DataFrame()
    actual_group_col = None

    if participants_path.exists():
        demo = pd.read_csv(participants_path, sep="\t")

        # Find group column
        if group_col and group_col in demo.columns:
            actual_group_col = group_col
        else:
            for col in ["Group", "group", "diagnosis", "condition",
                        "participant_group", "ADHD_binary"]:
                if col in demo.columns:
                    actual_group_col = col
                    break

        if actual_group_col:
            logger.info("Using group column: '%s' (values: %s)",
                        actual_group_col,
                        demo[actual_group_col].value_counts().to_dict())

    # Build lookup maps
    group_map = {}
    age_map = {}
    sex_map = {}
    if not demo.empty and "participant_id" in demo.columns:
        if actual_group_col:
            group_map = dict(zip(demo["participant_id"], demo[actual_group_col]))
        if "age" in demo.columns:
            age_map = dict(zip(demo["participant_id"], demo["age"]))
        # Handle grouped ages (e.g., "18 to 22")
        if "Age_Grouped" in demo.columns and not age_map:
            for _, row in demo.iterrows():
                m = re.match(r"(\d+)\s*to\s*(\d+)", str(row.get("Age_Grouped", "")))
                if m:
                    age_map[row["participant_id"]] = (int(m.group(1)) + int(m.group(2))) / 2.0
        sex_col = "sex" if "sex" in demo.columns else "Gender"
        if sex_col in demo.columns:
            sex_map = dict(zip(demo["participant_id"], demo[sex_col]))

    # Load subject JSONs
    subjects_dir = analysis_dir / "subjects"
    rows = []

    for f in sorted(subjects_dir.glob("*.json")):
        r = json.load(open(f))
        if not r.get("success"):
            continue
        sid = r["subject_id"]
        row = {
            "subject": sid,
            "group": group_map.get(sid),
            "age": age_map.get(sid),
            "sex": sex_map.get(sid),
        }
        # Extract scalar metrics
        for k, v in r.items():
            if isinstance(v, (int, float)) and v is not None:
                row[k] = v
        rows.append(row)

    df = pd.DataFrame(rows)

    if df.empty:
        logger.error("No successful subjects found in %s", subjects_dir)
        return df

    # Drop subjects with no group
    if "group" in df.columns:
        n_before = len(df)
        df = df.dropna(subset=["group"])
        if len(df) < n_before:
            logger.info("Dropped %d subjects with no group label", n_before - len(df))

    # Extract spectral slopes
    if extract_slopes and len(df) > 0:
        logger.info("Extracting spectral slopes from %d subjects...", len(df))
        slopes = []
        for i, row in df.iterrows():
            result = extract_baseline_slope(data_dir, row["subject"])
            if result:
                slopes.append({"subject": row["subject"], **result})
            else:
                slopes.append({"subject": row["subject"]})
            if (i + 1) % 10 == 0:
                logger.info("  %d/%d slopes", i + 1, len(df))
        slope_df = pd.DataFrame(slopes)
        df = df.merge(slope_df, on="subject", how="left")
        logger.info("Slope extraction complete")

    return df


# ── Auto-discover Feature Sets ──────────────────────────────────────────────

def discover_feature_sets(df, condition=None):
    """Auto-discover available feature sets from column names.

    Args:
        df: DataFrame with all metric columns
        condition: If specified, only use columns ending with this condition
                   suffix (e.g., "S200", "target", "standard")

    Returns dict of {name: [column_list]} for classification.
    """
    def _filter(cols):
        """Filter columns to match condition suffix if specified."""
        if condition is None:
            return cols
        return [c for c in cols if c.endswith(f"_{condition}")]

    # Find condition suffixes (e.g., "standard", "target", "S200")
    tci_cols = _filter([c for c in df.columns if c.startswith("tci_tci_") and df[c].notna().sum() >= 5])
    # Prefer mean_amplitude (research-grade), fall back to peak_amplitude or amplitude (legacy)
    p3b_cols = _filter([c for c in df.columns if c.startswith("P3b_mean_amplitude_") and not "_avg_" in c and df[c].notna().sum() >= 5])
    if not p3b_cols:
        p3b_cols = _filter([c for c in df.columns if c.startswith("P3b_peak_amplitude_") and not "_avg_" in c and df[c].notna().sum() >= 5])
    if not p3b_cols:
        p3b_cols = _filter([c for c in df.columns if c.startswith("P3b_amplitude_") and df[c].notna().sum() >= 5])
    gfp_cols = _filter([c for c in df.columns if "gfp_recovery_ms_" in c and df[c].notna().sum() >= 5])
    gamma_dur_cols = _filter([c for c in df.columns if "gamma_total_duration_s_" in c and df[c].notna().sum() >= 5])
    arc_amp_cols = _filter([c for c in df.columns if "arc_amplitude_uv_" in c and df[c].notna().sum() >= 5])
    p3b_lat_cols = _filter([c for c in df.columns if c.startswith("P3b_fal50_") and "_avg_" not in c and df[c].notna().sum() >= 5])
    if not p3b_lat_cols:
        p3b_lat_cols = _filter([c for c in df.columns if c.startswith("P3b_peak_latency_") and df[c].notna().sum() >= 5])
    if not p3b_lat_cols:
        p3b_lat_cols = _filter([c for c in df.columns if c.startswith("P3b_latency_") and df[c].notna().sum() >= 5])
    p3a_cols = _filter([c for c in df.columns if c.startswith("P3a_mean_amplitude_") and "_avg_" not in c and df[c].notna().sum() >= 5])
    if not p3a_cols:
        p3a_cols = _filter([c for c in df.columns if c.startswith("P3a_amplitude_") and df[c].notna().sum() >= 5])
    n2_cols = _filter([c for c in df.columns if c.startswith("N2_mean_amplitude_") and "_avg_" not in c and df[c].notna().sum() >= 5])
    if not n2_cols:
        n2_cols = _filter([c for c in df.columns if c.startswith("N2_amplitude_") and df[c].notna().sum() >= 5])

    feature_sets = {}

    # Use the first available condition for each metric type
    if p3b_cols:
        feature_sets["P3b only"] = [p3b_cols[0]]
    if p3b_cols and p3b_lat_cols:
        feature_sets["P3b + latency"] = [p3b_cols[0], p3b_lat_cols[0]]
    if tci_cols:
        feature_sets["TCI only"] = [tci_cols[0]]
    if gfp_cols:
        feature_sets["GFP recovery only"] = [gfp_cols[0]]
    if tci_cols and gfp_cols:
        feature_sets["TCI + GFP recovery"] = [tci_cols[0], gfp_cols[0]]

    # ARCparam full
    arc_full = []
    if tci_cols:
        arc_full.append(tci_cols[0])
    if gfp_cols:
        arc_full.append(gfp_cols[0])
    if gamma_dur_cols:
        arc_full.append(gamma_dur_cols[0])
    if arc_amp_cols:
        arc_full.append(arc_amp_cols[0])
    if len(arc_full) >= 2:
        feature_sets["ARCparam full"] = arc_full

    # ARCparam + P3b
    if arc_full and p3b_cols:
        feature_sets["ARCparam + P3b"] = arc_full + [p3b_cols[0]]

    # ARCparam + P3b + slope
    if arc_full and p3b_cols and "slope" in df.columns:
        feature_sets["ARCparam + P3b + slope"] = arc_full + [p3b_cols[0], "slope"]

    # All + age
    if arc_full and p3b_cols and "age" in df.columns:
        all_feats = arc_full + [p3b_cols[0]]
        if "slope" in df.columns:
            all_feats.append("slope")
        all_feats.append("age")
        feature_sets["All + age"] = all_feats

    # Traditional ERP components
    erp_feats = []
    for cols in [p3b_cols, p3a_cols, n2_cols]:
        if cols:
            erp_feats.append(cols[0])
    if len(erp_feats) >= 2:
        feature_sets["ERP components"] = erp_feats

    return feature_sets


# ── Classification ──────────────────────────────────────────────────────────

def run_classifiers(df, output_dir, reference_group=None, condition=None):
    """Run LOO-CV classifiers comparing feature sets."""
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.preprocessing import StandardScaler
        from sklearn.metrics import roc_auc_score, roc_curve
        from sklearn.model_selection import LeaveOneOut
    except ImportError:
        logger.error("scikit-learn required: pip install scikit-learn")
        return [], pd.DataFrame()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        plt = None

    groups = sorted(df["group"].dropna().unique(), key=str)
    logger.info("Groups found: %s", {str(g): int((df["group"] == g).sum()) for g in groups})

    if len(groups) < 2:
        logger.error("Need at least 2 groups for classification")
        return [], pd.DataFrame()

    # Determine reference group
    ref = reference_group
    if ref is None:
        for g in groups:
            gs = str(g).lower()
            if gs in ("control", "controls", "healthy", "0", "hc", "td"):
                ref = g
                break
        if ref is None:
            ref = groups[0]
    logger.info("Reference group: %s", ref)

    # Build group name map
    group_names = {}
    for g in groups:
        gs = str(g)
        if gs == "0":
            group_names[g] = "Control"
        elif gs == "1":
            group_names[g] = "Group_1"
        elif gs == "2":
            group_names[g] = "Group_2"
        else:
            group_names[g] = gs

    # Discover features
    feature_sets = discover_feature_sets(df, condition=condition)
    logger.info("Feature sets discovered: %s", list(feature_sets.keys()))
    if condition:
        logger.info("Condition filter: %s", condition)

    if not feature_sets:
        logger.error("No feature sets could be constructed from available columns")
        return [], pd.DataFrame()

    results = []

    # Run binary classifications: reference vs each other group, and reference vs all others
    comparisons = []

    # Reference vs all others
    if len(groups) > 2:
        df_all = df.copy()
        df_all["binary_label"] = (df_all["group"] != ref).astype(int)
        other_names = [group_names.get(g, str(g)) for g in groups if g != ref]
        comparisons.append((f"{group_names.get(ref, ref)} vs All ({'+'.join(other_names)})", df_all))

    # Reference vs each other
    for g in groups:
        if g == ref:
            continue
        df_pair = df[df["group"].isin([ref, g])].copy()
        df_pair["binary_label"] = (df_pair["group"] != ref).astype(int)
        comparisons.append((
            f"{group_names.get(ref, ref)} vs {group_names.get(g, str(g))}",
            df_pair
        ))

    for comparison_name, comp_df in comparisons:
        logger.info("\n=== %s (N=%d) ===", comparison_name, len(comp_df))

        for fs_name, features in feature_sets.items():
            available = [f for f in features if f in comp_df.columns]
            if not available:
                continue

            valid = comp_df.dropna(subset=available + ["binary_label"])
            if len(valid) < 10:
                continue

            X = valid[available].values
            y = valid["binary_label"].values

            if len(np.unique(y)) < 2:
                continue

            # LOO-CV
            loo = LeaveOneOut()
            y_pred_proba = np.zeros(len(y))
            y_pred = np.zeros(len(y), dtype=int)

            for train_idx, test_idx in loo.split(X):
                X_train, X_test = X[train_idx], X[test_idx]
                y_train = y[train_idx]

                scaler = StandardScaler()
                X_train_s = scaler.fit_transform(X_train)
                X_test_s = scaler.transform(X_test)

                clf = LogisticRegression(
                    penalty="l2", C=1.0, max_iter=1000,
                    solver="lbfgs", random_state=42,
                )
                clf.fit(X_train_s, y_train)
                y_pred_proba[test_idx] = clf.predict_proba(X_test_s)[:, 1]
                y_pred[test_idx] = clf.predict(X_test_s)

            try:
                auc = roc_auc_score(y, y_pred_proba)
            except Exception:
                auc = None

            accuracy = np.mean(y_pred == y)
            sensitivity = np.mean(y_pred[y == 1] == 1) if np.sum(y == 1) > 0 else None
            specificity = np.mean(y_pred[y == 0] == 0) if np.sum(y == 0) > 0 else None

            result = {
                "comparison": comparison_name,
                "feature_set": fs_name,
                "features": available,
                "n_features": len(available),
                "n_subjects": len(valid),
                "auc": round(auc, 3) if auc else None,
                "accuracy": round(accuracy, 3),
                "sensitivity": round(sensitivity, 3) if sensitivity else None,
                "specificity": round(specificity, 3) if specificity else None,
                "y_true": y.tolist(),
                "y_pred_proba": y_pred_proba.tolist(),
            }
            results.append(result)

            logger.info(
                "  %-25s AUC=%.3f  Acc=%.3f  Sens=%.3f  Spec=%.3f  (N=%d, %d feat)",
                fs_name, auc or 0, accuracy,
                sensitivity or 0, specificity or 0,
                len(valid), len(available),
            )

    # Save results
    results_df = pd.DataFrame([
        {k: v for k, v in r.items() if k not in ("y_true", "y_pred_proba", "features")}
        for r in results
    ])
    results_df.to_csv(output_dir / "classifier_results.csv", index=False)

    # ROC plots
    if plt and results:
        fig_dir = output_dir / "figures"
        fig_dir.mkdir(exist_ok=True)

        color_cycle = ["#2196F3", "#F44336", "#4CAF50", "#FF9800", "#9C27B0",
                       "#E91E63", "#00BCD4", "#795548", "#607D8B"]

        for comparison_name in sorted(set(r["comparison"] for r in results)):
            comp_results = [r for r in results if r["comparison"] == comparison_name]
            if not comp_results:
                continue

            fig, ax = plt.subplots(figsize=(8, 7))

            for i, r in enumerate(sorted(comp_results, key=lambda x: -(x["auc"] or 0))):
                y_true = np.array(r["y_true"])
                y_proba = np.array(r["y_pred_proba"])
                if r["auc"] is None:
                    continue
                fpr, tpr, _ = roc_curve(y_true, y_proba)
                color = color_cycle[i % len(color_cycle)]
                lw = 3 if "ARCparam" in r["feature_set"] else 1.5
                ax.plot(fpr, tpr, color=color, linewidth=lw,
                        label=f"{r['feature_set']} (AUC={r['auc']:.3f})")

            ax.plot([0, 1], [0, 1], "k--", linewidth=0.5, alpha=0.5)
            ax.set_xlabel("False Positive Rate", fontsize=12)
            ax.set_ylabel("True Positive Rate", fontsize=12)
            ax.set_title(f"ROC: {comparison_name}", fontsize=14)
            ax.legend(fontsize=9, loc="lower right")
            plt.tight_layout()

            safe = re.sub(r"[^a-zA-Z0-9]+", "_", comparison_name).strip("_")
            plt.savefig(fig_dir / f"roc_{safe}.png", dpi=150)
            plt.close()

        logger.info("ROC plots saved to %s", fig_dir)

    return results, results_df


# ── Age Confound Analysis ───────────────────────────────────────────────────

def check_age_confound(df, reference_group):
    """Check if key metrics correlate with age in the reference group."""
    ref_df = df[df["group"] == reference_group]
    if "age" not in ref_df.columns or ref_df["age"].notna().sum() < 5:
        return []

    results = []
    metric_patterns = [
        ("tci_tci_", "TCI"),
        ("tci_gfp_recovery_ms_", "GFP recovery"),
        ("P3b_amplitude_", "P3b amplitude"),
        ("P3a_amplitude_", "P3a amplitude"),
        ("slope", "Spectral slope"),
    ]
    for pattern, name in metric_patterns:
        cols = [c for c in ref_df.columns if c.startswith(pattern) and ref_df[c].notna().sum() >= 5]
        if pattern == "slope" and "slope" in ref_df.columns:
            cols = ["slope"]
        for col in cols[:1]:
            valid = ref_df.dropna(subset=[col, "age"])
            if len(valid) >= 5:
                r, p = st.pearsonr(valid["age"], valid[col])
                results.append({
                    "metric": name,
                    "column": col,
                    "r": round(float(r), 3),
                    "p": round(float(p), 4),
                    "confounded": p < 0.05,
                })
    return results


# ── Report ──────────────────────────────────────────────────────────────────

def generate_report(output_dir, df, results_df, age_confound, reference_group):
    """Generate markdown classifier report."""
    groups = sorted(df["group"].dropna().unique(), key=str)
    group_counts = df["group"].value_counts()
    dataset = df.get("dataset", pd.Series(["unknown"])).iloc[0] if "dataset" in df.columns else "unknown"

    lines = [
        "# Condition Classifier Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Dataset:** {dataset}, N={len(df)} subjects",
        f"**Groups:** {', '.join(f'{g}={int(group_counts.get(g, 0))}' for g in groups)}",
        f"**Reference group:** {reference_group}",
        "",
    ]

    # Age confound
    if age_confound:
        lines += [
            "## Age Confound Check",
            "",
            f"Correlations with age in {reference_group} group:",
            "",
            "| Metric | r | p | Confounded? |",
            "|--------|---|---|-------------|",
        ]
        for ac in age_confound:
            lines.append(f"| {ac['metric']} | {ac['r']:.3f} | {ac['p']:.4f} | "
                         f"{'Yes' if ac['confounded'] else 'No'} |")
        lines.append("")

    # Group descriptives for key metrics
    lines += ["## Group Descriptives", ""]
    key_patterns = ["tci_tci_", "tci_gfp_recovery_ms_", "P3b_amplitude_",
                    "P3a_amplitude_", "slope"]
    for pattern in key_patterns:
        cols = [c for c in df.columns if c.startswith(pattern) and df[c].notna().sum() >= 5]
        if pattern == "slope" and "slope" in df.columns:
            cols = ["slope"]
        for col in cols[:1]:
            short = col.replace("tci_", "").replace("_S200", "").replace("_standard", "").replace("_target", "")
            lines += [f"### {short}", "",
                      "| Group | Mean | SD | N |", "|-------|------|----|---|"]
            for g in groups:
                vals = df[df["group"] == g][col].dropna()
                if len(vals) > 0:
                    lines.append(f"| {g} | {vals.mean():.3f} | {vals.std():.3f} | {len(vals)} |")
            lines.append("")

    # Classifier comparison
    if not results_df.empty:
        for comparison in results_df["comparison"].unique():
            comp = results_df[results_df["comparison"] == comparison].sort_values(
                "auc", ascending=False
            )
            lines += [
                f"## Classification: {comparison}",
                "",
                "LOO-CV logistic regression.",
                "",
                "| Feature Set | AUC | Accuracy | Sensitivity | Specificity | N | Features |",
                "|-------------|-----|----------|-------------|-------------|---|----------|",
            ]
            for _, row in comp.iterrows():
                auc = f"{row['auc']:.3f}" if row['auc'] is not None else "-"
                acc = f"{row['accuracy']:.3f}" if row['accuracy'] is not None else "-"
                sens = f"{row['sensitivity']:.3f}" if row['sensitivity'] is not None else "-"
                spec = f"{row['specificity']:.3f}" if row['specificity'] is not None else "-"
                lines.append(f"| {row['feature_set']} | {auc} | {acc} | "
                             f"{sens} | {spec} | {row['n_subjects']} | {row['n_features']} |")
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
    logger.info("Report: %s", output_dir / "report.md")


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="General-purpose condition classifier using analyze_erp.py output",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("analysis_dir", type=Path,
                        help="Output directory from analyze_erp.py")
    parser.add_argument("data_dir", type=Path,
                        help="BIDS dataset root (for participants.tsv)")
    parser.add_argument("--output", "-o", type=Path,
                        default=Path("./classifier_output"))
    parser.add_argument("--group-col", type=str, default=None,
                        help="Column in participants.tsv with group labels")
    parser.add_argument("--reference-group", type=str, default=None,
                        help="Reference group label (auto-detect if not set)")
    parser.add_argument("--skip-slope", action="store_true",
                        help="Skip spectral slope extraction")
    parser.add_argument("--condition", type=str, default=None,
                        help="Condition suffix to use for features "
                             "(e.g., 'S200', 'target', 'standard'). "
                             "Auto-selects first available if not set.")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # Load results
    df = load_results(args.analysis_dir, args.data_dir,
                      group_col=args.group_col,
                      extract_slopes=not args.skip_slope)

    if df.empty:
        logger.error("No data loaded")
        sys.exit(1)

    logger.info("Loaded %d subjects", len(df))

    # Determine reference group
    ref = args.reference_group
    if ref is None:
        groups = sorted(df["group"].dropna().unique(), key=str)
        for g in groups:
            gs = str(g).lower()
            if gs in ("control", "controls", "healthy", "0", "hc", "td"):
                ref = g
                break
        if ref is None:
            ref = groups[0]

    # Save combined features
    saveable_cols = [c for c in df.columns
                     if df[c].dtype != object or c in ("subject", "group")]
    df[saveable_cols].to_csv(args.output / "combined_features.csv", index=False)

    # Age confound
    age_confound = check_age_confound(df, ref)
    if age_confound:
        logger.info("\nAge confounds in %s group:", ref)
        for ac in age_confound:
            flag = " ***" if ac["confounded"] else ""
            logger.info("  %s: r=%.3f, p=%.4f%s", ac["metric"], ac["r"], ac["p"], flag)

    # Classification
    results, results_df = run_classifiers(df, args.output, reference_group=ref,
                                          condition=args.condition)

    # Report
    generate_report(args.output, df, results_df, age_confound, ref)

    logger.info("\nDone. Output: %s", args.output)


if __name__ == "__main__":
    main()
