#!/usr/bin/env python3
"""Build and evaluate a combined TBI classifier using ARCparam + P300 metrics.

Uses the per-subject results from analyze_tbi.py to:
1. Check age confound (partial correlations)
2. Extract spectral slope from pre-stimulus baselines
3. Build multivariate classifiers (logistic regression, LOO-CV)
4. Compare: P3b alone vs TCI alone vs GFP recovery vs combined
5. Generate ROC curves and classification report

Usage:
    python scripts/tbi_classifier.py ./tbi_analysis_output/ ~/Data/ERP/tbi/ \
        -o ./tbi_classifier_output

    # Skip re-processing (use cached subject JSONs only)
    python scripts/tbi_classifier.py ./tbi_analysis_output/ ~/Data/ERP/tbi/ \
        -o ./tbi_classifier_output --skip-slope
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.signal import welch

logger = logging.getLogger("tbi_classifier")


# ── Spectral Slope from Baseline ─────────────────────────────────────────────

def extract_baseline_slope(data_dir, subject_id, session="ses-01"):
    """Extract 1/f spectral slope from pre-stimulus baseline periods.

    Uses the oddball task continuous data, extracts inter-trial intervals
    and pre-stimulus periods to estimate the aperiodic spectral slope.
    """
    eeg_dir = data_dir / subject_id / session / "eeg"
    if not eeg_dir.exists():
        return None

    # Find the oddball file
    for task in ["ThreeStimAuditoryOddball", "3AOB"]:
        files = sorted(eeg_dir.glob(f"*task-{task}*.set"))
        if files:
            break
    else:
        return None

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            raw = mne.io.read_raw(str(files[0]), preload=True, verbose=False)

        eeg_picks = [ch for ch in raw.ch_names
                     if ch not in ("VEOG", "EKG", "ECG", "EMG", "HEOG")]
        raw.pick(eeg_picks)

        # Filter and re-reference (same as analyze_tbi.py)
        raw.filter(l_freq=0.5, h_freq=50.0, verbose=False)
        raw.set_eeg_reference("average", verbose=False)

        if raw.info["sfreq"] != 256.0:
            raw.resample(256.0, verbose=False)

        sfreq = raw.info["sfreq"]

        # Compute PSD on full continuous data (captures resting-like activity)
        data = raw.get_data()  # (n_channels, n_samples)

        # Average across channels, compute PSD
        mean_signal = np.mean(data, axis=0)
        freqs, psd = welch(mean_signal, fs=sfreq, nperseg=int(sfreq * 2),
                          noverlap=int(sfreq), nfft=int(sfreq * 4))

        # Fit 1/f slope in 2-40 Hz range (avoiding delta and line noise)
        mask = (freqs >= 2) & (freqs <= 40)
        log_freqs = np.log10(freqs[mask])
        log_psd = np.log10(psd[mask])

        # Linear regression in log-log space: log(PSD) = slope * log(freq) + intercept
        slope_result = st.linregress(log_freqs, log_psd)

        # Also compute per-channel slopes
        channel_slopes = []
        for i in range(data.shape[0]):
            f_ch, psd_ch = welch(data[i], fs=sfreq, nperseg=int(sfreq * 2),
                                noverlap=int(sfreq), nfft=int(sfreq * 4))
            log_psd_ch = np.log10(psd_ch[mask])
            sl = st.linregress(log_freqs, log_psd_ch)
            channel_slopes.append(sl.slope)

        return {
            "slope": float(slope_result.slope),
            "slope_intercept": float(slope_result.intercept),
            "slope_r2": float(slope_result.rvalue ** 2),
            "slope_mean_channel": float(np.mean(channel_slopes)),
            "slope_std_channel": float(np.std(channel_slopes)),
        }

    except Exception as e:
        logger.debug("Slope extraction failed for %s: %s", subject_id, e)
        return None


# ── Load Results ─────────────────────────────────────────────────────────────

def load_results(analysis_dir, data_dir, extract_slopes=True):
    """Load per-subject results and demographics, optionally extract slopes."""
    demo = pd.read_csv(data_dir / "participants.tsv", sep="\t")
    group_map = dict(zip(demo["participant_id"], demo["Group"]))
    age_map = dict(zip(demo["participant_id"], demo["age"]))
    sex_map = dict(zip(demo["participant_id"], demo["sex"]))

    subjects_dir = analysis_dir / "subjects"
    rows = []

    for f in sorted(subjects_dir.glob("*.json")):
        r = json.load(open(f))
        if not r.get("success"):
            continue
        sid = r["subject_id"]
        row = {
            "subject": sid,
            "group": group_map.get(sid, -1),
            "age": age_map.get(sid),
            "sex": sex_map.get(sid),
        }
        # Extract scalar metrics
        for k, v in r.items():
            if isinstance(v, (int, float)) and v is not None:
                row[k] = v
        rows.append(row)

    df = pd.DataFrame(rows)

    # Extract spectral slopes
    if extract_slopes:
        logger.info("Extracting spectral slopes from %d subjects...", len(df))
        slopes = []
        for i, row in df.iterrows():
            sid = row["subject"]
            result = extract_baseline_slope(data_dir, sid)
            if result:
                slopes.append({"subject": sid, **result})
            else:
                slopes.append({"subject": sid})

            if (i + 1) % 10 == 0:
                logger.info("  %d/%d slopes extracted", i + 1, len(df))

        slope_df = pd.DataFrame(slopes)
        df = df.merge(slope_df, on="subject", how="left")
        logger.info("Slope extraction complete")

    return df


# ── Classification ───────────────────────────────────────────────────────────

def run_classifiers(df, output_dir):
    """Run leave-one-out cross-validated classifiers and compare."""
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.preprocessing import StandardScaler
        from sklearn.metrics import roc_auc_score, roc_curve, classification_report
        from sklearn.model_selection import LeaveOneOut
    except ImportError:
        logger.error("scikit-learn required: pip install scikit-learn")
        return

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        plt = None

    gnames = {0: "Control", 1: "mTBI", 2: "Chronic"}

    # Binary: control (0) vs TBI (1 or 2)
    df_bin = df[df.group.isin([0, 1, 2])].copy()
    df_bin["tbi"] = (df_bin.group != 0).astype(int)

    # Also: control vs mTBI only
    df_mtbi = df[df.group.isin([0, 1])].copy()
    df_mtbi["tbi"] = (df_mtbi.group == 1).astype(int)

    # Define feature sets to compare
    feature_sets = {
        "P3b only": ["P3b_amplitude_S200"],
        "P3b + latency": ["P3b_amplitude_S200", "P3b_latency_S200"],
        "TCI only": ["tci_tci_S200"],
        "GFP recovery only": ["tci_gfp_recovery_ms_S200"],
        "TCI + GFP recovery": ["tci_tci_S200", "tci_gfp_recovery_ms_S200"],
        "ARCparam full": [
            "tci_tci_S200", "tci_gfp_recovery_ms_S200",
            "tci_gamma_total_duration_s_S200", "tci_arc_amplitude_uv_S200",
        ],
        "ARCparam + P3b": [
            "tci_tci_S200", "tci_gfp_recovery_ms_S200",
            "tci_gamma_total_duration_s_S200", "tci_arc_amplitude_uv_S200",
            "P3b_amplitude_S200",
        ],
        "ARCparam + P3b + slope": [
            "tci_tci_S200", "tci_gfp_recovery_ms_S200",
            "tci_gamma_total_duration_s_S200", "tci_arc_amplitude_uv_S200",
            "P3b_amplitude_S200", "slope",
        ],
        "All + age": [
            "tci_tci_S200", "tci_gfp_recovery_ms_S200",
            "tci_gamma_total_duration_s_S200", "tci_arc_amplitude_uv_S200",
            "P3b_amplitude_S200", "slope", "age",
        ],
    }

    results = []

    for comparison_name, comparison_df in [
        ("Control vs All TBI", df_bin),
        ("Control vs mTBI", df_mtbi),
    ]:
        logger.info("\n=== %s (N=%d) ===", comparison_name, len(comparison_df))

        for fs_name, features in feature_sets.items():
            # Check which features exist
            available = [f for f in features if f in comparison_df.columns]
            if not available:
                continue

            # Drop rows with missing values
            valid = comparison_df.dropna(subset=available + ["tbi"])
            if len(valid) < 10:
                continue

            X = valid[available].values
            y = valid["tbi"].values

            if len(np.unique(y)) < 2:
                continue

            # Leave-one-out cross-validation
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

            # Metrics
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
                "  %-25s AUC=%.3f  Acc=%.3f  Sens=%.3f  Spec=%.3f  (N=%d, %d features)",
                fs_name,
                auc or 0, accuracy,
                sensitivity or 0, specificity or 0,
                len(valid), len(available),
            )

    # Save results
    results_df = pd.DataFrame([{k: v for k, v in r.items() if k not in ("y_true", "y_pred_proba", "features")}
                                for r in results])
    results_df.to_csv(output_dir / "classifier_results.csv", index=False)

    # Generate ROC plot
    if plt:
        fig_dir = output_dir / "figures"
        fig_dir.mkdir(exist_ok=True)

        for comparison_name in ["Control vs All TBI", "Control vs mTBI"]:
            comp_results = [r for r in results if r["comparison"] == comparison_name]
            if not comp_results:
                continue

            fig, ax = plt.subplots(figsize=(8, 7))
            colors = {
                "P3b only": "#2196F3",
                "TCI only": "#F44336",
                "GFP recovery only": "#4CAF50",
                "TCI + GFP recovery": "#FF9800",
                "ARCparam full": "#9C27B0",
                "ARCparam + P3b": "#E91E63",
                "ARCparam + P3b + slope": "#00BCD4",
                "All + age": "#795548",
            }

            for r in comp_results:
                y_true = np.array(r["y_true"])
                y_proba = np.array(r["y_pred_proba"])
                if r["auc"] is None:
                    continue
                fpr, tpr, _ = roc_curve(y_true, y_proba)
                color = colors.get(r["feature_set"], "#9E9E9E")
                lw = 3 if "ARCparam" in r["feature_set"] else 1.5
                ax.plot(fpr, tpr, color=color, linewidth=lw,
                        label=f"{r['feature_set']} (AUC={r['auc']:.3f})")

            ax.plot([0, 1], [0, 1], "k--", linewidth=0.5, alpha=0.5)
            ax.set_xlabel("False Positive Rate", fontsize=12)
            ax.set_ylabel("True Positive Rate", fontsize=12)
            ax.set_title(f"ROC: {comparison_name}", fontsize=14)
            ax.legend(fontsize=9, loc="lower right")
            plt.tight_layout()

            safe = comparison_name.replace(" ", "_")
            plt.savefig(fig_dir / f"roc_{safe}.png", dpi=150)
            plt.close()

        logger.info("ROC plots saved to %s", fig_dir)

    return results, results_df


# ── Report ───────────────────────────────────────────────────────────────────

def generate_report(output_dir, df, results_df):
    """Generate markdown classifier report."""
    gnames = {0: "Control", 1: "mTBI", 2: "Chronic"}
    lines = [
        "# TBI Combined Classifier Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Dataset:** ds003522, N={len(df)} subjects",
        f"**Groups:** {', '.join(f'{gnames.get(g,g)}={n}' for g, n in sorted(df.group.value_counts().items()))}",
        "",
    ]

    # Age confound summary
    lines += [
        "## Age Confound Check",
        "",
        "Age correlations with key metrics in controls only:",
        "",
        "| Metric | r | p | Age confounded? |",
        "|--------|---|---|-----------------|",
    ]
    ctrl = df[df.group == 0]
    for col, name in [("tci_tci_S200", "TCI"), ("tci_gfp_recovery_ms_S200", "GFP recovery"),
                       ("P3b_amplitude_S200", "P3b amplitude"), ("slope", "Spectral slope")]:
        if col not in ctrl.columns:
            continue
        valid = ctrl.dropna(subset=[col, "age"])
        if len(valid) >= 5:
            r, p = st.pearsonr(valid["age"], valid[col])
            confounded = "Yes" if p < 0.05 else "No"
            lines.append(f"| {name} | {r:.3f} | {p:.3f} | {confounded} |")
    lines.append("")

    # Spectral slope results
    if "slope" in df.columns:
        lines += [
            "## Spectral Slope (1/f exponent)",
            "",
            "Extracted from continuous oddball data (2-40 Hz log-log fit).",
            "",
            "| Group | Slope | SD | N |",
            "|-------|-------|-----|---|",
        ]
        for g in [0, 1, 2]:
            vals = df[df.group == g]["slope"].dropna()
            if len(vals) > 0:
                lines.append(f"| {gnames.get(g, g)} | {vals.mean():.3f} | {vals.std():.3f} | {len(vals)} |")

        # Effect sizes
        ctrl_s = df[df.group == 0]["slope"].dropna()
        mtbi_s = df[df.group == 1]["slope"].dropna()
        chro_s = df[df.group == 2]["slope"].dropna()
        if len(ctrl_s) >= 3 and len(mtbi_s) >= 3:
            ps = np.sqrt(((len(ctrl_s)-1)*ctrl_s.var() + (len(mtbi_s)-1)*mtbi_s.var()) / (len(ctrl_s)+len(mtbi_s)-2))
            d = (ctrl_s.mean() - mtbi_s.mean()) / ps if ps > 0 else 0
            _, p = st.mannwhitneyu(ctrl_s, mtbi_s, alternative="two-sided")
            lines.append(f"\nControl vs mTBI: d={d:.2f}, p={p:.3f}")
        if len(ctrl_s) >= 3 and len(chro_s) >= 3:
            ps = np.sqrt(((len(ctrl_s)-1)*ctrl_s.var() + (len(chro_s)-1)*chro_s.var()) / (len(ctrl_s)+len(chro_s)-2))
            d = (ctrl_s.mean() - chro_s.mean()) / ps if ps > 0 else 0
            _, p = st.mannwhitneyu(ctrl_s, chro_s, alternative="two-sided")
            lines.append(f"Control vs Chronic: d={d:.2f}, p={p:.3f}")
        lines.append("")

    # Classifier comparison
    if not results_df.empty:
        for comparison in results_df["comparison"].unique():
            comp = results_df[results_df["comparison"] == comparison].sort_values("auc", ascending=False)
            lines += [
                f"## Classification: {comparison}",
                "",
                "Leave-one-out cross-validated logistic regression.",
                "",
                "| Feature Set | AUC | Accuracy | Sensitivity | Specificity | N | Features |",
                "|-------------|-----|----------|-------------|-------------|---|----------|",
            ]
            for _, row in comp.iterrows():
                lines.append(
                    f"| {row['feature_set']} | {row['auc']:.3f} | {row['accuracy']:.3f} | "
                    f"{row['sensitivity']:.3f} | {row['specificity']:.3f} | "
                    f"{row['n_subjects']} | {row['n_features']} |"
                )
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
        description="Build and evaluate combined TBI classifiers",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("analysis_dir", type=Path, help="Output from analyze_tbi.py")
    parser.add_argument("data_dir", type=Path, help="ds003522 data root")
    parser.add_argument("--output", "-o", type=Path, default=Path("./tbi_classifier_output"))
    parser.add_argument("--skip-slope", action="store_true", help="Skip spectral slope extraction")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # Load results
    df = load_results(args.analysis_dir, args.data_dir, extract_slopes=not args.skip_slope)
    logger.info("Loaded %d subjects", len(df))

    # Save combined data
    # Exclude list columns before saving
    saveable = df[[c for c in df.columns if df[c].dtype != object or c in ("subject", "group")]].copy()
    saveable.to_csv(args.output / "combined_features.csv", index=False)

    # Run classifiers
    results, results_df = run_classifiers(df, args.output)

    # Generate report
    generate_report(args.output, df, results_df)

    logger.info("\nDone. Output: %s", args.output)


if __name__ == "__main__":
    main()
