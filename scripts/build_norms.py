#!/usr/bin/env python3
"""Build normative ERP distributions from analyze_erp.py output.

Aggregates per-subject JSON results from one or more datasets into a
normative database with NormCells keyed by:
    (age_bin, paradigm, condition, channel, component, metric)

Includes traditional ERP components (N1, P2, N2, P3a, P3b) AND novel
TCI/ARCparam metrics (TCI, GFP recovery, gamma cascade params).

Usage:
    # Build norms from a single dataset
    python scripts/build_norms.py --input ./nencki_output/subjects -o ./norms_output

    # Merge multiple datasets
    python scripts/build_norms.py \\
        --input ./nencki_output/subjects --paradigm oddball \\
        --input ./isbell_output/subjects --paradigm oddball \\
        -o ./merged_norms

    # Custom age bins
    python scripts/build_norms.py --input ./nencki_output/subjects \\
        -o ./norms_output --age-bins 18 25 35 45 55 65

    # Filter to healthy controls only (exclude groups)
    python scripts/build_norms.py --input ./tbi_output/subjects \\
        --participants ~/Data/ERP/tbi/participants.tsv --control-group 0 \\
        -o ./tbi_control_norms
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy import stats

logger = logging.getLogger("build_norms")

# ── Age Binning ──────────────────────────────────────────────────────────────

DEFAULT_AGE_BINS = [18, 25, 35, 45, 55, 65, 80]

PERCENTILE_POINTS = [1, 5, 10, 25, 50, 75, 90, 95, 99]


def bin_label(lower, upper):
    return f"{lower}-{upper - 1}"


def assign_bin(age, bins):
    """Return bin label for an age, or None if out of range."""
    if age is None or (isinstance(age, float) and np.isnan(age)):
        return None
    age = float(age)
    if age < bins[0] or age >= bins[-1]:
        return None
    for i in range(len(bins) - 1):
        if bins[i] <= age < bins[i + 1]:
            return bin_label(bins[i], bins[i + 1])
    return None


# ── NormCell ─────────────────────────────────────────────────────────────────

@dataclass
class NormCell:
    """Statistics for one normative cell.

    Keyed by (age_bin, paradigm, condition, channel, component, metric).
    License is a first-order field — every cell knows what license governs
    its data so consumers can filter by license compatibility.
    """
    age_bin: str
    paradigm: str           # e.g., "oddball", "msit", "gonogo"
    condition: str          # e.g., "standard", "target", "deviant"
    channel: str            # e.g., "Pz", "Fz", "global" (for TCI/GFP)
    component: str          # e.g., "P3b", "N1", "TCI", "GFP"
    metric: str             # e.g., "amplitude", "latency", "tci", "recovery_ms"
    license: str            # e.g., "CC0", "CC-BY-SA-4.0", "DUA-HBN"
    n: int
    mean: float
    sd: float
    normality_p: Optional[float] = None
    percentiles: dict = field(default_factory=dict)
    ci_lower: Optional[float] = None
    ci_upper: Optional[float] = None
    pi_lower: Optional[float] = None
    pi_upper: Optional[float] = None
    datasets: list = field(default_factory=list)  # which datasets contributed


def compute_cell(values, age_bin, paradigm, condition, channel, component,
                 metric, license="CC0", datasets=None):
    """Compute statistics for a single norm cell."""
    arr = np.array(values, dtype=float)
    n = len(arr)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0

    # Normality test
    normality_p = None
    if n >= 3:
        try:
            _, normality_p = stats.shapiro(arr)
            normality_p = float(normality_p)
        except Exception:
            pass

    # Percentiles
    percentiles = {}
    if n >= 2:
        for p in PERCENTILE_POINTS:
            percentiles[str(p)] = round(float(np.percentile(arr, p)), 4)
    elif n == 1:
        for p in PERCENTILE_POINTS:
            percentiles[str(p)] = round(mean, 4)

    # 95% CI for the mean
    ci_lower = ci_upper = None
    if n >= 2 and sd > 0:
        se = sd / np.sqrt(n)
        t_crit = float(stats.t.ppf(0.975, df=n - 1))
        ci_lower = round(float(mean - t_crit * se), 4)
        ci_upper = round(float(mean + t_crit * se), 4)

    # 95% PI for a new observation
    pi_lower = pi_upper = None
    if n >= 2 and sd > 0:
        t_crit = float(stats.t.ppf(0.975, df=n - 1))
        pi_lower = round(float(mean - t_crit * sd * np.sqrt(1 + 1 / n)), 4)
        pi_upper = round(float(mean + t_crit * sd * np.sqrt(1 + 1 / n)), 4)

    return NormCell(
        age_bin=age_bin,
        paradigm=paradigm,
        condition=condition,
        channel=channel,
        component=component,
        metric=metric,
        license=license,
        n=n,
        mean=round(mean, 4),
        sd=round(sd, 4),
        normality_p=round(normality_p, 4) if normality_p is not None else None,
        percentiles=percentiles,
        ci_lower=ci_lower,
        ci_upper=ci_upper,
        pi_lower=pi_lower,
        pi_upper=pi_upper,
        datasets=datasets or [],
    )


# ── Metric Extraction from Subject JSONs ────────────────────────────────────

# Maps analyze_erp.py output keys to (component, metric, channel) tuples
# Channel is "global" for subject-level metrics (TCI, GFP)
METRIC_MAPPINGS = {
    # TCI/ARCparam (subject-level, keyed by condition)
    "tci_tci": ("TCI", "tci", "global"),
    "tci_best_model": ("TCI", "best_model", "global"),
    "tci_arc_natural_frequency_hz": ("ARC", "natural_frequency_hz", "global"),
    "tci_arc_peak_latency_ms": ("ARC", "peak_latency_ms", "global"),
    "tci_arc_amplitude_uv": ("ARC", "amplitude_uv", "global"),
    "tci_smoothing_cutoff_hz": ("ARC", "smoothing_cutoff_hz", "global"),
    "tci_residual_energy": ("ARC", "residual_energy", "global"),
    "tci_alpha_r2": ("ARC", "alpha_r2", "global"),
    "tci_gamma_r2": ("ARC", "gamma_r2", "global"),
    "tci_lognormal_r2": ("ARC", "lognormal_r2", "global"),
    # Gamma cascade params
    "tci_gamma_A": ("gamma_cascade", "amplitude", "global"),
    "tci_gamma_n": ("gamma_cascade", "n_stages", "global"),
    "tci_gamma_tau": ("gamma_cascade", "tau", "global"),
    "tci_gamma_peak_time_s": ("gamma_cascade", "peak_time_s", "global"),
    "tci_gamma_total_duration_s": ("gamma_cascade", "total_duration_s", "global"),
    # Residual temporal complexity (what the arc model doesn't explain)
    "tci_residual_zero_crossings": ("residual", "zero_crossings", "global"),
    "tci_residual_peak_count": ("residual", "peak_count", "global"),
    "tci_residual_rms": ("residual", "rms_uv", "global"),
    "tci_residual_entropy": ("residual", "entropy", "global"),
    "tci_residual_autocorr_lag1": ("residual", "autocorr_lag1", "global"),
    "tci_residual_max_deviation_uv": ("residual", "max_deviation_uv", "global"),
    "tci_residual_max_deviation_latency_ms": ("residual", "max_deviation_latency_ms", "global"),
    "tci_residual_structure_ratio": ("residual", "structure_ratio", "global"),
    # GFP metrics
    "tci_gfp_peak_amplitude": ("GFP", "peak_amplitude_uv", "global"),
    "tci_gfp_peak_latency_ms": ("GFP", "peak_latency_ms", "global"),
    "tci_gfp_recovery_ms": ("GFP", "recovery_ms", "global"),
}

# ERP component patterns: "{component}_{metric}_{condition}"
ERP_COMPONENTS = ["N1", "P2", "N2", "P3a", "P3b"]
# Primary metrics for norms (research-grade extraction)
ERP_METRICS = [
    "mean_amplitude",       # Mean amplitude in window (primary, Luck 2014)
    "fal50",                # 50% fractional area latency (primary latency)
    "peak_amplitude",       # Peak amplitude (secondary, for compatibility)
    "peak_latency",         # Peak latency (secondary)
    "mean_amplitude_avg",   # Cross-channel average mean amplitude
    "peak_amplitude_avg",   # Cross-channel average peak amplitude
    "fal50_avg",            # Cross-channel average FAL50
    # Legacy names (backwards compatible with simple extraction)
    "amplitude", "latency",
]


def extract_metrics_from_subject(subject_data, paradigm, dataset_name):
    """Extract structured metrics from a subject's JSON result.

    Returns list of (condition, channel, component, metric, value) tuples.
    """
    metrics = []

    for key, value in subject_data.items():
        if value is None:
            continue
        if isinstance(value, str):
            continue  # skip non-numeric

        # TCI/ARCparam/GFP metrics: "tci_{metric}_{condition}"
        for prefix, (component, metric, channel) in METRIC_MAPPINGS.items():
            if key.startswith(prefix + "_"):
                condition = key[len(prefix) + 1:]
                try:
                    metrics.append((condition, channel, component, metric, float(value)))
                except (ValueError, TypeError):
                    pass
                break

        # ERP components: "{comp}_{metric}_{condition}"
        for comp in ERP_COMPONENTS:
            for met in ERP_METRICS:
                prefix = f"{comp}_{met}_"
                if key.startswith(prefix):
                    condition = key[len(prefix):]
                    # Get channel: primary_channel for summary metrics,
                    # parse from key for per-channel metrics (e.g., mean_amp_Pz)
                    ch_key = f"{comp}_primary_channel_{condition}"
                    channel = subject_data.get(ch_key)
                    # Fall back to legacy channel key
                    if channel is None:
                        ch_key = f"{comp}_channel_{condition}"
                        channel = subject_data.get(ch_key, "unknown")
                    if channel is None:
                        channel = "unknown"
                    # For cross-channel avg metrics, use "avg" as channel
                    if met.endswith("_avg"):
                        channel = "avg"
                    try:
                        metrics.append((condition, channel, comp, met, float(value)))
                    except (ValueError, TypeError):
                        pass
                    break

        # Spatial ICA metrics: "sica_{component}_{metric}_{condition}"
        if key.startswith("sica_"):
            parts = key.split("_")
            # Pattern: sica_{comp}_{metric}_{condition}
            # e.g., sica_P3b_peak_amplitude_target
            if len(parts) >= 4:
                # Find the condition (last part after known metrics)
                for met in ["peak_amplitude", "peak_latency", "mean_amplitude", "fal50"]:
                    prefix = f"sica_"
                    if f"_{met}_" in key:
                        idx = key.index(f"_{met}_")
                        comp = key[5:idx]  # between "sica_" and "_{met}_"
                        condition = key[idx + len(f"_{met}_"):]
                        try:
                            metrics.append((condition, "sICA", f"sICA_{comp}", met, float(value)))
                        except (ValueError, TypeError):
                            pass
                        break

        # tPCA factor scores: "tpca_{component}_score_{channel}_{condition}"
        # and "tpca_{component}_score_avg_{condition}"
        if key.startswith("tpca_"):
            # Parse: tpca_{comp}_score_{ch_or_avg}_{condition}
            parts = key.split("_")
            if len(parts) >= 5 and "score" in parts:
                score_idx = parts.index("score")
                comp = "_".join(parts[1:score_idx])  # component name
                rest = "_".join(parts[score_idx + 1:])
                # Split rest into channel and condition
                # Channel might be "avg", "primary", or a channel name
                # Condition is the last segment after channels
                # Try known channel patterns
                for ch_prefix in ["avg_", "primary_"]:
                    if rest.startswith(ch_prefix):
                        channel = ch_prefix.rstrip("_")
                        condition = rest[len(ch_prefix):]
                        try:
                            metrics.append((condition, channel,
                                          f"tPCA_{comp}", "factor_score",
                                          float(value)))
                        except (ValueError, TypeError):
                            pass
                        break

    return metrics


# ── Build Normative Database ─────────────────────────────────────────────────

def _resolve_license(licenses):
    """Determine the effective license for a cell with mixed-license data.

    License compatibility rules:
    - All CC0 → CC0
    - Any CC-BY-SA → CC-BY-SA-4.0 (ShareAlike is viral)
    - Any DUA → most restrictive DUA wins
    - Mixed → "mixed" with details

    Returns the effective license string.
    """
    licenses = set(licenses)
    if len(licenses) == 1:
        return licenses.pop()
    if licenses == {"CC0"}:
        return "CC0"
    # CC-BY is compatible with CC0 (attribution required)
    if licenses <= {"CC0", "CC-BY-4.0"}:
        return "CC-BY-4.0"
    # Any ShareAlike makes the whole thing ShareAlike
    if any("SA" in l for l in licenses):
        return "CC-BY-SA-4.0"
    # Any DUA makes it DUA-restricted
    dua_licenses = [l for l in licenses if l.startswith("DUA")]
    if dua_licenses:
        return "+".join(sorted(licenses))
    return "+".join(sorted(licenses))


def build_normative(subjects, age_bins, paradigm):
    """Build NormCells from a list of subject metric dicts.

    Args:
        subjects: List of dicts with keys: age, metrics (list of tuples),
                  dataset, license
        age_bins: Sorted list of bin edges
        paradigm: Paradigm name for this batch

    Returns:
        List of NormCell objects
    """
    # Accumulate: (age_bin, condition, channel, component, metric) → [values]
    accumulator = {}
    dataset_tracker = {}  # same keys → set of dataset names
    license_tracker = {}  # same keys → set of licenses

    for subj in subjects:
        age = subj.get("age")
        age_bin = assign_bin(age, age_bins)
        if age_bin is None:
            continue

        dataset = subj.get("dataset", "unknown")
        license = subj.get("license", "CC0")

        for condition, channel, component, metric, value in subj["metrics"]:
            if np.isnan(value):
                continue
            key = (age_bin, condition, channel, component, metric)
            if key not in accumulator:
                accumulator[key] = []
                dataset_tracker[key] = set()
                license_tracker[key] = set()
            accumulator[key].append(value)
            dataset_tracker[key].add(dataset)
            license_tracker[key].add(license)

    # Build cells
    cells = []
    for key, values in sorted(accumulator.items()):
        age_bin, condition, channel, component, metric = key
        datasets = sorted(dataset_tracker[key])
        license = _resolve_license(license_tracker[key])
        cell = compute_cell(
            values, age_bin, paradigm, condition, channel, component,
            metric, license, datasets
        )
        cells.append(cell)

    return cells


# ── I/O ──────────────────────────────────────────────────────────────────────

def write_norms_json(cells, output_path):
    """Write norms as JSON."""
    # Summarize licenses present
    all_licenses = set(c.license for c in cells)
    data = {
        "version": "2.0",
        "generated": datetime.now(timezone.utc).isoformat(),
        "type": "erp_normative",
        "licenses": sorted(all_licenses),
        "license_note": (
            "Each cell carries a 'license' field indicating the most restrictive "
            "license of the datasets that contributed to it. Filter by license "
            "to get only CC0 cells, or include restricted-license cells for "
            "broader coverage. See docs/licenses.md for details."
        ),
        "n_cells": len(cells),
        "cells": [asdict(c) for c in cells],
    }
    output_path.write_text(json.dumps(data, indent=2))


def write_norms_csv(cells, output_path):
    """Write norms as CSV (one row per cell)."""
    rows = []
    for cell in cells:
        row = {
            "license": cell.license,
            "age_bin": cell.age_bin,
            "paradigm": cell.paradigm,
            "condition": cell.condition,
            "channel": cell.channel,
            "component": cell.component,
            "metric": cell.metric,
            "n": cell.n,
            "mean": cell.mean,
            "sd": cell.sd,
            "normality_p": cell.normality_p,
            "ci_lower": cell.ci_lower,
            "ci_upper": cell.ci_upper,
            "pi_lower": cell.pi_lower,
            "pi_upper": cell.pi_upper,
            "datasets": ",".join(cell.datasets),
        }
        # Add percentiles as columns
        for p in PERCENTILE_POINTS:
            row[f"p{p}"] = cell.percentiles.get(str(p))
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(output_path, index=False)


def write_subjects_csv(subjects, output_path):
    """Write per-subject flat metrics CSV for downstream analysis."""
    rows = []
    for subj in subjects:
        row = {
            "subject_id": subj["subject_id"],
            "age": subj.get("age"),
            "sex": subj.get("sex"),
            "dataset": subj.get("dataset"),
            "paradigm": subj.get("paradigm"),
        }
        for condition, channel, component, metric, value in subj["metrics"]:
            col_name = f"{component}_{metric}_{condition}"
            row[col_name] = value
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(output_path, index=False)


# ── Helpers ──────────────────────────────────────────────────────────────────

def _parse_grouped_age(age_str):
    """Parse grouped age strings like '18 to 22' into midpoint floats."""
    import re
    # Match "X to Y" pattern
    m = re.match(r"(\d+)\s*to\s*(\d+)", str(age_str))
    if m:
        return (int(m.group(1)) + int(m.group(2))) / 2.0
    # Try direct numeric
    try:
        return float(age_str)
    except (ValueError, TypeError):
        return None


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Build normative ERP distributions from analyze_erp.py output",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--input", "-i", action="append", required=True,
                        help="Path to subjects/ directory from analyze_erp.py "
                             "(can specify multiple times)")
    parser.add_argument("--paradigm", action="append", default=None,
                        help="Paradigm name for each --input (same order). "
                             "Auto-detected from task_name if not specified.")
    parser.add_argument("--participants", action="append", default=None,
                        help="Path to participants.tsv for each --input "
                             "(for age/sex). Auto-discovered if not specified.")
    parser.add_argument("--output", "-o", type=Path,
                        default=Path("./norms_output"),
                        help="Output directory")
    parser.add_argument("--age-bins", nargs="+", type=int,
                        default=DEFAULT_AGE_BINS,
                        help="Age bin edges (default: 18 25 35 45 55 65 80)")
    parser.add_argument("--control-group", type=str, default=None,
                        help="Only include subjects from this group value "
                             "(e.g., '0' for controls in TBI dataset)")
    parser.add_argument("--min-cell-n", type=int, default=3,
                        help="Minimum subjects per cell (default: 3)")
    parser.add_argument("--license", action="append", default=None,
                        help="License for each --input (same order). "
                             "Auto-detected from dataset registry if not set. "
                             "E.g., CC0, CC-BY-SA-4.0, DUA-HBN")
    parser.add_argument("--cc0-only", action="store_true",
                        help="Only include CC0-licensed data in output")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # Try to import dataset registry for license auto-detection
    try:
        from open_normative_erp.datasets.registry import get_license
    except ImportError:
        def get_license(name):
            return "CC0"

    # Resolve paradigm names
    paradigms = args.paradigm or [None] * len(args.input)
    if len(paradigms) < len(args.input):
        paradigms.extend([None] * (len(args.input) - len(paradigms)))

    # Resolve licenses
    licenses = args.license or [None] * len(args.input)
    if len(licenses) < len(args.input):
        licenses.extend([None] * (len(args.input) - len(licenses)))

    participants_paths = args.participants or [None] * len(args.input)
    if len(participants_paths) < len(args.input):
        participants_paths.extend([None] * (len(args.input) - len(participants_paths)))

    # Load all subjects across all input directories
    all_subjects = []
    total_loaded = 0
    total_skipped = 0

    for input_dir_str, paradigm, license_override, participants_path in zip(
        args.input, paradigms, licenses, participants_paths
    ):
        input_dir = Path(input_dir_str)
        if not input_dir.exists():
            logger.error("Input directory not found: %s", input_dir)
            continue

        # Try to find participants.tsv
        demo_df = pd.DataFrame()
        if participants_path:
            demo_df = pd.read_csv(participants_path, sep="\t")
        else:
            # Walk up from subjects/ to find participants.tsv
            for parent in [input_dir.parent, input_dir.parent.parent]:
                for name in ["participants.tsv"]:
                    p = parent / name
                    if p.exists():
                        demo_df = pd.read_csv(p, sep="\t")
                        break
                if not demo_df.empty:
                    break
            # Also check if there's a data_dir in run_config.json
            if demo_df.empty:
                config_path = input_dir.parent / "run_config.json"
                if config_path.exists():
                    config = json.loads(config_path.read_text())
                    data_dir = Path(config.get("data_dir", ""))
                    p = data_dir / "participants.tsv"
                    if p.exists():
                        demo_df = pd.read_csv(p, sep="\t")

        # Normalize demographic columns
        if not demo_df.empty:
            # Normalize group column
            for col in ["Group", "group", "diagnosis"]:
                if col in demo_df.columns and col != "group":
                    demo_df.rename(columns={col: "group"}, inplace=True)
                    break
            logger.info("  Demographics: %d subjects, columns: %s",
                        len(demo_df), list(demo_df.columns)[:10])

        # Load subject JSONs
        json_files = sorted(input_dir.glob("*.json"))
        logger.info("Loading %d subjects from %s", len(json_files), input_dir)

        for jf in json_files:
            try:
                data = json.loads(jf.read_text())
            except Exception:
                total_skipped += 1
                continue

            if not data.get("success"):
                total_skipped += 1
                continue

            subject_id = data.get("subject_id")

            # Get demographics
            age = None
            sex = None
            group = None
            if not demo_df.empty and "participant_id" in demo_df.columns:
                match = demo_df[demo_df["participant_id"] == subject_id]
                if not match.empty:
                    row = match.iloc[0]
                    age = row.get("age")
                    # Also check Age_Grouped (Isbell uses "18 to 22" format)
                    if age is None or (isinstance(age, float) and np.isnan(age)):
                        age_grouped = row.get("Age_Grouped")
                        if age_grouped and isinstance(age_grouped, str):
                            age = _parse_grouped_age(age_grouped)
                    sex = row.get("sex") or row.get("Gender")
                    group = row.get("group")

            # Filter by control group if specified
            # Only applies to datasets that HAVE a group column —
            # datasets without groups (healthy norms) pass through
            if args.control_group is not None and group is not None:
                if str(group) != str(args.control_group):
                    total_skipped += 1
                    continue

            # Determine paradigm
            subj_paradigm = paradigm
            if subj_paradigm is None:
                task = data.get("task_name", "unknown")
                # Normalize task names to paradigm categories
                task_lower = task.lower()
                if "oddball" in task_lower or "threestim" in task_lower or "3aob" in task_lower:
                    subj_paradigm = "oddball"
                elif "msit" in task_lower:
                    subj_paradigm = "msit"
                elif "gonogo" in task_lower or "go_nogo" in task_lower:
                    subj_paradigm = "gonogo"
                elif "flanker" in task_lower:
                    subj_paradigm = "flanker"
                elif "stroop" in task_lower:
                    subj_paradigm = "stroop"
                else:
                    subj_paradigm = task

            dataset_name = data.get("dataset", input_dir.parent.name)

            # Resolve license: CLI override > registry lookup > default CC0
            if license_override:
                subj_license = license_override
            else:
                subj_license = get_license(dataset_name)

            # Skip non-CC0 data if --cc0-only
            if args.cc0_only and subj_license != "CC0":
                total_skipped += 1
                continue

            # Extract structured metrics
            metrics = extract_metrics_from_subject(data, subj_paradigm, dataset_name)

            if not metrics:
                total_skipped += 1
                continue

            all_subjects.append({
                "subject_id": subject_id,
                "age": age,
                "sex": sex,
                "dataset": dataset_name,
                "license": subj_license,
                "paradigm": subj_paradigm,
                "metrics": metrics,
            })
            total_loaded += 1

    logger.info("\nLoaded %d subjects, skipped %d", total_loaded, total_skipped)

    # License summary
    license_counts = {}
    for s in all_subjects:
        lic = s.get("license", "CC0")
        license_counts[lic] = license_counts.get(lic, 0) + 1
    logger.info("Licenses: %s", license_counts)

    if not all_subjects:
        logger.error("No subjects loaded. Cannot build norms.")
        sys.exit(1)

    # Report age coverage
    ages = [s["age"] for s in all_subjects if s["age"] is not None]
    if ages:
        logger.info("Age range: %.0f - %.0f (mean=%.1f, N with age=%d/%d)",
                    min(ages), max(ages), np.mean(ages),
                    len(ages), len(all_subjects))
        # Show bin coverage
        for i in range(len(args.age_bins) - 1):
            low, high = args.age_bins[i], args.age_bins[i + 1]
            n_in_bin = sum(1 for a in ages if low <= a < high)
            logger.info("  %s: %d subjects", bin_label(low, high), n_in_bin)
    else:
        logger.warning("No age data available — norms will use 'unknown' bin")

    # Group by paradigm and build norms
    paradigms_found = set(s["paradigm"] for s in all_subjects)
    logger.info("Paradigms: %s", sorted(paradigms_found))

    all_cells = []
    for paradigm in sorted(paradigms_found):
        subjs = [s for s in all_subjects if s["paradigm"] == paradigm]
        logger.info("\nBuilding norms for '%s' (N=%d)...", paradigm, len(subjs))

        cells = build_normative(subjs, args.age_bins, paradigm)

        # Filter by minimum N
        before = len(cells)
        cells = [c for c in cells if c.n >= args.min_cell_n]
        logger.info("  %d cells (%d dropped for n < %d)",
                    len(cells), before - len(cells), args.min_cell_n)

        all_cells.extend(cells)

    logger.info("\nTotal norm cells: %d", len(all_cells))

    # Write outputs
    write_norms_json(all_cells, args.output / "norms.json")
    write_norms_csv(all_cells, args.output / "norms.csv")
    write_subjects_csv(all_subjects, args.output / "subjects_flat.csv")

    # Write summary report
    _write_summary(args.output, all_cells, all_subjects, args.age_bins)

    logger.info("\nOutput written to %s", args.output)
    logger.info("  norms.json — full normative database (%d cells)", len(all_cells))
    logger.info("  norms.csv  — flat CSV for analysis")
    logger.info("  subjects_flat.csv — per-subject metrics")
    logger.info("  summary.md — human-readable summary")


def _write_summary(output_dir, cells, subjects, age_bins):
    """Write markdown summary of the normative database."""
    lines = [
        "# Normative ERP Database Summary",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Total subjects:** {len(subjects)}",
        f"**Total norm cells:** {len(cells)}",
        f"**Age bins:** {age_bins}",
        "",
    ]

    # License breakdown
    license_counts = {}
    for s in subjects:
        lic = s.get("license", "CC0")
        license_counts[lic] = license_counts.get(lic, 0) + 1
    lines += ["## Licenses", "",
              "| License | Subjects | Note |", "|---------|----------|------|"]
    for lic, n in sorted(license_counts.items()):
        note = ""
        if lic == "CC0":
            note = "No restrictions"
        elif "SA" in lic:
            note = "ShareAlike — derived works must use same license"
        elif "DUA" in lic:
            note = "Data Use Agreement required"
        elif "BY" in lic:
            note = "Attribution required"
        lines.append(f"| {lic} | {n} | {note} |")
    lines.append("")

    # Cell license breakdown
    cell_licenses = {}
    for c in cells:
        cell_licenses[c.license] = cell_licenses.get(c.license, 0) + 1
    if cell_licenses:
        lines += ["### Cell License Distribution", ""]
        for lic, n in sorted(cell_licenses.items()):
            lines.append(f"- **{lic}:** {n} cells")
        lines.append("")

    # Dataset breakdown
    datasets = {}
    dataset_licenses = {}
    for s in subjects:
        ds = s.get("dataset", "unknown")
        datasets[ds] = datasets.get(ds, 0) + 1
        dataset_licenses[ds] = s.get("license", "CC0")
    lines += ["## Datasets", "",
              "| Dataset | N | License |", "|---------|---|---------|"]
    for ds, n in sorted(datasets.items()):
        lines.append(f"| {ds} | {n} | {dataset_licenses.get(ds, '?')} |")
    lines.append("")

    # Paradigm breakdown
    paradigms = {}
    for s in subjects:
        p = s.get("paradigm", "unknown")
        paradigms[p] = paradigms.get(p, 0) + 1
    lines += ["## Paradigms", "", "| Paradigm | N |", "|----------|---|"]
    for p, n in sorted(paradigms.items()):
        lines.append(f"| {p} | {n} |")
    lines.append("")

    # Component/metric coverage
    components = set()
    for c in cells:
        components.add((c.component, c.metric))
    lines += ["## Metrics Available", "",
              "| Component | Metric | N cells |", "|-----------|--------|---------|"]
    comp_counts = {}
    for c in cells:
        key = (c.component, c.metric)
        comp_counts[key] = comp_counts.get(key, 0) + 1
    for (comp, met), n in sorted(comp_counts.items()):
        lines.append(f"| {comp} | {met} | {n} |")
    lines.append("")

    # Age bin coverage
    bin_counts = {}
    for c in cells:
        bin_counts[c.age_bin] = bin_counts.get(c.age_bin, 0) + 1
    if bin_counts:
        lines += ["## Age Bin Coverage", "",
                  "| Age Bin | N cells |", "|---------|---------|"]
        for b, n in sorted(bin_counts.items()):
            lines.append(f"| {b} | {n} |")
        lines.append("")

    (output_dir / "summary.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
