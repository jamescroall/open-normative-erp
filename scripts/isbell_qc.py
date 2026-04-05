#!/usr/bin/env python3
"""QC sweep for Isbell ERP data (ds006018) — run before the normative pipeline.

Loads each subject's raw EEG files and checks basic integrity, channel
quality, signal quality, event markers, and epoch quality. Produces
per-subject JSON files, a summary markdown report, and ready/excluded
subject lists.

Isbell-specific checks:
- ERP CORE protocol: auditory and visual 3-stimulus oddball
- 60 Hz line noise (US recording)
- 127 subjects, ages 18-30
- Stimulus breakdown: target (10%), standard (80%), non-target (10%)

Usage:
    # Quick test with 5 subjects
    python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output --max-subjects 5

    # Full QC sweep, 4 parallel workers
    python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output -j 4

    # Resume an interrupted run
    python scripts/isbell_qc.py ~/Data/ERP/isbell/ -o ./isbell_qc_output
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import mne
import numpy as np

logger = logging.getLogger("isbell_qc")

# ── Constants ────────────────────────────────────────────────────────────────

LINE_NOISE_FREQ = 60.0        # Hz — US recording
LINE_NOISE_SD = 3.0
FLAT_VAR_THRESHOLD = 0.1      # µV²
RAIL_AMP_THRESHOLD = 500.0    # µV
RAIL_FRACTION = 0.10
ARTIFACT_AMP = 200.0          # µV
ARTIFACT_CHAN_FRAC = 0.50
DC_OFFSET_THRESHOLD = 40.0    # µV
MIN_DURATION_S = 60.0
MAX_DURATION_S = 3600.0

EPOCH_TMIN = -0.2
EPOCH_TMAX = 0.8
EPOCH_REJECT_UV = 100.0
MIN_EPOCHS_PER_CONDITION = 20

# Expected stimulus ratio: standard ~80%, target ~10%, non-target ~10%
EXPECTED_STANDARD_RATIO = 0.80
EXPECTED_TARGET_RATIO = 0.10
RATIO_TOLERANCE = 0.10  # Allow 10% deviation


class _NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, (np.bool_, np.integer)):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super().default(obj)


# ── Check functions ──────────────────────────────────────────────────────────

def check_integrity(raw):
    """Basic integrity: sampling rate, channel count, duration."""
    sfreq = raw.info["sfreq"]
    n_ch = len(raw.ch_names)
    duration = raw.times[-1]
    return {
        "sfreq": sfreq,
        "n_channels": n_ch,
        "duration_s": round(duration, 1),
        "duration_ok": MIN_DURATION_S <= duration <= MAX_DURATION_S,
    }


def check_channels(raw):
    """Channel-level checks."""
    data = raw.get_data() * 1e6

    var = np.var(data, axis=1)
    flat = [raw.ch_names[i] for i in range(len(raw.ch_names)) if var[i] < FLAT_VAR_THRESHOLD]

    railed_frac = np.mean(np.abs(data) > RAIL_AMP_THRESHOLD, axis=1)
    railed = [raw.ch_names[i] for i in range(len(raw.ch_names)) if railed_frac[i] > RAIL_FRACTION]

    line_noise = []
    try:
        psds, freqs = mne.time_frequency.psd_array_welch(
            data / 1e6, sfreq=raw.info["sfreq"],
            fmin=LINE_NOISE_FREQ - 1, fmax=LINE_NOISE_FREQ + 1,
            n_fft=int(raw.info["sfreq"] * 2), verbose=False,
        )
        idx = np.argmin(np.abs(freqs - LINE_NOISE_FREQ))
        noise_power = psds[:, idx]
        if len(noise_power) > 1 and np.std(noise_power) > 0:
            z = (noise_power - np.mean(noise_power)) / np.std(noise_power)
            line_noise = [raw.ch_names[i] for i in range(len(z)) if z[i] > LINE_NOISE_SD]
    except Exception:
        pass

    dc = np.mean(data, axis=1)
    dc_channels = [raw.ch_names[i] for i in range(len(raw.ch_names)) if abs(dc[i]) > DC_OFFSET_THRESHOLD]

    return {
        "flat_channels": flat,
        "railed_channels": railed,
        "line_noise_channels": line_noise,
        "dc_offset_channels": dc_channels,
    }


def check_signal_quality(raw):
    """Signal-level checks."""
    data = raw.get_data() * 1e6
    n_ch, n_samples = data.shape
    sfreq = raw.info["sfreq"]

    window = int(sfreq)
    n_windows = n_samples // window
    artifact_count = 0
    for w in range(n_windows):
        segment = data[:, w * window : (w + 1) * window]
        max_per_ch = np.max(np.abs(segment), axis=1)
        if np.mean(max_per_ch > ARTIFACT_AMP) > ARTIFACT_CHAN_FRAC:
            artifact_count += 1
    artifact_pct = round(100.0 * artifact_count / max(n_windows, 1), 1)

    return {
        "amplitude_mean_uv": round(float(np.mean(np.abs(data))), 1),
        "amplitude_std_uv": round(float(np.std(data)), 1),
        "amplitude_max_uv": round(float(np.max(np.abs(data))), 1),
        "artifact_pct": artifact_pct,
    }


def check_events_and_ratios(raw, task_name):
    """Check event markers and stimulus ratios."""
    result = {
        "task": task_name,
        "total_events": 0,
        "event_types": {},
        "ratio_ok": False,
        "events_ok": False,
    }

    try:
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        result["total_events"] = len(events)
        result["event_types"] = {name: int(np.sum(events[:, 2] == eid)) for name, eid in event_id.items()}
        result["events_ok"] = len(events) >= MIN_EPOCHS_PER_CONDITION

        # Check stimulus ratios if we can identify conditions
        total = len(events)
        if total > 0:
            ratios = {name: count / total for name, count in result["event_types"].items()}
            result["ratios"] = {name: round(r, 3) for name, r in ratios.items()}
            # Simple check: no single event type should be >95% (all one type = broken markers)
            max_ratio = max(ratios.values()) if ratios else 0
            result["ratio_ok"] = max_ratio < 0.95

    except Exception as e:
        result["error"] = str(e)

    return result


def check_epoch_quality(raw, task_name):
    """Trial-level QC."""
    result = {
        "task": task_name,
        "total_epochs": 0,
        "rejected_epochs": 0,
        "rejection_rate_pct": 0.0,
        "usable_epochs": 0,
        "epoch_quality_ok": False,
    }

    try:
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        if len(events) < MIN_EPOCHS_PER_CONDITION:
            result["error"] = f"Only {len(events)} events"
            return result

        epochs = mne.Epochs(
            raw, events, event_id=event_id,
            tmin=EPOCH_TMIN, tmax=EPOCH_TMAX,
            baseline=(EPOCH_TMIN, 0),
            reject={"eeg": EPOCH_REJECT_UV * 1e-6},
            preload=True, verbose=False,
        )

        result["total_epochs"] = len(events)
        result["usable_epochs"] = len(epochs)
        result["rejected_epochs"] = len(events) - len(epochs)
        if len(events) > 0:
            result["rejection_rate_pct"] = round(
                100.0 * result["rejected_epochs"] / len(events), 1
            )
        result["epoch_quality_ok"] = result["usable_epochs"] >= MIN_EPOCHS_PER_CONDITION

        per_condition = {}
        for cond_name in epochs.event_id:
            per_condition[cond_name] = len(epochs[cond_name])
        result["per_condition"] = per_condition

    except Exception as e:
        result["error"] = str(e)

    return result


def check_bids_compliance(subject_dir, task_name):
    """Check for required BIDS sidecar files."""
    eeg_dir = subject_dir / "eeg"
    if not eeg_dir.exists():
        return {"bids_ok": False, "missing": ["eeg/ directory"]}

    missing = []
    for suffix in ["events.tsv", "channels.tsv", "eeg.json"]:
        if not list(eeg_dir.glob(f"*task-{task_name}*{suffix}")):
            missing.append(f"*task-{task_name}*{suffix}")

    return {"bids_ok": len(missing) == 0, "missing": missing}


def check_demographics(data_dir, subject_id):
    """Check if demographics (age, sex) are available for this subject."""
    participants = data_dir / "participants.tsv"
    if not participants.exists():
        return {"demographics_ok": False, "error": "participants.tsv not found"}

    try:
        import pandas as pd
        df = pd.read_csv(participants, sep="\t")
        row = df[df["participant_id"] == subject_id]
        if row.empty:
            return {"demographics_ok": False, "error": f"{subject_id} not in participants.tsv"}

        age = row.iloc[0].get("age", None)
        sex = row.iloc[0].get("sex", None)
        return {
            "demographics_ok": age is not None,
            "age": float(age) if age is not None else None,
            "sex": str(sex) if sex is not None else None,
        }
    except Exception as e:
        return {"demographics_ok": False, "error": str(e)}


# ── Verdict ──────────────────────────────────────────────────────────────────

def compute_verdict(integrity, channels, signal, events_list, epochs_list, bids_list):
    """Combine all checks into verdict."""
    exclude_reasons = []

    if integrity["n_channels"] < 10:
        exclude_reasons.append(f"only {integrity['n_channels']} channels")
    if integrity["duration_s"] < 30:
        exclude_reasons.append(f"duration={integrity['duration_s']}s (<30s)")
    if signal["artifact_pct"] > 50:
        exclude_reasons.append(f"artifact={signal['artifact_pct']}% (>50%)")
    for ev in events_list:
        if ev.get("total_events", 0) == 0 and "error" not in ev:
            exclude_reasons.append(f"no events for {ev['task']}")

    if exclude_reasons:
        return "exclude", exclude_reasons

    review_reasons = []
    if len(channels["flat_channels"]) > 5:
        review_reasons.append(f"{len(channels['flat_channels'])} flat channels")
    if len(channels["railed_channels"]) > 5:
        review_reasons.append(f"{len(channels['railed_channels'])} railed channels")
    if signal["artifact_pct"] > 20:
        review_reasons.append(f"artifact={signal['artifact_pct']}%")

    for ep in epochs_list:
        if ep.get("rejection_rate_pct", 0) > 40:
            review_reasons.append(f"{ep['task']}: {ep['rejection_rate_pct']}% rejected")
        if not ep.get("epoch_quality_ok", False):
            review_reasons.append(f"{ep['task']}: {ep.get('usable_epochs', 0)} usable epochs")

    for ev in events_list:
        if not ev.get("ratio_ok", True):
            review_reasons.append(f"{ev['task']}: stimulus ratios abnormal")

    for bids in bids_list:
        if not bids.get("bids_ok", False):
            for m in bids.get("missing", []):
                review_reasons.append(f"missing: {m}")

    if review_reasons:
        return "review", review_reasons

    return "ready", []


# ── Per-subject runner ───────────────────────────────────────────────────────

def qc_one_subject(subject_id, subject_dir, data_dir):
    """Run all QC checks on a single subject."""
    result = {
        "subject_id": subject_id,
        "subject_dir": str(subject_dir),
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }

    eeg_dir = subject_dir / "eeg"
    if not eeg_dir.exists():
        result.update({
            "verdict": "exclude", "reasons": ["no eeg/ directory"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [], "demographics": {},
        })
        return result

    # Find EEG files — try common formats
    eeg_files = (
        sorted(eeg_dir.glob("*.vhdr"))
        or sorted(eeg_dir.glob("*.set"))
        or sorted(eeg_dir.glob("*.edf"))
        or sorted(eeg_dir.glob("*.bdf"))
    )

    if not eeg_files:
        result.update({
            "verdict": "exclude", "reasons": ["no EEG files found"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [], "demographics": {},
        })
        return result

    # Load first file for signal checks
    try:
        raw = mne.io.read_raw(str(eeg_files[0]), preload=True, verbose=False)
        raw.pick("eeg")
    except Exception as e:
        result.update({
            "verdict": "exclude", "reasons": [f"load error: {e}"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [], "demographics": {},
        })
        return result

    integrity = check_integrity(raw)
    channels = check_channels(raw)
    signal = check_signal_quality(raw)
    demographics = check_demographics(data_dir, subject_id)

    # Discover tasks from filenames
    task_names = set()
    for f in eeg_files:
        parts = f.stem.split("_")
        for p in parts:
            if p.startswith("task-"):
                task_names.add(p.replace("task-", ""))

    if not task_names:
        task_names = {"unknown"}

    events_list = []
    epochs_list = []
    bids_list = []

    for task_name in sorted(task_names):
        task_files = sorted(eeg_dir.glob(f"*task-{task_name}*"))
        eeg_task_files = [f for f in task_files if f.suffix in (".vhdr", ".set", ".edf", ".bdf")]

        bids_list.append(check_bids_compliance(subject_dir, task_name))

        if eeg_task_files:
            try:
                task_raw = mne.io.read_raw(str(eeg_task_files[0]), preload=True, verbose=False)
                task_raw.pick("eeg")
                events_list.append(check_events_and_ratios(task_raw, task_name))
                epochs_list.append(check_epoch_quality(task_raw, task_name))
            except Exception as e:
                events_list.append({"task": task_name, "error": str(e), "events_ok": False})
                epochs_list.append({"task": task_name, "error": str(e), "epoch_quality_ok": False})
        else:
            events_list.append({"task": task_name, "total_events": 0, "events_ok": False})
            epochs_list.append({"task": task_name, "usable_epochs": 0, "epoch_quality_ok": False})

    verdict, reasons = compute_verdict(integrity, channels, signal, events_list, epochs_list, bids_list)

    result.update({
        "verdict": verdict, "reasons": reasons,
        "integrity": integrity, "channels": channels, "signal_quality": signal,
        "events": events_list, "epochs": epochs_list, "bids": bids_list,
        "demographics": demographics,
    })
    return result


# ── Discovery / Resume / Summary / CLI ───────────────────────────────────────

def discover_subjects(data_dir):
    return [(d.name, d) for d in sorted(data_dir.glob("sub-*")) if d.is_dir()]


def load_existing(output_dir):
    results_dir = output_dir / "subjects"
    existing = {}
    if not results_dir.exists():
        return existing
    for f in results_dir.glob("*.json"):
        try:
            data = json.loads(f.read_text())
            existing[data["subject_id"]] = data
        except Exception:
            pass
    return existing


def generate_summary(output_dir, results):
    ready = [r for r in results if r["verdict"] == "ready"]
    review = [r for r in results if r["verdict"] == "review"]
    exclude = [r for r in results if r["verdict"] == "exclude"]

    reason_counts = {}
    for r in results:
        for reason in r.get("reasons", []):
            key = reason.split("=")[0].split(":")[0].strip()
            reason_counts[key] = reason_counts.get(key, 0) + 1

    lines = [
        "# Isbell (ds006018) ERP QC Report",
        "",
        f"**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"**Total subjects:** {len(results)}",
        "",
        "## Summary",
        "",
        "| Verdict | Count |",
        "|---------|-------|",
        f"| Ready   | {len(ready)} |",
        f"| Review  | {len(review)} |",
        f"| Exclude | {len(exclude)} |",
        "",
    ]

    if reason_counts:
        lines += ["## Issue Frequency", "", "| Issue | Count |", "|-------|-------|"]
        for reason, count in sorted(reason_counts.items(), key=lambda x: -x[1]):
            lines.append(f"| {reason} | {count} |")
        lines.append("")

    # Demographics summary
    ages = [r["demographics"]["age"] for r in results
            if r.get("demographics", {}).get("age") is not None]
    if ages:
        lines += [
            "## Demographics",
            f"- Ages: {min(ages):.0f}-{max(ages):.0f} (mean {np.mean(ages):.1f})",
            f"- With demographics: {len(ages)}/{len(results)}",
            "",
        ]

    if exclude:
        lines += ["## Excluded Subjects", "", "| Subject | Reasons |", "|---------|---------|"]
        for r in sorted(exclude, key=lambda x: x["subject_id"]):
            lines.append(f"| {r['subject_id']} | {'; '.join(r.get('reasons', []))} |")
        lines.append("")

    (output_dir / "summary.md").write_text("\n".join(lines))
    (output_dir / "ready.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(ready, key=lambda x: x["subject_id"])) + "\n"
    )
    (output_dir / "excluded.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(exclude, key=lambda x: x["subject_id"])) + "\n"
    )


def main():
    parser = argparse.ArgumentParser(
        description="QC sweep for Isbell ERP data (ds006018)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("data_dir", type=Path, help="Path to Isbell data root")
    parser.add_argument("--output", "-o", type=Path, default=Path("./isbell_qc_output"))
    parser.add_argument("--max-subjects", type=int, default=0, help="Limit (0=all)")
    parser.add_argument("--jobs", "-j", type=int, default=1, help="Parallel workers")
    args = parser.parse_args()

    subjects_dir = args.output / "subjects"
    subjects_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    all_subjects = discover_subjects(args.data_dir)
    logger.info("Found %d subjects in %s", len(all_subjects), args.data_dir)

    existing = load_existing(args.output)
    if existing:
        logger.info("Resuming: %d already completed", len(existing))

    todo = [(sid, d) for sid, d in all_subjects if sid not in existing]
    if args.max_subjects > 0:
        todo = todo[: args.max_subjects]
    logger.info("Will QC %d subjects (%d jobs)", len(todo), args.jobs)

    new_results = []
    start = time.time()

    if args.jobs <= 1:
        for i, (sid, sdir) in enumerate(todo):
            logger.info("[%d/%d] %s", i + 1, len(todo), sid)
            result = qc_one_subject(sid, sdir, args.data_dir)
            (subjects_dir / f"{sid}.json").write_text(
                json.dumps(result, indent=2, cls=_NumpyEncoder)
            )
            new_results.append(result)
            logger.info("  → %s", result["verdict"])
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {
                pool.submit(qc_one_subject, sid, sdir, args.data_dir): sid
                for sid, sdir in todo
            }
            for i, future in enumerate(as_completed(futures)):
                sid = futures[future]
                try:
                    result = future.result()
                except Exception as e:
                    result = {
                        "subject_id": sid, "verdict": "exclude",
                        "reasons": [f"worker error: {e}"],
                        "integrity": {}, "channels": {}, "signal_quality": {},
                        "events": [], "epochs": [], "bids": [], "demographics": {},
                        "timestamp": datetime.now(timezone.utc).isoformat(),
                    }
                (subjects_dir / f"{sid}.json").write_text(
                    json.dumps(result, indent=2, cls=_NumpyEncoder)
                )
                new_results.append(result)
                logger.info("[%d/%d] %s → %s", i + 1, len(todo), sid, result["verdict"])

    elapsed = time.time() - start
    logger.info("\nQC complete: %d subjects in %.1f min", len(todo), elapsed / 60)

    all_results = list(existing.values()) + new_results
    generate_summary(args.output, all_results)

    ready = sum(1 for r in all_results if r["verdict"] == "ready")
    review = sum(1 for r in all_results if r["verdict"] == "review")
    exclude = sum(1 for r in all_results if r["verdict"] == "exclude")
    logger.info("Results: %d ready, %d review, %d exclude", ready, review, exclude)


if __name__ == "__main__":
    main()
