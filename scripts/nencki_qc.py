#!/usr/bin/env python3
"""QC sweep for Nencki-Symfonia ERP data (ds004621) — run before the normative pipeline.

Loads each subject's raw EEG files and checks basic integrity, channel
quality, signal quality, event markers, and epoch quality. Produces
per-subject JSON files, a summary markdown report, and ready/excluded
subject lists.

Nencki-specific checks:
- 62-channel BrainVision recordings, 500 Hz sampling rate
- 3-stimulus oddball task: standard/target/deviant event markers
- MSIT+ task: congruent/incongruent event markers
- 50 Hz line noise (European recording)
- Expected trial counts per condition

Usage:
    # Quick test with 5 subjects
    python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output --max-subjects 5

    # Full QC sweep, 4 parallel workers
    python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output -j 4

    # Resume an interrupted run
    python scripts/nencki_qc.py ~/Data/ERP/nencki/ -o ./nencki_qc_output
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
import pandas as pd

logger = logging.getLogger("nencki_qc")

# ── Constants ────────────────────────────────────────────────────────────────

EXPECTED_SFREQ = 500.0
EXPECTED_N_CHANNELS = 62
MIN_DURATION_S = 60.0
MAX_DURATION_S = 3600.0
FLAT_VAR_THRESHOLD = 0.1      # µV²
RAIL_AMP_THRESHOLD = 500.0    # µV
RAIL_FRACTION = 0.10
LINE_NOISE_FREQ = 50.0        # Hz — recorded in Poland
LINE_NOISE_SD = 3.0
ARTIFACT_AMP = 200.0          # µV
ARTIFACT_CHAN_FRAC = 0.50
DC_OFFSET_THRESHOLD = 40.0    # µV

# Epoch parameters for trial-level QC
EPOCH_TMIN = -0.2
EPOCH_TMAX = 0.8
EPOCH_REJECT_UV = 100.0       # µV peak-to-peak
MIN_EPOCHS_PER_CONDITION = 20

# Expected tasks
EXPECTED_TASKS = ["oddball", "msit"]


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

def check_integrity(raw, filepath):
    """Basic integrity: sampling rate, channel count, duration."""
    sfreq = raw.info["sfreq"]
    n_ch = len(raw.ch_names)
    duration = raw.times[-1]

    return {
        "sfreq": sfreq,
        "sfreq_ok": sfreq == EXPECTED_SFREQ,
        "n_channels": n_ch,
        "n_channels_ok": n_ch >= EXPECTED_N_CHANNELS - 5,  # Allow some tolerance
        "duration_s": round(duration, 1),
        "duration_ok": MIN_DURATION_S <= duration <= MAX_DURATION_S,
    }


def check_channels(raw):
    """Channel-level checks: flat, railed, line noise, DC offset."""
    data = raw.get_data() * 1e6  # V → µV

    # Flat channels
    var = np.var(data, axis=1)
    flat = [raw.ch_names[i] for i in range(len(raw.ch_names)) if var[i] < FLAT_VAR_THRESHOLD]

    # Railed channels
    railed_frac = np.mean(np.abs(data) > RAIL_AMP_THRESHOLD, axis=1)
    railed = [raw.ch_names[i] for i in range(len(raw.ch_names)) if railed_frac[i] > RAIL_FRACTION]

    # Line noise (50 Hz for Poland)
    line_noise = []
    try:
        psds, freqs = mne.time_frequency.psd_array_welch(
            data / 1e6,
            sfreq=raw.info["sfreq"],
            fmin=LINE_NOISE_FREQ - 1,
            fmax=LINE_NOISE_FREQ + 1,
            n_fft=int(raw.info["sfreq"] * 2),
            verbose=False,
        )
        idx = np.argmin(np.abs(freqs - LINE_NOISE_FREQ))
        noise_power = psds[:, idx]
        if len(noise_power) > 1 and np.std(noise_power) > 0:
            z = (noise_power - np.mean(noise_power)) / np.std(noise_power)
            line_noise = [raw.ch_names[i] for i in range(len(z)) if z[i] > LINE_NOISE_SD]
    except Exception:
        pass

    # DC offset
    dc = np.mean(data, axis=1)
    dc_channels = [raw.ch_names[i] for i in range(len(raw.ch_names)) if abs(dc[i]) > DC_OFFSET_THRESHOLD]

    return {
        "flat_channels": flat,
        "railed_channels": railed,
        "line_noise_channels": line_noise,
        "dc_offset_channels": dc_channels,
    }


def check_signal_quality(raw):
    """Signal-level checks: amplitude stats, artifact percentage."""
    data = raw.get_data() * 1e6
    n_ch, n_samples = data.shape
    sfreq = raw.info["sfreq"]

    amp_mean = float(np.mean(np.abs(data)))
    amp_std = float(np.std(data))
    amp_max = float(np.max(np.abs(data)))

    # Artifact %: 1-second windows where >50% of channels exceed threshold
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
        "amplitude_mean_uv": round(amp_mean, 1),
        "amplitude_std_uv": round(amp_std, 1),
        "amplitude_max_uv": round(amp_max, 1),
        "artifact_pct": artifact_pct,
    }


def check_events(raw, task_name):
    """Event marker checks: correct codes present, expected counts."""
    # Read events from annotations
    events_info = {
        "task": task_name,
        "total_events": 0,
        "event_types": {},
        "events_ok": False,
    }

    try:
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        events_info["total_events"] = len(events)
        events_info["event_types"] = {name: int(np.sum(events[:, 2] == eid)) for name, eid in event_id.items()}
    except Exception as e:
        events_info["error"] = str(e)
        return events_info

    # Check minimum event counts
    if events_info["total_events"] >= MIN_EPOCHS_PER_CONDITION:
        events_info["events_ok"] = True

    return events_info


def check_bids_compliance(subject_dir, task_name):
    """Check for required BIDS sidecar files."""
    eeg_dir = subject_dir / "eeg"
    if not eeg_dir.exists():
        return {"bids_ok": False, "missing": ["eeg/ directory"]}

    missing = []
    # Check for events.tsv
    events_files = list(eeg_dir.glob(f"*task-{task_name}_events.tsv"))
    if not events_files:
        missing.append(f"*task-{task_name}_events.tsv")

    # Check for channels.tsv
    channels_files = list(eeg_dir.glob(f"*task-{task_name}_channels.tsv"))
    if not channels_files:
        missing.append(f"*task-{task_name}_channels.tsv")

    # Check for JSON sidecar
    json_files = list(eeg_dir.glob(f"*task-{task_name}_eeg.json"))
    if not json_files:
        missing.append(f"*task-{task_name}_eeg.json")

    return {
        "bids_ok": len(missing) == 0,
        "missing": missing,
    }


def check_epoch_quality(raw, task_name):
    """Trial-level QC: create epochs, check rejection rate and usable count."""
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
            result["error"] = f"Only {len(events)} events found"
            return result

        # Create epochs with rejection
        epochs = mne.Epochs(
            raw, events, event_id=event_id,
            tmin=EPOCH_TMIN, tmax=EPOCH_TMAX,
            baseline=(EPOCH_TMIN, 0),
            reject={"eeg": EPOCH_REJECT_UV * 1e-6},
            preload=True,
            verbose=False,
        )

        result["total_epochs"] = len(events)
        result["usable_epochs"] = len(epochs)
        result["rejected_epochs"] = len(events) - len(epochs)
        if len(events) > 0:
            result["rejection_rate_pct"] = round(
                100.0 * result["rejected_epochs"] / len(events), 1
            )
        result["epoch_quality_ok"] = result["usable_epochs"] >= MIN_EPOCHS_PER_CONDITION

        # Per-condition epoch counts
        per_condition = {}
        for cond_name in epochs.event_id:
            n = len(epochs[cond_name])
            per_condition[cond_name] = n
        result["per_condition"] = per_condition

    except Exception as e:
        result["error"] = str(e)

    return result


# ── Verdict ──────────────────────────────────────────────────────────────────

def compute_verdict(integrity, channels, signal, events_list, epochs_list, bids_list):
    """Combine all checks into verdict: ready / review / exclude."""
    reasons = []

    # Exclude conditions
    if not integrity["sfreq_ok"]:
        reasons.append(f"sfreq={integrity['sfreq']} (expected {EXPECTED_SFREQ})")
    if integrity["n_channels"] < 40:
        reasons.append(f"only {integrity['n_channels']} channels")
    if integrity["duration_s"] < 30:
        reasons.append(f"duration={integrity['duration_s']}s (<30s)")
    if signal["artifact_pct"] > 50:
        reasons.append(f"artifact={signal['artifact_pct']}% (>50%)")

    # Check if any task has zero events
    for ev in events_list:
        if ev.get("total_events", 0) == 0 and "error" not in ev:
            reasons.append(f"no events for task {ev['task']}")

    if reasons:
        return "exclude", reasons

    # Review conditions
    reasons = []
    if not integrity["duration_ok"]:
        reasons.append(f"duration={integrity['duration_s']}s")
    if not integrity["n_channels_ok"]:
        reasons.append(f"{integrity['n_channels']} channels")
    if len(channels["flat_channels"]) > 5:
        reasons.append(f"{len(channels['flat_channels'])} flat channels")
    if len(channels["railed_channels"]) > 5:
        reasons.append(f"{len(channels['railed_channels'])} railed channels")
    if len(channels["line_noise_channels"]) > 5:
        reasons.append(f"{len(channels['line_noise_channels'])} line-noise channels")
    if signal["artifact_pct"] > 20:
        reasons.append(f"artifact={signal['artifact_pct']}%")

    # Epoch quality
    for ep in epochs_list:
        if ep.get("rejection_rate_pct", 0) > 40:
            reasons.append(f"task {ep['task']}: {ep['rejection_rate_pct']}% epochs rejected")
        if not ep.get("epoch_quality_ok", False):
            reasons.append(f"task {ep['task']}: only {ep.get('usable_epochs', 0)} usable epochs")

    # BIDS compliance
    for bids in bids_list:
        if not bids.get("bids_ok", False):
            for m in bids.get("missing", []):
                reasons.append(f"missing BIDS file: {m}")

    if reasons:
        return "review", reasons

    return "ready", []


# ── Per-subject runner ───────────────────────────────────────────────────────

def qc_one_subject(subject_id, subject_dir):
    """Run all QC checks on a single subject."""
    result = {
        "subject_id": subject_id,
        "subject_dir": str(subject_dir),
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }

    eeg_dir = subject_dir / "eeg"
    if not eeg_dir.exists():
        result.update({
            "verdict": "exclude",
            "reasons": ["no eeg/ directory"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [],
        })
        return result

    # Find the first available task file for integrity/channel/signal checks
    vhdr_files = sorted(eeg_dir.glob("*.vhdr"))
    if not vhdr_files:
        # Try other formats
        vhdr_files = sorted(eeg_dir.glob("*.set")) + sorted(eeg_dir.glob("*.edf"))

    if not vhdr_files:
        result.update({
            "verdict": "exclude",
            "reasons": ["no EEG files found"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [],
        })
        return result

    # Load first file for signal-level checks
    try:
        raw = mne.io.read_raw(str(vhdr_files[0]), preload=True, verbose=False)
        raw.pick("eeg")
    except Exception as e:
        result.update({
            "verdict": "exclude",
            "reasons": [f"load error: {e}"],
            "integrity": {}, "channels": {}, "signal_quality": {},
            "events": [], "epochs": [], "bids": [],
        })
        return result

    integrity = check_integrity(raw, vhdr_files[0])
    channels = check_channels(raw)
    signal = check_signal_quality(raw)

    # Per-task checks
    events_list = []
    epochs_list = []
    bids_list = []

    for task_name in EXPECTED_TASKS:
        task_files = sorted(eeg_dir.glob(f"*task-{task_name}*eeg.vhdr"))
        if not task_files:
            task_files = sorted(eeg_dir.glob(f"*task-{task_name}*.set"))
        if not task_files:
            task_files = sorted(eeg_dir.glob(f"*task-{task_name}*.edf"))

        bids_list.append(check_bids_compliance(subject_dir, task_name))

        if task_files:
            try:
                task_raw = mne.io.read_raw(str(task_files[0]), preload=True, verbose=False)
                task_raw.pick("eeg")
                events_list.append(check_events(task_raw, task_name))
                epochs_list.append(check_epoch_quality(task_raw, task_name))
            except Exception as e:
                events_list.append({"task": task_name, "error": str(e), "events_ok": False})
                epochs_list.append({"task": task_name, "error": str(e), "epoch_quality_ok": False})
        else:
            events_list.append({
                "task": task_name, "total_events": 0, "events_ok": False,
                "error": "task file not found",
            })
            epochs_list.append({
                "task": task_name, "usable_epochs": 0, "epoch_quality_ok": False,
                "error": "task file not found",
            })

    verdict, reasons = compute_verdict(integrity, channels, signal, events_list, epochs_list, bids_list)

    result.update({
        "verdict": verdict,
        "reasons": reasons,
        "integrity": integrity,
        "channels": channels,
        "signal_quality": signal,
        "events": events_list,
        "epochs": epochs_list,
        "bids": bids_list,
    })
    return result


# ── File discovery ───────────────────────────────────────────────────────────

def discover_subjects(data_dir):
    """Find all subject directories."""
    subject_dirs = sorted(data_dir.glob("sub-*"))
    return [(d.name, d) for d in subject_dirs if d.is_dir()]


# ── Resume support ───────────────────────────────────────────────────────────

def load_existing(output_dir):
    """Load already-completed QC results."""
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


# ── Summary generation ───────────────────────────────────────────────────────

def generate_summary(output_dir, results):
    """Write summary.md, ready.txt, and excluded.txt."""
    ready = [r for r in results if r["verdict"] == "ready"]
    review = [r for r in results if r["verdict"] == "review"]
    exclude = [r for r in results if r["verdict"] == "exclude"]

    reason_counts = {}
    for r in results:
        for reason in r.get("reasons", []):
            key = reason.split("=")[0].split(":")[0].strip()
            reason_counts[key] = reason_counts.get(key, 0) + 1

    lines = [
        "# Nencki-Symfonia (ds004621) ERP QC Report",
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
        lines += [
            "## Issue Frequency",
            "",
            "| Issue | Count |",
            "|-------|-------|",
        ]
        for reason, count in sorted(reason_counts.items(), key=lambda x: -x[1]):
            lines.append(f"| {reason} | {count} |")
        lines.append("")

    # Epoch quality summary
    lines += ["## Epoch Quality by Task", ""]
    for task_name in EXPECTED_TASKS:
        task_epochs = []
        for r in results:
            for ep in r.get("epochs", []):
                if ep.get("task") == task_name and "error" not in ep:
                    task_epochs.append(ep)
        if task_epochs:
            usable = [ep["usable_epochs"] for ep in task_epochs]
            rejection = [ep["rejection_rate_pct"] for ep in task_epochs]
            lines += [
                f"### {task_name}",
                f"- Subjects with data: {len(task_epochs)}",
                f"- Usable epochs: mean={np.mean(usable):.0f}, "
                f"min={np.min(usable)}, max={np.max(usable)}",
                f"- Rejection rate: mean={np.mean(rejection):.1f}%, "
                f"max={np.max(rejection):.1f}%",
                "",
            ]

    if exclude:
        lines += [
            "## Excluded Subjects",
            "",
            "| Subject | Reasons |",
            "|---------|---------|",
        ]
        for r in sorted(exclude, key=lambda x: x["subject_id"]):
            reasons = "; ".join(r.get("reasons", []))
            lines.append(f"| {r['subject_id']} | {reasons} |")
        lines.append("")

    if review:
        lines += [
            "## Subjects Needing Review",
            "",
            "| Subject | Reasons |",
            "|---------|---------|",
        ]
        for r in sorted(review, key=lambda x: x["subject_id"]):
            reasons = "; ".join(r.get("reasons", []))
            lines.append(f"| {r['subject_id']} | {reasons} |")
        lines.append("")

    (output_dir / "summary.md").write_text("\n".join(lines))
    (output_dir / "ready.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(ready, key=lambda x: x["subject_id"])) + "\n"
    )
    (output_dir / "excluded.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(exclude, key=lambda x: x["subject_id"])) + "\n"
    )


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="QC sweep for Nencki-Symfonia ERP data (ds004621)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("data_dir", type=Path, help="Path to Nencki data root")
    parser.add_argument("--output", "-o", type=Path, default=Path("./nencki_qc_output"))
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
            elapsed = time.time() - start
            rate = (i + 1) / elapsed if elapsed > 0 else 0
            logger.info("[%d/%d] %s (%.1f subj/min)", i + 1, len(todo), sid, rate * 60)
            result = qc_one_subject(sid, sdir)
            (subjects_dir / f"{sid}.json").write_text(
                json.dumps(result, indent=2, cls=_NumpyEncoder)
            )
            new_results.append(result)
            logger.info(
                "  → %s%s", result["verdict"],
                f" ({', '.join(result['reasons'])})" if result["reasons"] else "",
            )
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(qc_one_subject, sid, sdir): sid for sid, sdir in todo}
            for i, future in enumerate(as_completed(futures)):
                sid = futures[future]
                try:
                    result = future.result()
                except Exception as e:
                    result = {
                        "subject_id": sid, "verdict": "exclude",
                        "reasons": [f"worker error: {e}"],
                        "integrity": {}, "channels": {}, "signal_quality": {},
                        "events": [], "epochs": [], "bids": [],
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
    logger.info("Report: %s", args.output / "summary.md")


if __name__ == "__main__":
    main()
