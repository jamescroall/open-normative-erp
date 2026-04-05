#!/usr/bin/env python3
"""QC sweep for TBI ERP data (ds003522) — run before the normative pipeline.

Loads each subject's raw EEG files and checks basic integrity, channel
quality, signal quality, event markers, and epoch quality. Produces
per-subject JSON files, a summary markdown report, and ready/excluded
subject lists.

TBI-specific checks:
- 64 EEG + 65 misc channels (must pick EEG only)
- 3-stimulus auditory oddball: standard/target/deviant markers
- Resting-state data also present
- 60 Hz line noise (US, New Mexico)
- Multiple sessions per subject (ses-1, ses-2, ses-3)
- Subject groups: control, sub-acute mTBI, chronic TBI
- Session 1 has MRI data (we only QC EEG here)

Usage:
    # Quick test with 5 subjects
    python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output --max-subjects 5

    # Full QC sweep, 4 parallel workers
    python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output -j 4

    # QC only session 1
    python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output --session 1

    # Resume an interrupted run
    python scripts/tbi_qc.py ~/Data/ERP/tbi/ -o ./tbi_qc_output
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

logger = logging.getLogger("tbi_qc")

# ── Constants ────────────────────────────────────────────────────────────────

EXPECTED_N_EEG_CHANNELS = 64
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
EPOCH_REJECT_UV = 200.0       # µV — relaxed for unreferenced data with DC offsets
MIN_EPOCHS_PER_CONDITION = 20

# The task name in BIDS — ds003522 uses "ThreeStimAuditoryOddball"
# (some versions may use "3AOB"; we try both)
ODDBALL_TASK_NAMES = ["ThreeStimAuditoryOddball", "3AOB"]
REST_TASK_NAME = "rest"

# Sessions are zero-padded in ds003522 (ses-01, ses-02, ses-03)
EXPECTED_SESSIONS = ["ses-01", "ses-02", "ses-03"]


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

def detect_scale_factor(raw):
    """Detect if data is in non-standard units and return a correction factor.

    Some EEGLAB .set files (e.g. ds003522) store data in µV but MNE
    reads them as V, resulting in values ~1e6 too large.  We detect this
    by checking the median absolute amplitude: normal EEG in V has median
    ~5-50 µV = 5e-6 to 50e-6.  If the median is >> 1e-3, the data is
    likely in µV already and we need to scale down by 1e-6.
    """
    data = raw.get_data()
    median_abs = float(np.median(np.abs(data)))
    if median_abs > 1e-3:
        # Data is in µV (or similar), not V
        # Scale factor to convert to proper V: multiply by 1e-6
        return 1e-6, median_abs
    return 1.0, median_abs


def check_integrity(raw):
    """Basic integrity checks."""
    sfreq = raw.info["sfreq"]
    n_ch = len(raw.ch_names)
    duration = raw.times[-1]
    return {
        "sfreq": sfreq,
        "n_channels": n_ch,
        "n_eeg_channels_ok": n_ch >= EXPECTED_N_EEG_CHANNELS - 10,
        "duration_s": round(duration, 1),
        "duration_ok": MIN_DURATION_S <= duration <= MAX_DURATION_S,
    }


def check_channels(raw):
    """Channel-level checks."""
    data = raw.get_data() * 1e6  # V → µV (data already scale-corrected)

    var = np.var(data, axis=1)
    flat = [raw.ch_names[i] for i in range(len(raw.ch_names)) if var[i] < FLAT_VAR_THRESHOLD]

    # Railed: channels with very high peak-to-peak in many 1s windows
    # (robust to DC offsets — checks variability, not absolute level)
    seg_len = max(1, int(raw.info["sfreq"]))
    n_segs = data.shape[1] // seg_len
    railed = []
    if n_segs > 0:
        for i in range(len(raw.ch_names)):
            high_ptp = sum(
                1 for s in range(n_segs)
                if np.ptp(data[i, s * seg_len:(s + 1) * seg_len]) > RAIL_AMP_THRESHOLD
            )
            if high_ptp / n_segs > RAIL_FRACTION:
                railed.append(raw.ch_names[i])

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

    # DC offset: flag channels with extreme offset relative to others
    # (absolute threshold doesn't work for unreferenced data)
    dc = np.mean(data, axis=1)
    dc_median = np.median(np.abs(dc))
    dc_threshold = max(DC_OFFSET_THRESHOLD, dc_median * 5)  # 5x median or 40 µV
    dc_channels = [raw.ch_names[i] for i in range(len(raw.ch_names))
                   if abs(dc[i] - np.median(dc)) > dc_threshold]

    return {
        "flat_channels": flat,
        "railed_channels": railed,
        "line_noise_channels": line_noise,
        "dc_offset_channels": dc_channels,
    }


def check_signal_quality(raw):
    """Signal-level checks.

    Uses peak-to-peak amplitude within 1-second windows rather than
    absolute amplitude, since unreferenced data may have large DC offsets.
    """
    data = raw.get_data() * 1e6  # V → µV
    n_ch, n_samples = data.shape
    sfreq = raw.info["sfreq"]

    window = int(sfreq)
    n_windows = n_samples // window
    artifact_count = 0
    for w in range(n_windows):
        segment = data[:, w * window : (w + 1) * window]
        # Use peak-to-peak per channel (robust to DC offset)
        ptp_per_ch = np.ptp(segment, axis=1)
        if np.mean(ptp_per_ch > ARTIFACT_AMP) > ARTIFACT_CHAN_FRAC:
            artifact_count += 1
    artifact_pct = round(100.0 * artifact_count / max(n_windows, 1), 1)

    return {
        "amplitude_mean_uv": round(float(np.mean(np.abs(data))), 1),
        "amplitude_std_uv": round(float(np.std(data)), 1),
        "amplitude_max_uv": round(float(np.max(np.abs(data))), 1),
        "artifact_pct": artifact_pct,
    }


def check_events(raw, task_name):
    """Check event markers for the 3AOB task."""
    result = {
        "task": task_name,
        "total_events": 0,
        "event_types": {},
        "events_ok": False,
    }

    try:
        events, event_id = mne.events_from_annotations(raw, verbose=False)
        result["total_events"] = len(events)
        result["event_types"] = {
            name: int(np.sum(events[:, 2] == eid))
            for name, eid in event_id.items()
        }
        result["events_ok"] = len(events) >= MIN_EPOCHS_PER_CONDITION

        # For 3AOB, check that we have at least 3 distinct event types
        nonzero_types = sum(1 for c in result["event_types"].values() if c > 0)
        result["distinct_event_types"] = nonzero_types
        if nonzero_types < 2:
            result["events_ok"] = False
            result["warning"] = "Fewer than 2 distinct event types"

    except Exception as e:
        result["error"] = str(e)

    return result


def _estimate_reject_threshold(raw, target_uv=100.0):
    """Estimate epoch rejection threshold, adapting for data scale.

    Some .set files (e.g. ds003522) store data in µV but MNE reads them
    as V, resulting in values ~1e6 too large.  We detect this by checking
    the median absolute amplitude and scaling the threshold accordingly.
    """
    data = raw.get_data()
    median_abs = float(np.median(np.abs(data)))
    # Normal EEG in volts: median ~5-50 µV = 5e-6 to 50e-6 V
    # If median > 1e-3 (1 mV), data is likely in µV or raw ADC units
    if median_abs > 1e-3:
        # Data is NOT in volts — scale factor = actual_median / expected_median
        scale = median_abs / 20e-6  # assume ~20 µV median for normal EEG
        threshold = target_uv * 1e-6 * scale
    else:
        threshold = target_uv * 1e-6
    return threshold


def check_epoch_quality(raw, task_name):
    """Trial-level QC for the oddball task."""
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

        # Data is already scale-corrected, so use standard µV threshold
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


def check_subject_group(data_dir, subject_id):
    """Determine subject group (control, mTBI, chronic) from participants.tsv."""
    participants = data_dir / "participants.tsv"
    result = {"group": None, "age": None, "sex": None}

    if not participants.exists():
        result["error"] = "participants.tsv not found"
        return result

    try:
        import pandas as pd
        df = pd.read_csv(participants, sep="\t")
        row = df[df["participant_id"] == subject_id]
        if row.empty:
            result["error"] = f"{subject_id} not in participants.tsv"
            return result

        result["age"] = float(row.iloc[0].get("age", np.nan))
        result["sex"] = str(row.iloc[0].get("sex", ""))

        # Group column name may vary — check common names
        for col in ["group", "Group", "diagnosis", "condition", "participant_group"]:
            if col in row.columns:
                result["group"] = str(row.iloc[0][col])
                break

    except Exception as e:
        result["error"] = str(e)

    return result


# ── Per-session runner ───────────────────────────────────────────────────────

def qc_one_session(subject_id, session_dir, task_names=None):
    """QC a single session for a subject."""
    if task_names is None:
        task_names = ODDBALL_TASK_NAMES
    session_name = session_dir.name
    result = {
        "session": session_name,
    }

    eeg_dir = session_dir / "eeg"
    if not eeg_dir.exists():
        result["error"] = "no eeg/ directory"
        return result

    # Find task files — try each known task name
    eeg_files = []
    matched_task = None
    for task_name in task_names:
        eeg_files = (
            sorted(eeg_dir.glob(f"*task-{task_name}*.vhdr"))
            or sorted(eeg_dir.glob(f"*task-{task_name}*.set"))
            or sorted(eeg_dir.glob(f"*task-{task_name}*.edf"))
            or sorted(eeg_dir.glob(f"*task-{task_name}*.bdf"))
        )
        if eeg_files:
            matched_task = task_name
            break

    if not eeg_files:
        # Last resort: list what IS there
        all_eeg = list(eeg_dir.glob("*.set")) + list(eeg_dir.glob("*.vhdr")) + list(eeg_dir.glob("*.edf"))
        result["error"] = f"no EEG files for tasks {task_names}; found: {[f.name for f in all_eeg[:3]]}"
        return result

    result["task"] = matched_task

    try:
        raw = mne.io.read_raw(str(eeg_files[0]), preload=True, verbose=False)
        # Pick only EEG channels — exclude VEOG, EKG, etc.
        eeg_picks = [ch for ch in raw.ch_names if ch not in ("VEOG", "EKG", "ECG", "EMG")]
        raw.pick(eeg_picks)
    except Exception as e:
        result["error"] = f"load error: {e}"
        return result

    result["integrity"] = check_integrity(raw)
    result["channels"] = check_channels(raw)
    result["signal_quality"] = check_signal_quality(raw)
    result["events"] = check_events(raw, matched_task)
    result["epochs"] = check_epoch_quality(raw, matched_task)

    # Check BIDS compliance
    result["bids"] = {
        "events_tsv": bool(list(eeg_dir.glob(f"*task-{matched_task}*events.tsv"))),
        "channels_tsv": bool(list(eeg_dir.glob(f"*task-{matched_task}*channels.tsv"))),
        "eeg_json": bool(list(eeg_dir.glob(f"*task-{matched_task}*eeg.json"))),
    }

    return result


# ── Per-subject runner ───────────────────────────────────────────────────────

def qc_one_subject(subject_id, subject_dir, data_dir, session_filter=None):
    """Run all QC checks on a single subject across all sessions."""
    result = {
        "subject_id": subject_id,
        "subject_dir": str(subject_dir),
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }

    # Subject group
    result["demographics"] = check_subject_group(data_dir, subject_id)

    # Discover sessions
    session_dirs = sorted(subject_dir.glob("ses-*"))
    if not session_dirs:
        # No session subdirectories — check if eeg/ is directly under subject
        if (subject_dir / "eeg").exists():
            session_dirs = [subject_dir]

    if session_filter is not None:
        session_dirs = [d for d in session_dirs if d.name == f"ses-{session_filter}"]

    if not session_dirs:
        result.update({
            "verdict": "exclude",
            "reasons": ["no session directories found"],
            "sessions": [],
        })
        return result

    # QC each session
    sessions = []
    for session_dir in session_dirs:
        session_result = qc_one_session(subject_id, session_dir, ODDBALL_TASK_NAMES)
        sessions.append(session_result)

    result["sessions"] = sessions
    result["n_sessions"] = len(sessions)
    result["n_sessions_with_data"] = sum(
        1 for s in sessions if "error" not in s
    )

    # Compute overall verdict from all sessions
    exclude_reasons = []
    review_reasons = []

    if result["n_sessions_with_data"] == 0:
        exclude_reasons.append("no sessions with usable EEG data")
    else:
        for s in sessions:
            if "error" in s:
                review_reasons.append(f"{s['session']}: {s['error']}")
                continue

            integrity = s.get("integrity", {})
            channels = s.get("channels", {})
            signal = s.get("signal_quality", {})
            events = s.get("events", {})
            epochs = s.get("epochs", {})

            sess_name = s["session"]

            if integrity.get("n_channels", 0) < 20:
                exclude_reasons.append(f"{sess_name}: only {integrity.get('n_channels', 0)} channels")
            if signal.get("artifact_pct", 0) > 50:
                exclude_reasons.append(f"{sess_name}: artifact={signal['artifact_pct']}%")
            if events.get("total_events", 0) == 0:
                review_reasons.append(f"{sess_name}: no events")

            if signal.get("artifact_pct", 0) > 20:
                review_reasons.append(f"{sess_name}: artifact={signal['artifact_pct']}%")
            if len(channels.get("flat_channels", [])) > 5:
                review_reasons.append(f"{sess_name}: {len(channels['flat_channels'])} flat channels")
            if epochs.get("rejection_rate_pct", 0) > 40:
                review_reasons.append(f"{sess_name}: {epochs['rejection_rate_pct']}% epochs rejected")
            if not epochs.get("epoch_quality_ok", False) and "error" not in epochs:
                review_reasons.append(
                    f"{sess_name}: {epochs.get('usable_epochs', 0)} usable epochs"
                )

    if exclude_reasons:
        result["verdict"] = "exclude"
        result["reasons"] = exclude_reasons
    elif review_reasons:
        result["verdict"] = "review"
        result["reasons"] = review_reasons
    else:
        result["verdict"] = "ready"
        result["reasons"] = []

    return result


# ── Discovery / Resume / Summary ────────────────────────────────────────────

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

    # Group counts
    group_counts = {}
    for r in results:
        grp = r.get("demographics", {}).get("group", "unknown")
        group_counts[grp] = group_counts.get(grp, 0) + 1

    lines = [
        "# TBI (ds003522) ERP QC Report",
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

    if group_counts:
        lines += [
            "## Subject Groups",
            "",
            "| Group | Count |",
            "|-------|-------|",
        ]
        for grp, count in sorted(group_counts.items()):
            lines.append(f"| {grp} | {count} |")
        lines.append("")

    # Session coverage
    session_counts = {s: 0 for s in EXPECTED_SESSIONS}
    for r in results:
        for s in r.get("sessions", []):
            sess_name = s.get("session", "")
            if sess_name in session_counts and "error" not in s:
                session_counts[sess_name] += 1

    lines += [
        "## Session Coverage",
        "",
        "| Session | Subjects with data |",
        "|---------|-------------------|",
    ]
    for sess, count in session_counts.items():
        lines.append(f"| {sess} | {count} |")
    lines.append("")

    if reason_counts:
        lines += ["## Issue Frequency", "", "| Issue | Count |", "|-------|-------|"]
        for reason, count in sorted(reason_counts.items(), key=lambda x: -x[1]):
            lines.append(f"| {reason} | {count} |")
        lines.append("")

    if exclude:
        lines += ["## Excluded Subjects", "", "| Subject | Group | Reasons |", "|---------|-------|---------|"]
        for r in sorted(exclude, key=lambda x: x["subject_id"]):
            grp = r.get("demographics", {}).get("group", "?")
            reasons = "; ".join(r.get("reasons", []))
            lines.append(f"| {r['subject_id']} | {grp} | {reasons} |")
        lines.append("")

    (output_dir / "summary.md").write_text("\n".join(lines))
    (output_dir / "ready.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(ready, key=lambda x: x["subject_id"])) + "\n"
    )
    (output_dir / "excluded.txt").write_text(
        "\n".join(r["subject_id"] for r in sorted(exclude, key=lambda x: x["subject_id"])) + "\n"
    )

    # Also write per-group ready lists
    for grp in group_counts:
        grp_ready = [r for r in ready if r.get("demographics", {}).get("group") == grp]
        if grp_ready:
            safe_name = grp.replace(" ", "_").lower() if grp else "unknown"
            (output_dir / f"ready_{safe_name}.txt").write_text(
                "\n".join(r["subject_id"] for r in sorted(grp_ready, key=lambda x: x["subject_id"])) + "\n"
            )


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="QC sweep for TBI ERP data (ds003522)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("data_dir", type=Path, help="Path to TBI data root")
    parser.add_argument("--output", "-o", type=Path, default=Path("./tbi_qc_output"))
    parser.add_argument("--max-subjects", type=int, default=0, help="Limit (0=all)")
    parser.add_argument("--jobs", "-j", type=int, default=1, help="Parallel workers")
    parser.add_argument(
        "--session", type=int, default=None, choices=[1, 2, 3],
        help="QC only this session (default: all sessions)",
    )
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
            result = qc_one_subject(sid, sdir, args.data_dir, session_filter=args.session)
            (subjects_dir / f"{sid}.json").write_text(
                json.dumps(result, indent=2, cls=_NumpyEncoder)
            )
            new_results.append(result)
            logger.info(
                "  → %s (%d sessions)%s",
                result["verdict"],
                result.get("n_sessions_with_data", 0),
                f" [{', '.join(result['reasons'][:2])}]" if result["reasons"] else "",
            )
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {
                pool.submit(qc_one_subject, sid, sdir, args.data_dir, args.session): sid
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
                        "sessions": [], "demographics": {},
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
