#!/usr/bin/env python3
"""Download TBI ERP dataset (ds003522) from OpenNeuro.

Downloads BIDS-formatted EEG data from the UNM TBI dataset, which includes
96 participants (controls, sub-acute mTBI, chronic TBI) with 3-stimulus
auditory oddball and resting-state recordings across 3 longitudinal sessions.

The data is stored on OpenNeuro's S3 bucket (no credentials needed)::

    s3://openneuro.org/ds003522/
        participants.tsv
        sub-001/
            ses-1/       # 3-14 days post-injury
                eeg/
                    sub-001_ses-1_task-3AOB_eeg.*
                    sub-001_ses-1_task-rest_eeg.*
            ses-2/       # ~2 months post-injury
                eeg/...
            ses-3/       # ~4 months post-injury
                eeg/...

Usage:
    # Download full dataset (25.2 GB — may take a while)
    python scripts/download_tbi.py ~/Data/ERP/tbi/

    # Dry run — show what would be downloaded
    python scripts/download_tbi.py ~/Data/ERP/tbi/ --dry-run

    # Download only session 1 (baseline)
    python scripts/download_tbi.py ~/Data/ERP/tbi/ --session 1

    # Download only the oddball task
    python scripts/download_tbi.py ~/Data/ERP/tbi/ --task 3AOB

    # Resume interrupted download
    python scripts/download_tbi.py ~/Data/ERP/tbi/

Dataset info:
    OpenNeuro: https://openneuro.org/datasets/ds003522
    License: CC0
    Size: 1,631 files, 25.2 GB
    Subjects: 96 (controls + sub-acute mTBI + chronic TBI)
    Sessions: 3 longitudinal (ses-1: 3-14d, ses-2: ~2mo, ses-3: ~4mo)
    Citation: doi:10.1016/j.neuropsychologia.2019.107125
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

logger = logging.getLogger("download_tbi")

DATASET_ID = "ds003522"
S3_URL = f"s3://openneuro.org/{DATASET_ID}"


def check_prerequisites():
    """Check that aws CLI is available."""
    if shutil.which("aws") is None:
        logger.error(
            "AWS CLI not found. Install with: pip install awscli\n"
            "Alternatively, install openneuro-cli: npm install -g openneuro-cli"
        )
        return False
    return True


def download_s3(
    dest_dir: Path,
    task: str | None = None,
    session: int | None = None,
    dry_run: bool = False,
):
    """Download dataset from S3."""
    dest_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "aws", "s3", "sync",
        S3_URL, str(dest_dir),
        "--no-sign-request",
    ]

    filters = []
    if task or session:
        cmd += ["--exclude", "*"]
        # Always include metadata
        cmd += ["--include", "participants.*", "--include", "dataset_description.json"]
        cmd += ["--include", "README*"]

    if session:
        cmd += ["--include", f"*/ses-{session}/*"]

    if task:
        cmd += ["--include", f"*task-{task}*"]

    if dry_run:
        cmd.append("--dryrun")
        logger.info("DRY RUN — showing what would be downloaded")

    logger.info("Downloading %s to %s ...", DATASET_ID, dest_dir)
    logger.info("Dataset size: ~25.2 GB (1,631 files)")
    logger.info("Command: %s", " ".join(cmd))

    result = subprocess.run(cmd, capture_output=False)
    if result.returncode != 0:
        logger.error("Download failed with exit code %d", result.returncode)
        sys.exit(1)

    if not dry_run:
        subjects = sorted(dest_dir.glob("sub-*"))
        sessions = sorted(dest_dir.glob("sub-*/ses-*"))
        logger.info(
            "Download complete: %d subjects, %d session dirs in %s",
            len(subjects), len(sessions), dest_dir,
        )


def download_openneuro_cli(dest_dir: Path, dry_run: bool = False):
    """Download using openneuro-cli as an alternative."""
    if shutil.which("openneuro") is None:
        logger.error("openneuro-cli not found. Install with: npm install -g openneuro-cli")
        sys.exit(1)

    cmd = ["openneuro", "download", "--dataset", DATASET_ID, str(dest_dir)]
    logger.info("Downloading %s to %s via openneuro-cli ...", DATASET_ID, dest_dir)

    if dry_run:
        logger.info("DRY RUN — command would be: %s", " ".join(cmd))
        return

    result = subprocess.run(cmd, capture_output=False)
    if result.returncode != 0:
        logger.error("Download failed with exit code %d", result.returncode)
        sys.exit(1)

    logger.info("Download complete.")


def main():
    parser = argparse.ArgumentParser(
        description="Download TBI ERP dataset (ds003522) from OpenNeuro",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("dest_dir", type=Path, help="Destination directory")
    parser.add_argument("--dry-run", action="store_true", help="Show what would be downloaded")
    parser.add_argument(
        "--task", type=str, default=None,
        help="Download only files for this task (e.g. 3AOB, rest)",
    )
    parser.add_argument(
        "--session", type=int, default=None,
        choices=[1, 2, 3],
        help="Download only this session (1, 2, or 3)",
    )
    parser.add_argument(
        "--method", type=str, default="s3",
        choices=["s3", "openneuro-cli"],
        help="Download method (default: s3)",
    )
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        stream=sys.stderr,
    )

    if args.method == "s3":
        if not check_prerequisites():
            sys.exit(1)
        download_s3(args.dest_dir, task=args.task, session=args.session, dry_run=args.dry_run)
    else:
        download_openneuro_cli(args.dest_dir, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
