#!/usr/bin/env python3
"""Download Nencki-Symfonia ERP dataset (ds004621) from OpenNeuro.

Downloads BIDS-formatted EEG data from the Nencki-Symfonia dataset,
which includes 42 healthy young adults with 3-stimulus oddball, MSIT+,
simple reaction task, and resting-state recordings.

The data is stored on OpenNeuro's S3 bucket (no credentials needed)::

    s3://openneuro.org/ds004621/
        participants.tsv
        sub-01/
            eeg/
                sub-01_task-oddball_eeg.vhdr
                sub-01_task-oddball_events.tsv
                sub-01_task-msit_eeg.vhdr
                sub-01_task-rest_eeg.vhdr
                ...

Usage:
    # Download full dataset
    python scripts/download_nencki.py ~/Data/ERP/nencki/

    # Dry run — show what would be downloaded
    python scripts/download_nencki.py ~/Data/ERP/nencki/ --dry-run

    # Download only oddball task files
    python scripts/download_nencki.py ~/Data/ERP/nencki/ --task oddball

    # Resume interrupted download
    python scripts/download_nencki.py ~/Data/ERP/nencki/

Dataset info:
    OpenNeuro: https://openneuro.org/datasets/ds004621
    License: CC0
    Citation: Dzianok et al. 2022, GigaScience, doi:10.1093/gigascience/giac015
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

logger = logging.getLogger("download_nencki")

DATASET_ID = "ds004621"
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


def download_s3(dest_dir: Path, task: str | None = None, dry_run: bool = False):
    """Download dataset from S3."""
    dest_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "aws", "s3", "sync",
        S3_URL, str(dest_dir),
        "--no-sign-request",
    ]

    if task:
        # Only download files matching the specified task
        cmd += ["--exclude", "*", "--include", f"*task-{task}*"]
        # Always include participants.tsv and top-level metadata
        cmd += ["--include", "participants.*", "--include", "dataset_description.json"]
        cmd += ["--include", "README*"]

    if dry_run:
        cmd.append("--dryrun")
        logger.info("DRY RUN — showing what would be downloaded")

    logger.info("Downloading %s to %s ...", DATASET_ID, dest_dir)
    logger.info("Command: %s", " ".join(cmd))

    result = subprocess.run(cmd, capture_output=False)
    if result.returncode != 0:
        logger.error("Download failed with exit code %d", result.returncode)
        sys.exit(1)

    if not dry_run:
        # Count downloaded subjects
        subjects = sorted(dest_dir.glob("sub-*"))
        logger.info("Download complete: %d subjects in %s", len(subjects), dest_dir)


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
        description="Download Nencki-Symfonia ERP dataset (ds004621) from OpenNeuro",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("dest_dir", type=Path, help="Destination directory")
    parser.add_argument("--dry-run", action="store_true", help="Show what would be downloaded")
    parser.add_argument(
        "--task", type=str, default=None,
        choices=["oddball", "msit", "srt", "rest"],
        help="Download only files for this task (default: all)",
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
        download_s3(args.dest_dir, task=args.task, dry_run=args.dry_run)
    else:
        download_openneuro_cli(args.dest_dir, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
