#!/usr/bin/env python3
"""Download any registered dataset from OpenNeuro.

Unified download script that uses the dataset registry. Replaces per-dataset
download scripts (which still work for backwards compatibility).

Usage:
    # List all available datasets
    python scripts/download_dataset.py --list

    # List only CC0 datasets
    python scripts/download_dataset.py --list --cc0-only

    # Download by name or OpenNeuro ID
    python scripts/download_dataset.py nencki ~/Data/ERP/nencki/
    python scripts/download_dataset.py ds004621 ~/Data/ERP/nencki/
    python scripts/download_dataset.py pursue ~/Data/ERP/pursue/

    # Download with task filter
    python scripts/download_dataset.py nencki ~/Data/ERP/nencki/ --task oddball

    # Dry run
    python scripts/download_dataset.py pursue ~/Data/ERP/pursue/ --dry-run

    # Download ALL CC0 datasets
    python scripts/download_dataset.py --all ~/Data/ERP/
    python scripts/download_dataset.py --all ~/Data/ERP/ --cc0-only

Datasets are downloaded from OpenNeuro's S3 bucket (no credentials needed
for CC0 and CC-BY datasets). DUA-restricted datasets will show instructions
for how to apply for access.

Requirements:
    pip install awscli
    # or: npm install -g openneuro-cli
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

logger = logging.getLogger("download_dataset")

# Import registry
try:
    from open_normative_erp.datasets.registry import (
        DATASET_REGISTRY, lookup_dataset, list_cc0_datasets, list_all_datasets,
    )
except ImportError:
    # Fallback if not installed — add parent to path
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from open_normative_erp.datasets.registry import (
        DATASET_REGISTRY, lookup_dataset, list_cc0_datasets, list_all_datasets,
    )


def check_aws():
    """Check that aws CLI is available."""
    if shutil.which("aws") is None:
        logger.error(
            "AWS CLI not found. Install with: pip install awscli\n"
            "Alternatively: npm install -g openneuro-cli"
        )
        return False
    return True


def download_s3(dataset_id, dest_dir, task=None, dry_run=False):
    """Download dataset from OpenNeuro S3 bucket."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    s3_url = f"s3://openneuro.org/{dataset_id}"

    cmd = [
        "aws", "s3", "sync",
        s3_url, str(dest_dir),
        "--no-sign-request",
    ]

    if task:
        cmd += ["--exclude", "*", "--include", f"*task-{task}*"]
        cmd += ["--include", "participants.*", "--include", "dataset_description.json"]
        cmd += ["--include", "README*", "--include", "CHANGES*"]

    if dry_run:
        cmd.append("--dryrun")
        logger.info("DRY RUN — showing what would be downloaded")

    logger.info("Downloading %s to %s ...", dataset_id, dest_dir)
    logger.info("Command: %s", " ".join(cmd))

    result = subprocess.run(cmd, capture_output=False)
    if result.returncode != 0:
        logger.error("Download failed with exit code %d", result.returncode)
        return False

    if not dry_run:
        subjects = sorted(dest_dir.glob("sub-*"))
        logger.info("Download complete: %d subjects in %s", len(subjects), dest_dir)

    return True


def check_osf():
    """Check that osfclient is available."""
    # Check system PATH and venv
    if shutil.which("osf") is not None:
        return True
    # Check if importable (installed in current venv)
    try:
        import osfclient  # noqa: F401
        return True
    except ImportError:
        logger.error(
            "osfclient not found. Install with: pip install osfclient"
        )
        return False


def download_osf(info, dest_dir, task=None, dry_run=False):
    """Download dataset from OSF using osfclient."""
    dest_dir.mkdir(parents=True, exist_ok=True)

    if not info.osf_components:
        logger.error("No OSF component IDs configured for %s", info.name)
        return False

    # Determine which components to download
    if task and task in info.osf_components:
        components = {task: info.osf_components[task]}
    else:
        components = info.osf_components

    logger.info("Downloading %s from OSF (%d components)...",
                info.name, len(components))

    for paradigm, component_id in components.items():
        paradigm_dir = dest_dir / paradigm
        logger.info("  Component: %s (OSF: %s) -> %s", paradigm, component_id, paradigm_dir)

        if dry_run:
            logger.info("  DRY RUN — would run: osf -p %s clone %s", component_id, paradigm_dir)
            continue

        # Try osf CLI, fall back to python -m osfclient
        if shutil.which("osf"):
            cmd = ["osf", "-p", component_id, "clone", str(paradigm_dir)]
        else:
            cmd = [sys.executable, "-m", "osfclient", "-p", component_id, "clone", str(paradigm_dir)]
        result = subprocess.run(cmd, capture_output=False)
        if result.returncode != 0:
            logger.warning("  Failed to download %s (exit code %d)", paradigm, result.returncode)
        else:
            logger.info("  Downloaded %s", paradigm)

    if not dry_run:
        subjects = set()
        for paradigm_dir in dest_dir.iterdir():
            if paradigm_dir.is_dir():
                for s in paradigm_dir.rglob("sub-*"):
                    if s.is_dir():
                        subjects.add(s.name)
        logger.info("Download complete: %d subjects across %d paradigms in %s",
                    len(subjects), len(components), dest_dir)

    return True


def print_dataset_table(datasets, title="Available Datasets"):
    """Print a formatted table of datasets."""
    print(f"\n{title}")
    print("=" * 100)
    print(f"{'Name':<35} {'ID':<12} {'N':>5} {'License':<15} {'Paradigms':<30} {'Age'}")
    print("-" * 100)
    for d in sorted(datasets, key=lambda x: x.id):
        paradigms = ", ".join(d.paradigms[:3])
        if len(d.paradigms) > 3:
            paradigms += f" +{len(d.paradigms)-3}"
        dua = " [DUA]" if d.requires_dua else ""
        print(f"{d.name:<35} {d.id:<12} {d.n_subjects:>5} {d.license + dua:<15} {paradigms:<30} {d.age_range}")
    print("-" * 100)
    total = sum(d.n_subjects for d in datasets)
    print(f"{'TOTAL':<35} {'':>12} {total:>5}")
    print()


def main():
    parser = argparse.ArgumentParser(
        description="Download datasets from OpenNeuro for normative ERP pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("dataset", nargs="?", type=str,
                        help="Dataset name or OpenNeuro ID (e.g., 'nencki', 'ds004621', 'pursue')")
    parser.add_argument("dest_dir", nargs="?", type=Path,
                        help="Destination directory")
    parser.add_argument("--list", action="store_true",
                        help="List all available datasets")
    parser.add_argument("--cc0-only", action="store_true",
                        help="Only show/download CC0-licensed datasets")
    parser.add_argument("--all", action="store_true",
                        help="Download all datasets (use with dest_dir as base path)")
    parser.add_argument("--task", type=str, default=None,
                        help="Download only files for this task")
    parser.add_argument("--dry-run", action="store_true",
                        help="Show what would be downloaded")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    # List mode
    if args.list:
        if args.cc0_only:
            datasets = list_cc0_datasets()
            print_dataset_table(datasets, "CC0 Datasets (no restrictions)")
        else:
            cc0 = list_cc0_datasets()
            restricted = [d for d in list_all_datasets() if d.license != "CC0"]
            print_dataset_table(cc0, "CC0 Datasets (core — no restrictions)")
            if restricted:
                print_dataset_table(restricted, "Restricted Datasets (plugins — require DUA or attribution)")
                print("To use restricted datasets, obtain the appropriate DUA/license,")
                print("then process with analyze_erp.py and build norms with --license flag.")
        return

    # Download all mode
    if args.all:
        if not args.dest_dir:
            parser.error("--all requires dest_dir as base path (e.g., ~/Data/ERP/)")
        if not check_aws():
            sys.exit(1)

        datasets = list_cc0_datasets() if args.cc0_only else [
            d for d in list_all_datasets() if not d.requires_dua
        ]

        for d in datasets:
            dest = args.dest_dir / d.name.lower().replace(" ", "_").replace("(", "").replace(")", "")
            logger.info("\n" + "=" * 60)
            logger.info("Downloading %s (%s) — %s", d.name, d.id, d.license)
            logger.info("=" * 60)

            if d.requires_dua:
                logger.warning("SKIPPING %s — requires DUA. See: %s", d.name, d.url)
                continue

            download_s3(d.id, dest, task=args.task, dry_run=args.dry_run)

        return

    # Single dataset mode
    if not args.dataset:
        parser.error("Specify a dataset name/ID, or use --list to see available datasets")

    info = lookup_dataset(args.dataset)
    if info is None:
        logger.error("Unknown dataset: '%s'", args.dataset)
        logger.info("Use --list to see available datasets")
        sys.exit(1)

    if not args.dest_dir:
        parser.error(f"Specify destination directory for {info.name}")

    # Show dataset info
    logger.info("Dataset: %s (%s)", info.name, info.id)
    logger.info("License: %s", info.license)
    logger.info("Subjects: ~%d", info.n_subjects)
    logger.info("Paradigms: %s", ", ".join(info.paradigms))
    logger.info("Channels: %d, Line freq: %d Hz", info.channels, info.line_freq)
    if info.notes:
        logger.info("Notes: %s", info.notes)

    if info.requires_dua:
        logger.error(
            "\nThis dataset requires a Data Use Agreement.\n"
            "Apply at: %s\n"
            "Once you have access, download manually and process with:\n"
            "  python scripts/analyze_erp.py /path/to/data -o ./output --license %s",
            info.url, info.license
        )
        sys.exit(1)

    # Download using appropriate method
    method = getattr(info, 'download_method', 's3')
    if method == "osf":
        if not check_osf():
            logger.info("Install with: pip install osfclient")
            sys.exit(1)
        download_osf(info, args.dest_dir, task=args.task, dry_run=args.dry_run)
    else:
        if not check_aws():
            sys.exit(1)
        download_s3(info.id, args.dest_dir, task=args.task, dry_run=args.dry_run)

    # Show next steps
    logger.info("\nNext steps:")
    line_freq = f"--line-freq {info.line_freq} " if info.line_freq != 60 else ""
    task_flag = f"--task {info.paradigms[0]} " if len(info.paradigms) > 1 else ""
    logger.info("  python scripts/analyze_erp.py %s -o ./%s_output %s%s-j 4",
                args.dest_dir, args.dataset, line_freq, task_flag)


if __name__ == "__main__":
    main()
