#!/bin/bash
# Process all CC0 datasets through the full pipeline.
#
# Usage:
#   # Process everything (download + analyze + tPCA + sICA + build norms)
#   bash scripts/process_all_cc0.sh ~/Data/ERP
#
#   # Skip download (data already on disk)
#   bash scripts/process_all_cc0.sh ~/Data/ERP --skip-download
#
#   # Process a single dataset
#   bash scripts/process_all_cc0.sh ~/Data/ERP --only pursue
#
#   # Dry run (show what would be done)
#   bash scripts/process_all_cc0.sh ~/Data/ERP --dry-run
#
# Each dataset has checkpoint/resume — safe to interrupt and restart.

set -e

DATA_DIR="${1:?Usage: $0 <data_dir> [--skip-download] [--only <name>] [--dry-run]}"
SKIP_DOWNLOAD=false
ONLY=""
DRY_RUN=false
JOBS=4

shift
while [[ $# -gt 0 ]]; do
    case $1 in
        --skip-download) SKIP_DOWNLOAD=true ;;
        --only) ONLY="$2"; shift ;;
        --dry-run) DRY_RUN=true ;;
        --jobs|-j) JOBS="$2"; shift ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
    shift
done

PYTHON=".venv/bin/python"
if [ ! -f "$PYTHON" ]; then
    PYTHON="python"
fi

# ── Dataset Configurations ──────────────────────────────────────────────────
# Format: name|openneuro_id|data_subdir|task_flag|line_freq|extra_analyze_flags|control_group
DATASETS=(
    # Original 3 (already processed)
    "nencki|ds004621|nencki|--task oddball|50||"
    "isbell|ds006018|isbell|--task auditoryoddball|60||"
    "tbi|ds003522|tbi|--session 1|60||0"
    # CC0 oddball/ERP datasets
    "pursue|ds007056|pursue||60||"
    "ern_flanker|ds004883|ern_flanker||60||"
    "young_adult_oddball|ds006480|young_adult_oddball||50||"
    "parkinsons|ds003490|parkinsons||60||"
    "aging|ds002893|aging||60||"
    "mobile_oddball|ds003620|mobile_oddball||50||"
    # New CC0 ERP datasets (conflict, working memory, language)
    "simon_pd|ds004580|simon_pd||60||"
    "prob_selection|ds003474|prob_selection||60||"
    "simon_drug|ds003518|simon_drug||60||"
    "dpx_tbi|ds005114|dpx_tbi||60||0"
    "vwm_tbi|ds003523|vwm_tbi||60||0"
    "digit_span|ds003838|digit_span||60||"
    "code_reading|ds004771|code_reading||60||"
    "simon_pd_small|ds003509|simon_pd_small||60||"
    "things_rsvp|ds003825|things_rsvp||60||"
    # Skipped: sfari (no standard ERP paradigm), depression/ad_ftd/psychosis (resting only)
)

run_cmd() {
    echo ">>> $*"
    if [ "$DRY_RUN" = true ]; then
        return 0
    fi
    "$@"
}

process_dataset() {
    local name="$1"
    local ds_id="$2"
    local subdir="$3"
    local task_flag="$4"
    local line_freq="$5"
    local extra_flags="$6"
    local control_group="$7"

    local data_path="$DATA_DIR/$subdir"
    local output_path="./${name}_output"

    echo ""
    echo "================================================================"
    echo "  Processing: $name ($ds_id)"
    echo "  Data: $data_path"
    echo "  Output: $output_path"
    echo "================================================================"

    # Step 1: Download
    if [ "$SKIP_DOWNLOAD" = false ]; then
        echo ""
        echo "--- Step 1: Download ---"
        run_cmd $PYTHON scripts/download_dataset.py "$name" "$data_path"
    fi

    # Step 2: Analyze
    echo ""
    echo "--- Step 2: Analyze (preprocessing + extraction + ARCparam) ---"
    local analyze_cmd="$PYTHON scripts/analyze_erp.py $data_path -o $output_path"
    if [ -n "$task_flag" ]; then
        analyze_cmd="$analyze_cmd $task_flag"
    fi
    analyze_cmd="$analyze_cmd --line-freq $line_freq -j $JOBS"
    if [ -n "$extra_flags" ]; then
        analyze_cmd="$analyze_cmd $extra_flags"
    fi
    run_cmd $analyze_cmd

    # Step 3: tPCA (may fail if no evoked data — non-fatal)
    echo ""
    echo "--- Step 3: Temporal PCA ---"
    run_cmd $PYTHON scripts/tpca_extract.py "$output_path/" --all-conditions || {
        echo "WARNING: tPCA failed for $name (possibly no ERP paradigm). Continuing."
    }

    # Step 4: Spatial ICA (may fail if no evoked data — non-fatal)
    echo ""
    echo "--- Step 4: Spatial ICA ---"
    run_cmd $PYTHON scripts/spatial_ica_extract.py "$output_path/" --all-conditions || {
        echo "WARNING: Spatial ICA failed for $name. Continuing."
    }

    echo ""
    echo "=== $name complete ==="
}

# ── Main ────────────────────────────────────────────────────────────────────

echo "Open Normative ERP — Full CC0 Pipeline"
echo "Data directory: $DATA_DIR"
echo "Jobs: $JOBS"
echo "Skip download: $SKIP_DOWNLOAD"
if [ -n "$ONLY" ]; then
    echo "Processing only: $ONLY"
fi
echo ""

PROCESSED=0

for dataset_config in "${DATASETS[@]}"; do
    IFS='|' read -r name ds_id subdir task_flag line_freq extra_flags control_group <<< "$dataset_config"

    # Skip if --only specified and doesn't match
    if [ -n "$ONLY" ] && [ "$ONLY" != "$name" ]; then
        continue
    fi

    process_dataset "$name" "$ds_id" "$subdir" "$task_flag" "$line_freq" "$extra_flags" "$control_group"
    PROCESSED=$((PROCESSED + 1))
done

if [ "$PROCESSED" -eq 0 ]; then
    echo "No datasets matched. Available: nencki, isbell, tbi, pursue, ern_flanker, sfari, young_adult_oddball, parkinsons, aging, mobile_oddball"
    exit 1
fi

# ── Build Norms ─────────────────────────────────────────────────────────────

echo ""
echo "================================================================"
echo "  Building Normative Database"
echo "================================================================"

# Collect all output directories that exist
NORM_INPUTS=""
for dataset_config in "${DATASETS[@]}"; do
    IFS='|' read -r name ds_id subdir task_flag line_freq extra_flags control_group <<< "$dataset_config"
    output_path="./${name}_output/subjects"

    if [ -d "$output_path" ]; then
        NORM_INPUTS="$NORM_INPUTS -i $output_path"

        # Add --control-group for clinical datasets
        if [ -n "$control_group" ]; then
            # Note: --control-group only filters datasets WITH a group column
            # Healthy datasets pass through regardless
            true  # control group handled by build_norms.py --control-group
        fi
    fi
done

if [ -n "$NORM_INPUTS" ]; then
    echo ""
    echo "--- Building CC0 norms (all healthy subjects) ---"
    run_cmd $PYTHON scripts/build_norms.py $NORM_INPUTS --control-group 0 -o ./norms_cc0_all --cc0-only

    echo ""
    echo "--- Building full norms (including clinical datasets for comparison) ---"
    run_cmd $PYTHON scripts/build_norms.py $NORM_INPUTS -o ./norms_all
fi

echo ""
echo "================================================================"
echo "  Pipeline complete!"
echo "  Processed: $PROCESSED datasets"
echo "  Norms: ./norms_cc0_all/ (healthy only)"
echo "  Full:  ./norms_all/ (all subjects)"
echo "================================================================"
