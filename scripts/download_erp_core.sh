#!/usr/bin/env bash
# Download ERP CORE from OSF with automatic retry on failure.
# OSF frequently returns 500/502 errors and rate-limits downloads.
# This script retries each component until it succeeds.
#
# Usage:
#   bash scripts/download_erp_core.sh ~/Data/ERP/erp_core
#
#   # Just one paradigm
#   bash scripts/download_erp_core.sh ~/Data/ERP/erp_core p3

set -e

DEST="${1:?Usage: $0 <dest_dir> [paradigm]}"
ONLY_PARADIGM="${2:-}"
MAX_RETRIES=10
RETRY_DELAY=120  # seconds between retries (2 min — let rate limit cool down)

PYTHON=".venv/bin/python"
if [ ! -f "$PYTHON" ]; then
    PYTHON="python"
fi

# OSF component IDs for each ERP CORE paradigm
get_component_id() {
    case "$1" in
        ern)  echo "q6gwp" ;;
        lrp)  echo "28e6c" ;;
        n170) echo "pfde9" ;;
        n2pc) echo "yefrq" ;;
        n400) echo "29xpq" ;;
        p3)   echo "etdkz" ;;
        mmn)  echo "5q4xs" ;;
    esac
}

download_component() {
    local paradigm="$1"
    local component_id="$2"
    local dest="$DEST/${paradigm}"

    for attempt in $(seq 1 $MAX_RETRIES); do
        echo ""
        echo "=== $paradigm (OSF: $component_id) — attempt $attempt/$MAX_RETRIES ==="

        # Check if already complete (has BIDS dir with 30+ subjects)
        bids_dir=$(find "$dest" -name "*BIDS*" -type d 2>/dev/null | head -1)
        if [ -n "$bids_dir" ]; then
            n_subs=$(ls -d "$bids_dir"/sub-* 2>/dev/null | wc -l | tr -d ' ')
            if [ "$n_subs" -ge 30 ]; then
                echo "  Already complete: $n_subs subjects in BIDS dir"
                return 0
            fi
            echo "  Partial: $n_subs subjects so far"
        fi

        # Try download
        $PYTHON -m osfclient -p "$component_id" clone "$dest" 2>&1 && {
            echo "  Success!"
            return 0
        }

        echo "  Failed (attempt $attempt). Waiting ${RETRY_DELAY}s before retry..."
        sleep $RETRY_DELAY
    done

    echo "  GAVE UP on $paradigm after $MAX_RETRIES attempts"
    return 1
}

echo "ERP CORE Download (with retry)"
echo "Destination: $DEST"
echo "Max retries: $MAX_RETRIES"
echo "Retry delay: ${RETRY_DELAY}s"
echo ""

FAILED=()

for paradigm in ern lrp n170 n2pc n400 p3 mmn; do
    if [ -n "$ONLY_PARADIGM" ] && [ "$paradigm" != "$ONLY_PARADIGM" ]; then
        continue
    fi

    component_id=$(get_component_id "$paradigm")
    download_component "$paradigm" "$component_id" || {
        FAILED+=("$paradigm")
    }
done

echo ""
echo "=== Done ==="
if [ ${#FAILED[@]} -gt 0 ]; then
    echo "Failed paradigms: ${FAILED[*]}"
    echo "Try again later: bash scripts/download_erp_core.sh $DEST"
else
    echo "All paradigms downloaded successfully!"
fi

# Show what we have
echo ""
echo "Current status:"
for paradigm in ern lrp n170 n2pc n400 p3 mmn; do
    bids_dir=$(find "$DEST/$paradigm" -name "*BIDS*" -type d 2>/dev/null | head -1)
    if [ -n "$bids_dir" ]; then
        n=$(ls -d "$bids_dir"/sub-* 2>/dev/null | wc -l | tr -d ' ')
        echo "  $paradigm: $n BIDS subjects"
    else
        sets=$(find "$DEST/$paradigm" -name "*.set" 2>/dev/null | wc -l | tr -d ' ')
        echo "  $paradigm: $sets .set files (no BIDS dir)"
    fi
done
