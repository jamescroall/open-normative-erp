"""ERP-aware wrapper around the canonical open_normative preprocessing.

Adds the ERP-standard 256 Hz resample to the canonical parameters and
adapts the return shape to a flat-key dict (bad_channels, n_bad_channels,
asr_applied, ica_components_rejected, reference) that downstream ERP
aggregation expects.

Moved here from scripts/analyze_erp.py as part of the library-surface
extraction. See docs/superpowers/specs/2026-05-15-on-erp-library-extraction-design.md
in coherence-workstation for the broader rationale.
"""

from __future__ import annotations

import copy
import logging

import mne

from open_normative.parameters import PIPELINE_PARAMS as _CANONICAL_PIPELINE_PARAMS
from open_normative.preprocessing import preprocess as canonical_preprocess

logger = logging.getLogger("open_normative_erp.preprocessing")


def _build_preprocess_params() -> dict:
    p = copy.deepcopy(_CANONICAL_PIPELINE_PARAMS["preprocessing"])
    p["resample"] = {"enabled": True, "target_sfreq": 256.0}
    return p


PREPROCESS_PARAMS = _build_preprocess_params()


# ── Preprocessing ─────────────────────────────────────────────────────────────

def preprocess_raw(raw, params):
    """Run preprocessing via the canonical pipeline.

    Delegates to ``open_normative.preprocessing.preprocess()`` using the
    shared ``PIPELINE_PARAMS`` schema, so the data going into ERP
    analysis matches what the normative database was built on and what
    CW DataPrep hands off for batch clinical analysis.

    Returns (raw, info) where info has the flat-key schema that the
    downstream aggregation expects (bad_channels, n_bad_channels,
    asr_applied, ica_components_rejected, reference, ...).
    """
    info: dict = {}
    try:
        result = canonical_preprocess(raw, params)
    except Exception as exc:  # upstream failure — surface via info dict
        logger.warning("canonical preprocess raised: %s", exc)
        info["preprocess_error"] = str(exc)
        info["reference"] = params.get("reference", "average")
        info["bad_channels"] = []
        info["n_bad_channels"] = 0
        info["asr_applied"] = False
        info["ica_components_rejected"] = 0
        return raw, info

    raw_out = result.get("raw", raw)
    bads = result.get("bad_channels") or []
    ica_block = result.get("ica") or {}
    rejected = ica_block.get("rejected_components") or []

    info["reference"] = params.get("reference", "average")
    info["bad_channels"] = list(bads)
    info["n_bad_channels"] = len(bads)
    info["bad_channel_action"] = "interpolated" if bads else "none"
    info["asr_applied"] = bool(params.get("asr", {}).get("enabled", False))
    info["ica_components_rejected"] = len(rejected)

    return raw_out, info
