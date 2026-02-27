"""Off-target cleavage probability feature (Resolution 3).

Wraps CRISPR-Net as a subprocess call. CRISPR-Net scores a guide RNA + target
sequence pair and returns a cleavage probability. Sites with very low probability
are biophysically un-cleavable → strong artifact signal.

Subprocess interface (expected):
    crispr-net score --guide NNNNNNNNNNNNNNNNNNNNNGG --target NNNNNNNNNNNNNNNNNNNNNGG

Returns JSON: {"score": 0.0–1.0}

Falls back to 0.5 (uninformative prior) if CRISPR-Net is not available.
"""

from __future__ import annotations

import json
import shutil
import subprocess

from sieve.features.base import FeatureExtractor, SiteRecord

_CRISPR_NET_BIN = "crispr-net"
_UNINFORMATIVE  = 0.5   # returned when tool is unavailable or guide unknown


class OffTargetExtractor(FeatureExtractor):
    """CRISPR-Net cleavage probability for the guide RNA at this site."""

    def __init__(self):
        self._available = shutil.which(_CRISPR_NET_BIN) is not None

    def extract(self, site: SiteRecord) -> dict[str, float]:
        if not self._available or not site.guide_sequence or not site.reference_context:
            return {"off_target_cleavage_prob": _UNINFORMATIVE}

        # Build the 23-nt target sequence from reference context
        ctx = site.reference_context
        if len(ctx) < 23:
            return {"off_target_cleavage_prob": _UNINFORMATIVE}
        target = ctx[len(ctx) // 2 - 11: len(ctx) // 2 + 12]

        try:
            result = subprocess.run(
                [_CRISPR_NET_BIN, "score",
                 "--guide",  site.guide_sequence,
                 "--target", target],
                capture_output=True,
                text=True,
                timeout=30,
            )
            if result.returncode != 0:
                return {"off_target_cleavage_prob": _UNINFORMATIVE}

            data  = json.loads(result.stdout)
            score = float(data.get("score", _UNINFORMATIVE))
            return {"off_target_cleavage_prob": score}

        except (subprocess.TimeoutExpired, json.JSONDecodeError, ValueError):
            return {"off_target_cleavage_prob": _UNINFORMATIVE}
