"""Repair prediction features (Resolution 2).

Wraps InDelphi and FORECasT to generate:
- predicted_repair_match: probability that InDelphi's top predicted outcome
  matches the observed indel sequence
- repair_entropy: Shannon entropy of the outcome probability distribution
  (low entropy → deterministic MMEJ → strong positive prior for true edit)

Both tools require reference_context on the SiteRecord (±50 bp of cut site).
This module is only active when the 'repair' pixi feature is installed.
"""

from __future__ import annotations

import math
import importlib
from typing import TYPE_CHECKING

from sieve.features.base import FeatureExtractor, SiteRecord

if TYPE_CHECKING:
    pass


def _shannon_entropy(probs: list[float]) -> float:
    """Shannon entropy of a probability distribution (bits)."""
    h = 0.0
    for p in probs:
        if p > 0:
            h -= p * math.log2(p)
    return h


class RepairPredictionExtractor(FeatureExtractor):
    """InDelphi + FORECasT repair outcome features.

    Falls back gracefully to 0.0 sentinel values if the repair libraries
    are not installed (i.e., when running in the 'default' pixi environment).
    """

    def __init__(self):
        self._indelphi = None
        self._has_indelphi = False
        try:
            self._indelphi = importlib.import_module("inDelphi")
            self._has_indelphi = True
        except ImportError:
            pass

    def extract(self, site: SiteRecord) -> dict[str, float]:
        null = {"predicted_repair_match": 0.0, "repair_entropy": 0.0}

        if not self._has_indelphi:
            return null

        ctx = site.reference_context
        if not ctx or len(ctx) < 30:
            return null

        if site.pam_position is None:
            return null

        try:
            # InDelphi expects the 40-nt sequence centred on the cut site
            cut_offset = len(ctx) // 2
            seq_40 = ctx[max(0, cut_offset - 20): cut_offset + 20]
            if len(seq_40) < 40:
                return null

            pred_df, _ = self._indelphi.predict(seq_40, cutsite=20)
            if pred_df is None or pred_df.empty:
                return null

            # Normalise predicted frequencies to probabilities
            freq_col = "Predicted frequency"
            if freq_col not in pred_df.columns:
                return null

            total = pred_df[freq_col].sum()
            if total <= 0:
                return null

            probs = (pred_df[freq_col] / total).tolist()
            entropy = _shannon_entropy(probs)

            # Check if observed indel matches top predicted outcome
            top_outcome = pred_df.loc[pred_df[freq_col].idxmax()]
            top_type    = str(top_outcome.get("Type", ""))
            top_len     = int(top_outcome.get("Length", 0))

            obs_type = "del" if site.indel_type.upper() == "DEL" else "ins"
            match = 1.0 if (top_type.lower() == obs_type and top_len == abs(site.indel_size)) else 0.0

            return {
                "predicted_repair_match": match,
                "repair_entropy": entropy,
            }

        except Exception:
            return null
