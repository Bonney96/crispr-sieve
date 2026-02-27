"""Distance-to-cut-site feature.

Computes the distance from the observed indel to the predicted Cas9 cleavage
site (3–4 bp upstream of PAM) and applies an exponential decay penalty so
that indels far from the cut site receive a strong negative prior.
"""

from __future__ import annotations

import math

from sieve.features.base import FeatureExtractor, SiteRecord

# Cas9 cuts 3 bp upstream of the PAM (between position -3 and -4 relative to PAM).
_CAS9_OFFSET_FROM_PAM = 3


class SpatialExtractor(FeatureExtractor):
    """Exponential-decay distance from indel midpoint to predicted cut site."""

    def __init__(self, decay_rate: float = 0.1):
        self._decay = decay_rate

    def extract(self, site: SiteRecord) -> dict[str, float]:
        if site.pam_position is None:
            return {
                "distance_to_cut_site": -1.0,
                "cut_site_decay_score": 0.0,
            }

        cut_site   = site.pam_position - _CAS9_OFFSET_FROM_PAM
        indel_mid  = (site.start + site.end) // 2
        distance   = abs(indel_mid - cut_site)
        decay      = math.exp(-self._decay * distance)

        return {
            "distance_to_cut_site": float(distance),
            "cut_site_decay_score": float(decay),
        }
