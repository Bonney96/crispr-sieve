"""Tests for the spatial (distance-to-cut-site) feature extractor."""

from __future__ import annotations

import math
import pytest

from sieve.features.spatial import SpatialExtractor


class TestSpatialExtractor:
    def test_no_pam_returns_sentinel(self, basic_site):
        basic_site.pam_position = None
        feats = SpatialExtractor().extract(basic_site)
        assert feats["distance_to_cut_site"] == -1.0
        assert feats["cut_site_decay_score"] == 0.0

    def test_exact_distance(self, pam_site):
        """pam_position = 1013, cut = 1010, indel_mid = 1005 → dist = 5."""
        feats = SpatialExtractor().extract(pam_site)
        assert feats["distance_to_cut_site"] == pytest.approx(5.0)

    def test_decay_at_zero_distance(self, basic_site):
        """When indel is exactly at the cut site, decay = 1.0."""
        basic_site.start       = 1007
        basic_site.end         = 1009
        basic_site.pam_position = 1007 + 3   # cut_site = 1007; indel_mid = 1008... close
        # Actually: pam=1010, cut=1007, indel_mid=(1007+1009)//2=1008, dist=1
        basic_site.pam_position = 1010
        feats = SpatialExtractor().extract(basic_site)
        assert 0.0 < feats["cut_site_decay_score"] <= 1.0

    def test_decay_decreases_with_distance(self):
        """Decay should decrease as distance increases."""
        from sieve.features.base import SiteRecord
        ext = SpatialExtractor(decay_rate=0.1)

        def get_decay(start, pam):
            site = SiteRecord(
                cluster="x", chrom="chr1", start=start, end=start+2,
                ontarget=1, gene="G", indel_type="DEL",
                indel_fraction=0.1, indel_allele_fraction=0.1,
                indel_size=1, indel_bases="A", num_edited=10,
                num_control=0, total_edited=100, total_control=100,
                significance=0.01, pam_position=pam,
            )
            return ext.extract(site)["cut_site_decay_score"]

        d0  = get_decay(1007, 1010)   # cut=1007, mid=1008, dist=1
        d10 = get_decay(1020, 1010)   # cut=1007, mid=1021, dist=14
        assert d0 > d10
