"""Tests for repair prediction features.

When InDelphi is not installed (default CI environment), the extractor
must return 0.0 sentinel values without raising.
"""

from __future__ import annotations

import pytest

from sieve.features.repair import RepairPredictionExtractor


class TestRepairPredictionExtractor:
    def test_returns_expected_keys(self, basic_site):
        ext   = RepairPredictionExtractor()
        feats = ext.extract(basic_site)
        assert "predicted_repair_match" in feats
        assert "repair_entropy"         in feats

    def test_no_context_returns_zeros(self, basic_site):
        basic_site.reference_context = None
        feats = RepairPredictionExtractor().extract(basic_site)
        assert feats["predicted_repair_match"] == 0.0
        assert feats["repair_entropy"]         == 0.0

    def test_no_pam_returns_zeros(self, basic_site):
        basic_site.reference_context = "A" * 100
        basic_site.pam_position      = None
        feats = RepairPredictionExtractor().extract(basic_site)
        assert feats["predicted_repair_match"] == 0.0
        assert feats["repair_entropy"]         == 0.0

    def test_does_not_raise_without_indelphi(self, basic_site):
        """Should degrade gracefully when inDelphi is not installed."""
        basic_site.reference_context = "A" * 100
        basic_site.pam_position      = 1005
        feats = RepairPredictionExtractor().extract(basic_site)
        # Values are either 0.0 (library absent) or valid floats (library present)
        assert isinstance(feats["predicted_repair_match"], float)
        assert isinstance(feats["repair_entropy"],         float)
