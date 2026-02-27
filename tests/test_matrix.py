"""Tests for the feature matrix assembler."""

from __future__ import annotations

import pytest
import pandas as pd

from sieve.matrix import assemble, FEATURE_COLUMNS
from sieve.features.cigar import StrandBiasExtractor, HomopolymerExtractor
from sieve.features.base import SiteRecord


class TestAssemble:
    def test_output_has_canonical_columns(self, basic_site):
        df = assemble([basic_site], [StrandBiasExtractor(), HomopolymerExtractor()])
        assert list(df.columns) == FEATURE_COLUMNS

    def test_missing_extractors_fill_zero(self, basic_site):
        """Only StrandBias provided; all other columns should be 0.0."""
        df = assemble([basic_site], [StrandBiasExtractor()])
        assert df["homopolymer_length"].iloc[0] == 0.0
        assert df["repair_entropy"].iloc[0]     == 0.0

    def test_no_nan_in_output(self, basic_site):
        df = assemble([basic_site], [StrandBiasExtractor()])
        assert not df.isnull().any().any()

    def test_multiple_sites(self, basic_site):
        sites = [basic_site, basic_site]
        df    = assemble(sites, [StrandBiasExtractor()])
        assert len(df) == 2

    def test_23_feature_columns(self):
        assert len(FEATURE_COLUMNS) == 23
