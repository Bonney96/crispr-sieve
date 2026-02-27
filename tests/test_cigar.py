"""Tests for CIGAR-derived features.

Contract:
- strand_bias_score = 0.0 for perfectly balanced reads
- strand_bias_score = 1.0 for all-forward or all-reverse reads
- homopolymer_length detects run of ≥4 identical bases
- phred_confidence returns a positive float when quality data is present
"""

from __future__ import annotations

import pysam
import pytest

from sieve.features.cigar import (
    StrandBiasExtractor,
    PhredConfidenceExtractor,
    HomopolymerExtractor,
    BaselineFeatureExtractor,
    _homopolymer_length,
)
from sieve.features.base import SiteRecord


# ─── Strand bias ──────────────────────────────────────────────────────────────

class TestStrandBias:
    def test_balanced_reads(self, deletion_bam, basic_site):
        """2 fwd + 2 rev reads → bias = 0.0."""
        with pysam.AlignmentFile(str(deletion_bam), "rb") as bam:
            basic_site.reads = list(bam.fetch("chr1", 1000, 1150))

        ext = StrandBiasExtractor()
        feats = ext.extract(basic_site)
        assert feats["strand_bias_score"] == pytest.approx(0.0, abs=1e-6)

    def test_all_forward_reads(self, biased_bam, basic_site):
        """4 fwd + 0 rev reads → bias = 1.0."""
        with pysam.AlignmentFile(str(biased_bam), "rb") as bam:
            basic_site.reads = list(bam.fetch("chr1", 1000, 1150))

        ext = StrandBiasExtractor()
        feats = ext.extract(basic_site)
        assert feats["strand_bias_score"] == pytest.approx(1.0, abs=1e-6)

    def test_no_reads(self, basic_site):
        """Empty read list → bias = 0.0 (neutral)."""
        basic_site.reads = []
        feats = StrandBiasExtractor().extract(basic_site)
        assert feats["strand_bias_score"] == 0.0


# ─── Homopolymer ──────────────────────────────────────────────────────────────

class TestHomopolymer:
    @pytest.mark.parametrize("seq,expected", [
        ("ACGT",     1),   # no run
        ("AAAA",     4),   # 4-base run
        ("AAAAACGT", 5),   # 5-base run at start
        ("GCATAAAAAATGC", 6),   # 6-base A run in middle
        ("",         0),   # empty
        ("A",        1),   # single base
    ])
    def test_helper(self, seq, expected):
        assert _homopolymer_length(seq) == expected

    def test_extractor_uses_context(self, homopolymer_site):
        feats = HomopolymerExtractor().extract(homopolymer_site)
        assert feats["homopolymer_length"] == 6.0

    def test_extractor_no_context(self, basic_site):
        basic_site.reference_context = None
        feats = HomopolymerExtractor().extract(basic_site)
        assert feats["homopolymer_length"] == 0.0


# ─── Phred confidence ─────────────────────────────────────────────────────────

class TestPhredConfidence:
    def test_quality_present(self, deletion_bam, basic_site):
        """Reads with quality scores → phred_confidence > 0."""
        basic_site.start = 1000
        basic_site.end   = 1010
        with pysam.AlignmentFile(str(deletion_bam), "rb") as bam:
            basic_site.reads = list(bam.fetch("chr1", 1000, 1150))

        feats = PhredConfidenceExtractor().extract(basic_site)
        assert feats["phred_confidence"] > 0.0

    def test_no_reads(self, basic_site):
        basic_site.reads = []
        feats = PhredConfidenceExtractor().extract(basic_site)
        assert feats["phred_confidence"] == 0.0


# ─── Baseline 17-feature extractor ───────────────────────────────────────────

class TestBaselineExtractor:
    def test_returns_all_17_features(self, deletion_bam, basic_site):
        with pysam.AlignmentFile(str(deletion_bam), "rb") as bam:
            basic_site.reads = list(bam.fetch("chr1", 1000, 1150))

        feats = BaselineFeatureExtractor().extract(basic_site)
        expected_keys = {
            "read_pair_gap", "read_insertion", "read_deletion", "read_mismatch",
            "read_softclip", "read_del_vs_control", "read_ins_vs_control",
            "read_mismatch_vs_control", "deletion_exclusive_to_edited",
            "control_has_same_variant", "distance_to_closest_pam",
            "is_on_target_site", "is_at_any_target_site", "total_indel_size",
            "indel_size_category", "insertion_to_deletion_ratio",
            "indel_complexity_score",
        }
        assert set(feats.keys()) == expected_keys

    def test_deletion_detected(self, deletion_bam, basic_site):
        with pysam.AlignmentFile(str(deletion_bam), "rb") as bam:
            basic_site.reads = list(bam.fetch("chr1", 1000, 1150))

        feats = BaselineFeatureExtractor().extract(basic_site)
        # 2 out of 4 reads have 5-bp deletion → mean del > 0
        assert feats["read_deletion"] > 0.0

    def test_no_reads_returns_zeros(self, basic_site):
        basic_site.reads = []
        feats = BaselineFeatureExtractor().extract(basic_site)
        assert feats["read_insertion"] == 0.0
        assert feats["read_deletion"]  == 0.0
