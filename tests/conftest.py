"""pytest fixtures for crispr-sieve tests.

Key fixture: synthetic_bam
    Builds a tiny in-memory BAM using pysam with surgically crafted CIGAR strings.
    Allows exact assertions on feature values without needing real sequencing data.
"""

from __future__ import annotations

import io
import os
import tempfile
from pathlib import Path

import pysam
import pytest

from sieve.features.base import SiteRecord


# ─── BAM builder helpers ──────────────────────────────────────────────────────

def _make_header(chrom: str = "chr1", length: int = 100_000) -> pysam.AlignmentHeader:
    return pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": chrom, "LN": length}],
    })


def _make_read(
    header: pysam.AlignmentHeader,
    name: str,
    chrom: str,
    pos: int,
    cigar: str,
    seq: str,
    is_reverse: bool = False,
    mapq: int = 60,
    nm: int = 0,
) -> pysam.AlignedSegment:
    """Build a pysam read with the given CIGAR string."""
    a = pysam.AlignedSegment(header)
    a.query_name            = name
    a.query_sequence        = seq
    a.flag                  = 16 if is_reverse else 0
    a.reference_id          = header.get_tid(chrom)
    a.reference_start       = pos
    a.mapping_quality       = mapq
    a.cigarstring           = cigar
    a.query_qualities       = pysam.qualitystring_to_array("I" * len(seq))
    a.set_tag("NM", nm)
    return a


def build_bam(
    path: Path,
    reads: list[pysam.AlignedSegment],
    header: pysam.AlignmentHeader,
) -> Path:
    """Write reads to a BAM file at path, sort it, and index it. Returns sorted path."""
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for read in reads:
            bam.write(read)
    sorted_path = path.parent / (path.stem + ".sorted.bam")
    pysam.sort("-o", str(sorted_path), str(path))
    pysam.index(str(sorted_path))
    return sorted_path


# ─── Fixtures ─────────────────────────────────────────────────────────────────

@pytest.fixture(scope="session")
def tmp_bam_dir(tmp_path_factory):
    return tmp_path_factory.mktemp("bams")


@pytest.fixture(scope="session")
def deletion_bam(tmp_bam_dir):
    """BAM with 4 reads at chr1:1000–1150.
    2 fwd reads with 5-bp deletion at pos 1050 (CIGAR: 50M5D50M).
    2 rev reads with no indel (CIGAR: 100M).
    Expected strand_bias_score = 0.0 (balanced).
    """
    chrom  = "chr1"
    header = _make_header(chrom)
    reads  = [
        _make_read(header, "del_fwd_1", chrom, 1000, "50M5D50M", "A" * 100, is_reverse=False, nm=5),
        _make_read(header, "del_fwd_2", chrom, 1000, "50M5D50M", "A" * 100, is_reverse=False, nm=5),
        _make_read(header, "clean_rev_1", chrom, 1000, "100M",    "A" * 100, is_reverse=True,  nm=0),
        _make_read(header, "clean_rev_2", chrom, 1000, "100M",    "A" * 100, is_reverse=True,  nm=0),
    ]
    path = tmp_bam_dir / "deletion.bam"
    return build_bam(path, reads, header)


@pytest.fixture(scope="session")
def biased_bam(tmp_bam_dir):
    """BAM with 4 forward reads only — maximum strand bias."""
    chrom  = "chr1"
    header = _make_header(chrom)
    reads  = [
        _make_read(header, f"fwd_{i}", chrom, 1000, "50M3D50M", "A" * 100, is_reverse=False, nm=3)
        for i in range(4)
    ]
    path = tmp_bam_dir / "biased.bam"
    return build_bam(path, reads, header)


@pytest.fixture
def basic_site() -> SiteRecord:
    """A minimal SiteRecord with no BAM reads (for unit tests that don't need BAM)."""
    return SiteRecord(
        cluster="1",
        chrom="chr1",
        start=1000,
        end=1010,
        ontarget=1,
        gene="AAVS1",
        indel_type="DEL",
        indel_fraction=0.08,
        indel_allele_fraction=0.08,
        indel_size=5,
        indel_bases="AAAAA",
        num_edited=8,
        num_control=0,
        total_edited=100,
        total_control=100,
        significance=0.001,
    )


@pytest.fixture
def homopolymer_site(basic_site) -> SiteRecord:
    """SiteRecord with a homopolymer context string."""
    basic_site.reference_context = "GCATAAAAAATGC"  # 6-base A run
    return basic_site


@pytest.fixture
def pam_site(basic_site) -> SiteRecord:
    """SiteRecord with PAM position set 10 bp to the right of start."""
    basic_site.pam_position = 1013   # cut site = 1013 - 3 = 1010; indel_mid = 1005; dist = 5
    return basic_site
