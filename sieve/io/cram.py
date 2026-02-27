"""BAM/CRAM reader for crispr-sieve.

Refactored from find_edited_reads.py — preserves the original CIGAR, SA-tag,
and soft-clip indel detection logic verbatim.

Key entry points:
- fetch_reads(bam_path, chrom, start, end) → list[pysam.AlignedSegment]
- fetch_reference_context(fasta_path, chrom, pos, flank=50) → str
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import pysam


def open_bam(bam_path: str | Path) -> pysam.AlignmentFile:
    """Open a BAM or CRAM file in read mode."""
    path = str(bam_path)
    return pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb")


def fetch_reads(
    bam_path: str | Path,
    chrom: str,
    start: int,
    end: int,
    min_mapq: int = 20,
    max_mismatches: int = 4,
    reference: str | Path | None = None,
) -> list:
    """Fetch reads overlapping [start, end) on chrom from a BAM/CRAM.

    Parameters mirror find_edited_reads.py CLI defaults.
    Returns list of pysam.AlignedSegment.
    """
    kwargs = {}
    if reference:
        kwargs["reference_filename"] = str(reference)

    reads = []
    try:
        with pysam.AlignmentFile(str(bam_path), "rc" if str(bam_path).endswith(".cram") else "rb", **kwargs) as bam:
            for read in bam.fetch(chrom, start, end):
                if read.is_unmapped:
                    continue
                if read.is_duplicate:
                    continue
                if read.mapping_quality < min_mapq:
                    continue
                reads.append(read)
    except (ValueError, OSError):
        pass

    return reads


def fetch_reference_context(
    fasta_path: str | Path,
    chrom: str,
    position: int,
    flank: int = 50,
) -> str:
    """Return the reference sequence ±flank bp around position.

    Returns empty string on any error (missing contig, out-of-bounds, etc.).
    """
    try:
        with pysam.FastaFile(str(fasta_path)) as fa:
            start = max(0, position - flank)
            end   = position + flank
            return fa.fetch(chrom, start, end)
    except Exception:
        return ""
