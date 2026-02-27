"""CIGAR-derived and Phred-quality features.

Covers:
- All 17 baseline features from find_edited_reads.py (preserves backward compat)
- strand_bias_score  (new)
- phred_confidence   (new)
- homopolymer_length (new)
"""

from __future__ import annotations

import math
from collections import Counter

import numpy as np

from sieve.features.base import FeatureExtractor, SiteRecord

# CIGAR operation codes (pysam constants)
_INS       = 1
_DEL       = 2
_SOFT_CLIP = 4


def _cigar_summary(read) -> dict:
    """Parse a pysam AlignedSegment's cigartuples into summary counts."""
    insertions = 0
    deletions  = 0
    softclips  = 0

    if read.cigartuples is None:
        return {"insertions": 0, "deletions": 0, "softclips": 0}

    for op, length in read.cigartuples:
        if op == _INS:
            insertions += length
        elif op == _DEL:
            deletions += length
        elif op == _SOFT_CLIP:
            softclips += length

    return {"insertions": insertions, "deletions": deletions, "softclips": softclips}


def _count_mismatches(read) -> int:
    """Count base mismatches using the NM tag (edit distance)."""
    try:
        nm = read.get_tag("NM")
        if read.cigartuples is None:
            return int(nm)
        # NM includes indels; subtract indel bases to get mismatch-only count
        indel_bases = sum(
            length for op, length in read.cigartuples if op in (_INS, _DEL)
        )
        return max(0, int(nm) - indel_bases)
    except KeyError:
        return 0


def _homopolymer_length(seq: str) -> int:
    """Return the length of the longest homopolymer run in seq."""
    if not seq:
        return 0
    max_run = 1
    cur_run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur_run += 1
            max_run = max(max_run, cur_run)
        else:
            cur_run = 1
    return max_run


class BaselineFeatureExtractor(FeatureExtractor):
    """Replicates the 17 features from find_edited_reads.py predict_reads_at_position.

    Aggregates per-read features into site-level statistics by averaging
    (or taking max/fraction-above-threshold as appropriate).
    """

    def __init__(self, control_fractions: dict[str, float] | None = None,
                 pam_positions: list[int] | None = None,
                 is_on_target: int = 0):
        self._ctrl = control_fractions or {
            "fraction_control_reads_del":      0.0,
            "fraction_control_reads_ins":      0.0,
            "fraction_control_reads_mismatch": 0.0,
        }
        self._pam_pos   = pam_positions
        self._on_target = is_on_target

    def extract(self, site: SiteRecord) -> dict[str, float]:
        reads = site.reads
        if not reads:
            return self._zero_features(site)

        rows = []
        for read in reads:
            cd   = _cigar_summary(read)
            nm   = _count_mismatches(read)
            ins  = cd["insertions"]
            dels = cd["deletions"]
            sc   = cd["softclips"]
            total_indel = ins + dels

            # Indel size category (0=none, 1=1-3bp, 2=4-10bp, 3=>10bp)
            if total_indel == 0:
                size_cat = 0
            elif total_indel <= 3:
                size_cat = 1
            elif total_indel <= 10:
                size_cat = 2
            else:
                size_cat = 3

            # Insertion-to-deletion ratio
            if dels > 0:
                ins_del_ratio = ins / dels
            elif ins > 0:
                ins_del_ratio = 10.0
            else:
                ins_del_ratio = 0.0

            # Complexity score
            if read.cigartuples:
                n_indel_ops = sum(1 for op, _ in read.cigartuples if op in (_INS, _DEL))
                complexity = min(n_indel_ops + total_indel / 10.0, 10.0)
            else:
                complexity = 0.0

            # Distance to closest PAM
            if self._pam_pos:
                dist_pam = min(abs(p - site.start) for p in self._pam_pos)
            else:
                dist_pam = -1

            # At-any-target flag
            at_target = 0
            if self._pam_pos:
                for p in self._pam_pos:
                    if read.reference_start <= p + 25 and (read.reference_end or 0) >= p - 25:
                        at_target = 1
                        break

            rows.append({
                "read_pair_gap":             abs(read.template_length) if (read.is_paired and read.is_proper_pair) else -1,
                "read_insertion":            ins,
                "read_deletion":             dels,
                "read_mismatch":             nm,
                "read_softclip":             sc,
                "read_del_vs_control":       (1 if dels > 0 else 0) - self._ctrl["fraction_control_reads_del"],
                "read_ins_vs_control":       (1 if ins > 0 else 0)  - self._ctrl["fraction_control_reads_ins"],
                "read_mismatch_vs_control":  (1 if nm > 0 else 0)   - self._ctrl["fraction_control_reads_mismatch"],
                "deletion_exclusive_to_edited": 1 if (dels > 0) else 0,
                "control_has_same_variant":  0,
                "distance_to_closest_pam":   dist_pam,
                "is_on_target_site":         self._on_target,
                "is_at_any_target_site":     at_target,
                "total_indel_size":          total_indel,
                "indel_size_category":       size_cat,
                "insertion_to_deletion_ratio": ins_del_ratio,
                "indel_complexity_score":    complexity,
            })

        # Aggregate: mean across reads
        keys = list(rows[0].keys())
        result = {k: float(np.mean([r[k] for r in rows])) for k in keys}
        return result

    def _zero_features(self, site: SiteRecord) -> dict[str, float]:
        return {
            "read_pair_gap": -1.0,
            "read_insertion": 0.0,
            "read_deletion": 0.0,
            "read_mismatch": 0.0,
            "read_softclip": 0.0,
            "read_del_vs_control": 0.0,
            "read_ins_vs_control": 0.0,
            "read_mismatch_vs_control": 0.0,
            "deletion_exclusive_to_edited": 0.0,
            "control_has_same_variant": 0.0,
            "distance_to_closest_pam": -1.0,
            "is_on_target_site": float(self._on_target),
            "is_at_any_target_site": 0.0,
            "total_indel_size": 0.0,
            "indel_size_category": 0.0,
            "insertion_to_deletion_ratio": 0.0,
            "indel_complexity_score": 0.0,
        }


class StrandBiasExtractor(FeatureExtractor):
    """Forward vs. reverse strand asymmetry.

    Score = |fwd - rev| / total ∈ [0, 1].
    0 = perfectly balanced (both strands equally represented).
    1 = all reads from one strand only (strong artifact signal).
    """

    def extract(self, site: SiteRecord) -> dict[str, float]:
        reads = [r for r in site.reads if not r.is_unmapped]
        if not reads:
            return {"strand_bias_score": 0.0}
        fwd   = sum(1 for r in reads if not r.is_reverse)
        rev   = len(reads) - fwd
        total = fwd + rev
        score = abs(fwd - rev) / total if total > 0 else 0.0
        return {"strand_bias_score": score}


class PhredConfidenceExtractor(FeatureExtractor):
    """Mean base quality at the indel position.

    For reads carrying an indel, extracts the query qualities at the
    indel position and averages them. Higher = more confident sequencing.
    """

    def extract(self, site: SiteRecord) -> dict[str, float]:
        quals: list[float] = []
        target_pos = (site.start + site.end) // 2

        for read in site.reads:
            if read.is_unmapped or read.query_qualities is None:
                continue
            if read.cigartuples is None:
                continue

            # Walk CIGAR to find query index at target_pos
            ref_pos   = read.reference_start
            query_pos = 0
            for op, length in read.cigartuples:
                if op in (0, 7, 8):      # M, =, X — consume both
                    if ref_pos <= target_pos < ref_pos + length:
                        offset = target_pos - ref_pos
                        q = read.query_qualities[query_pos + offset]
                        quals.append(float(q))
                        break
                    ref_pos   += length
                    query_pos += length
                elif op == _INS:         # insertion — consume query only
                    query_pos += length
                elif op == _DEL:         # deletion — consume ref only
                    ref_pos += length
                elif op == _SOFT_CLIP:
                    query_pos += length

        if not quals:
            return {"phred_confidence": 0.0}
        return {"phred_confidence": float(np.mean(quals))}


class HomopolymerExtractor(FeatureExtractor):
    """Length of longest homopolymer run at/near the indel.

    Uses the reference_context field on SiteRecord (±50 bp of cut site).
    Runs of ≥4 identical bases flag high polymerase-slippage artifact risk.
    """

    def extract(self, site: SiteRecord) -> dict[str, float]:
        ctx = site.reference_context
        if not ctx:
            return {"homopolymer_length": 0.0}
        return {"homopolymer_length": float(_homopolymer_length(ctx))}
