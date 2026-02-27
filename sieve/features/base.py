"""Core data structures and plugin interface for crispr-sieve feature extractors."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field


@dataclass
class SiteRecord:
    """Represents one candidate indel site to be scored.

    Populated from:
    - find_edited_reads.py output TSV (all original columns preserved)
    - BAM fetch (pysam reads at this locus)
    - Reference FASTA context (±50 bp of cut site)
    """

    # Coordinates (from find_edited_reads.py TSV)
    cluster: str
    chrom: str
    start: int
    end: int
    ontarget: int                     # 1 = on-target site, 0 = off-target
    gene: str
    indel_type: str                   # e.g. "DEL", "INS", "BND"
    indel_fraction: float             # fraction of edited reads carrying this indel
    indel_allele_fraction: float
    indel_size: int
    indel_bases: str
    num_edited: int
    num_control: int
    total_edited: int
    total_control: int
    significance: float               # p-value from find_edited_reads.py

    # Original model columns (preserved for backward compatibility)
    orig_prediction: int = 0          # find_edited_reads.py prediction
    orig_probability: float = 0.0     # find_edited_reads.py probability (0–100)
    model_info: str = ""

    # Enrichment fields (filled by sieve pipeline)
    pam_position: int | None = None           # 0-based ref coordinate of PAM
    guide_sequence: str | None = None         # 20-nt protospacer
    reference_context: str | None = None      # ±50 bp of cut site from FASTA

    # Raw reads at this site (filled by sieve/io/cram.py)
    reads: list = field(default_factory=list, repr=False)

    @classmethod
    def from_tsv_row(cls, row: dict) -> "SiteRecord":
        """Construct from a find_edited_reads.py TSV row (dict with string values)."""
        return cls(
            cluster=str(row.get("Cluster", "")),
            chrom=str(row["Chromosome"]),
            start=int(row["Start"]),
            end=int(row["End"]),
            ontarget=int(row.get("Ontarget", 0)),
            gene=str(row.get("Gene", "")),
            indel_type=str(row.get("indel_type", "")),
            indel_fraction=float(row.get("indel_fraction", 0.0)),
            indel_allele_fraction=float(row.get("indel_allele_fraction", 0.0)),
            indel_size=int(row.get("indel_size", 0)),
            indel_bases=str(row.get("indel_bases", "")),
            num_edited=int(row.get("num_edited", 0)),
            num_control=int(row.get("num_control", 0)),
            total_edited=int(row.get("total_edited", 0)),
            total_control=int(row.get("total_control", 0)),
            significance=float(row.get("significance", 1.0)),
            orig_prediction=int(row.get("prediction", 0)),
            orig_probability=float(row.get("probability", 0.0)),
            model_info=str(row.get("model_info", "")),
        )


class FeatureExtractor(ABC):
    """Abstract base class for all sieve feature extractors.

    Each concrete subclass provides one coherent group of features.
    Register by instantiating and passing to matrix.assemble().

    Example
    -------
    class StrandBiasExtractor(FeatureExtractor):
        def extract(self, site: SiteRecord) -> dict[str, float]:
            fwd = sum(1 for r in site.reads if not r.is_reverse)
            rev = len(site.reads) - fwd
            total = fwd + rev
            if total == 0:
                return {"strand_bias_score": 0.0}
            score = abs(fwd - rev) / total
            return {"strand_bias_score": score}
    """

    @abstractmethod
    def extract(self, site: SiteRecord) -> dict[str, float]:
        """Return a dict of feature_name → float value for the given site.

        Must never raise; return 0.0 / NaN sentinel values on missing data.
        """
        ...

    def name(self) -> str:
        return self.__class__.__name__
