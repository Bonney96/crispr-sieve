"""VCF/BED target site reader using cyvcf2.

Extracts target site coordinates and guide sequences from VCF files
produced by nf-core/scge target preparation workflows.

Expected INFO fields:
    GUIDE  - 20-nt protospacer sequence
    PAM    - PAM sequence (e.g. NGG)
    PAMPOS - 0-based reference position of the PAM start
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import cyvcf2


@dataclass
class TargetSite:
    chrom: str
    pos: int            # 1-based VCF position
    guide: str | None
    pam_position: int | None   # 0-based ref position of PAM start


def read_target_vcf(vcf_path: str | Path) -> list[TargetSite]:
    """Parse a target-sites VCF and return a list of TargetSite objects."""
    sites = []
    vcf = cyvcf2.VCF(str(vcf_path))
    for variant in vcf:
        guide    = variant.INFO.get("GUIDE")
        pam_pos  = variant.INFO.get("PAMPOS")
        sites.append(TargetSite(
            chrom        = variant.CHROM,
            pos          = variant.POS,          # 1-based
            guide        = guide,
            pam_position = int(pam_pos) if pam_pos is not None else None,
        ))
    vcf.close()
    return sites


def nearest_target(sites: list[TargetSite], chrom: str, pos: int) -> TargetSite | None:
    """Return the TargetSite on chrom closest to pos, or None if none on that chrom."""
    candidates = [s for s in sites if s.chrom == chrom]
    if not candidates:
        return None
    return min(candidates, key=lambda s: abs(s.pos - pos))
