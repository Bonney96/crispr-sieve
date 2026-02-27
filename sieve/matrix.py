"""Assemble per-site feature dicts into a DataFrame for model training/scoring."""

from __future__ import annotations

import pandas as pd

from sieve.features.base import FeatureExtractor, SiteRecord

# Feature columns expected by the trained XGBoost model
# (17 baseline + 6 new = 23 total)
FEATURE_COLUMNS = [
    # Baseline 17 (from find_edited_reads.py)
    "read_pair_gap",
    "read_insertion",
    "read_deletion",
    "read_mismatch",
    "read_softclip",
    "read_del_vs_control",
    "read_ins_vs_control",
    "read_mismatch_vs_control",
    "deletion_exclusive_to_edited",
    "control_has_same_variant",
    "distance_to_closest_pam",
    "is_on_target_site",
    "is_at_any_target_site",
    "total_indel_size",
    "indel_size_category",
    "insertion_to_deletion_ratio",
    "indel_complexity_score",
    # New 6 (crispr-sieve)
    "strand_bias_score",
    "phred_confidence",
    "homopolymer_length",
    "predicted_repair_match",
    "repair_entropy",
    "off_target_cleavage_prob",
]


def assemble(
    sites: list[SiteRecord],
    extractors: list[FeatureExtractor],
) -> pd.DataFrame:
    """Run all extractors on each site and return a DataFrame.

    Rows = sites, columns = all feature names.
    Missing features default to 0.0.
    """
    records = []
    for site in sites:
        row: dict[str, float] = {}
        for ext in extractors:
            row.update(ext.extract(site))
        records.append(row)

    df = pd.DataFrame(records)
    # Ensure canonical column order; fill any missing extractors with 0
    for col in FEATURE_COLUMNS:
        if col not in df.columns:
            df[col] = 0.0
    return df[FEATURE_COLUMNS].fillna(0.0)
