"""Read and write find_edited_reads.py TSV files.

Input schema (tab-separated, header row):
    Cluster  Chromosome  Start  End  Ontarget  Gene  indel_type
    indel_fraction  indel_allele_fraction  indel_size  indel_bases
    num_edited  num_control  total_edited  total_control  significance
    prediction  probability  model_info

Output schema: all input columns + sieve_score + sieve_label [+ shap_report_path]
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path
from typing import Iterator

from sieve.features.base import SiteRecord

# Columns expected from find_edited_reads.py output
INPUT_COLUMNS = [
    "Cluster", "Chromosome", "Start", "End", "Ontarget", "Gene", "indel_type",
    "indel_fraction", "indel_allele_fraction", "indel_size", "indel_bases",
    "num_edited", "num_control", "total_edited", "total_control", "significance",
    "prediction", "probability", "model_info",
]

# Columns added by crispr-sieve (appended; never overwrite originals)
SIEVE_COLUMNS = ["sieve_score", "sieve_label"]


def read_tsv(path: str | Path) -> Iterator[tuple[dict, SiteRecord]]:
    """Yield (raw_row_dict, SiteRecord) for each row in the input TSV."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield row, SiteRecord.from_tsv_row(row)


def write_enriched_tsv(
    rows: list[dict],
    scores: list[float],
    labels: list[int],
    output_path: str | Path | None = None,
) -> None:
    """Write enriched TSV preserving all original columns, appending sieve columns."""
    if not rows:
        return

    out_cols = list(rows[0].keys()) + SIEVE_COLUMNS
    fh = open(output_path, "w", newline="") if output_path else sys.stdout
    try:
        writer = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row, score, label in zip(rows, scores, labels):
            enriched = dict(row)
            enriched["sieve_score"] = f"{score:.4f}"
            enriched["sieve_label"] = str(label)
            writer.writerow(enriched)
    finally:
        if output_path:
            fh.close()
