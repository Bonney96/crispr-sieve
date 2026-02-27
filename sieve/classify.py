"""XGBoost classifier: training, cross-validation, and scoring.

Training:
    - Leave-one-donor-out cross-validation
    - Acceptance criterion: ROC-AUC > existing .pkl sklearn model baseline

Scoring:
    - Loads trained model (.pkl)
    - Returns per-site probability (sieve_score) and binary label (sieve_label)
"""

from __future__ import annotations

import argparse
import pickle
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from xgboost import XGBClassifier


DEFAULT_MODEL_PATH = Path("models/sieve.pkl")

_XGB_PARAMS = {
    "n_estimators":     500,
    "max_depth":        6,
    "learning_rate":    0.05,
    "subsample":        0.8,
    "colsample_bytree": 0.8,
    "eval_metric":      "logloss",
    "random_state":     42,
}


def train_loocv(
    X: pd.DataFrame,
    y: pd.Series,
    donor_ids: pd.Series,
) -> tuple[XGBClassifier, float]:
    """Leave-one-donor-out cross-validation.

    Returns (model_trained_on_all_data, mean_roc_auc).
    """
    donors = donor_ids.unique()
    aucs = []

    for held_out in donors:
        train_mask = donor_ids != held_out
        test_mask  = ~train_mask

        if test_mask.sum() == 0 or train_mask.sum() == 0:
            continue
        if y[train_mask].nunique() < 2 or y[test_mask].nunique() < 2:
            continue

        clf = XGBClassifier(**_XGB_PARAMS)
        clf.fit(X[train_mask], y[train_mask])

        probs = clf.predict_proba(X[test_mask])[:, 1]
        aucs.append(roc_auc_score(y[test_mask], probs))

    mean_auc = float(np.mean(aucs)) if aucs else 0.0

    # Final model trained on all data
    final = XGBClassifier(**_XGB_PARAMS)
    final.fit(X, y)

    return final, mean_auc


def save_model(model: Any, path: Path | str = DEFAULT_MODEL_PATH) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(model, fh)


def load_model(path: Path | str = DEFAULT_MODEL_PATH) -> Any:
    with open(path, "rb") as fh:
        return pickle.load(fh)


def predict(model: Any, X: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return (probabilities, binary_labels) for feature matrix X."""
    probs  = model.predict_proba(X)[:, 1]
    labels = (probs >= 0.5).astype(int)
    return probs, labels


# ─── CLI entry points called by __main__.py ──────────────────────────────────

def train_model(args: argparse.Namespace) -> None:
    df = pd.read_csv(args.features, sep="\t")

    if "label" not in df.columns:
        raise ValueError("Feature matrix must have a 'label' column")
    if "donor_id" not in df.columns:
        df["donor_id"] = "unknown"

    from sieve.matrix import FEATURE_COLUMNS
    feature_cols = [c for c in FEATURE_COLUMNS if c in df.columns]
    X = df[feature_cols]
    y = df["label"]
    donors = df["donor_id"]

    model, auc = train_loocv(X, y, donors)
    print(f"Leave-one-donor-out ROC-AUC: {auc:.4f}")

    save_model(model, args.output)
    print(f"Model saved to {args.output}")


def score_tsv(args: argparse.Namespace) -> None:
    from sieve.io.tsv import read_tsv, write_enriched_tsv
    from sieve.io.cram import fetch_reads, fetch_reference_context
    from sieve.io.vcf import read_target_vcf, nearest_target
    from sieve.features.cigar import (
        BaselineFeatureExtractor, StrandBiasExtractor,
        PhredConfidenceExtractor, HomopolymerExtractor,
    )
    from sieve.features.spatial import SpatialExtractor
    from sieve.features.repair import RepairPredictionExtractor
    from sieve.features.offtarget import OffTargetExtractor
    from sieve.matrix import assemble

    model = load_model(args.model)
    targets = read_target_vcf(args.target_vcf)

    raw_rows, sites = [], []
    for raw, site in read_tsv(args.input):
        # Enrich SiteRecord with BAM reads and reference context
        tgt = nearest_target(targets, site.chrom, site.start)
        if tgt:
            site.pam_position   = tgt.pam_position
            site.guide_sequence = tgt.guide

        site.reads = fetch_reads(
            args.edited_bam, site.chrom, site.start, site.end,
            reference=args.reference,
        )
        if site.pam_position is not None:
            site.reference_context = fetch_reference_context(
                args.reference, site.chrom, site.pam_position
            )

        raw_rows.append(raw)
        sites.append(site)

    extractors = [
        BaselineFeatureExtractor(),
        StrandBiasExtractor(),
        PhredConfidenceExtractor(),
        HomopolymerExtractor(),
        SpatialExtractor(),
        RepairPredictionExtractor(),
        OffTargetExtractor(),
    ]

    X = assemble(sites, extractors)
    probs, labels = predict(model, X)

    write_enriched_tsv(raw_rows, probs.tolist(), labels.tolist(), args.output)
    print(f"Scored {len(sites)} sites → {args.output}")
