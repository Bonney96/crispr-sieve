"""Tests for the XGBoost classifier module.

Verifies:
- train_loocv runs without error on synthetic data
- ROC-AUC is measurable (> 0.5 on separable synthetic data)
- predict returns arrays with correct shapes
- save/load round-trip preserves model identity
"""

from __future__ import annotations

import pickle
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import roc_auc_score

from sieve.classify import train_loocv, predict, save_model, load_model
from sieve.matrix import FEATURE_COLUMNS


def _synthetic_data(n_per_class: int = 50, seed: int = 42) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Generate linearly separable synthetic feature data for two classes."""
    rng = np.random.default_rng(seed)

    # Class 0 (artifacts): low strand_bias = 0.1, low homopolymer = 1
    # Class 1 (true edits): high strand_bias = 0.9, high homopolymer = 6
    n = n_per_class

    def make_row(label: int) -> dict:
        row = {col: 0.0 for col in FEATURE_COLUMNS}
        if label == 1:
            row["strand_bias_score"]      = rng.normal(0.1, 0.05)
            row["homopolymer_length"]     = rng.normal(1.0, 0.3)
            row["phred_confidence"]       = rng.normal(35.0, 2.0)
            row["total_indel_size"]       = rng.normal(5.0, 1.0)
            row["is_on_target_site"]      = 1.0
        else:
            row["strand_bias_score"]      = rng.normal(0.85, 0.05)
            row["homopolymer_length"]     = rng.normal(6.0, 0.5)
            row["phred_confidence"]       = rng.normal(20.0, 2.0)
            row["total_indel_size"]       = rng.normal(1.0, 0.3)
            row["is_on_target_site"]      = 0.0
        return row

    rows = [make_row(1) for _ in range(n)] + [make_row(0) for _ in range(n)]
    # Clip strand_bias to [0,1]
    df = pd.DataFrame(rows).clip(lower=0)

    y = pd.Series([1] * n + [0] * n, name="label")

    # Interleave donors so each donor has both classes (required for valid LOOCV)
    donor_ids = pd.Series(
        ["donor_A" if i % 2 == 0 else "donor_B" for i in range(2 * n)]
    )

    return df, y, donor_ids


class TestTrainLoocv:
    def test_runs_without_error(self):
        X, y, donors = _synthetic_data()
        model, auc = train_loocv(X, y, donors)
        assert model is not None
        assert 0.0 <= auc <= 1.0

    def test_auc_above_chance_on_separable_data(self):
        X, y, donors = _synthetic_data(n_per_class=100)
        _, auc = train_loocv(X, y, donors)
        assert auc > 0.6, f"Expected AUC > 0.6 on separable data, got {auc:.3f}"


class TestPredict:
    def test_output_shapes(self):
        X, y, donors = _synthetic_data()
        model, _ = train_loocv(X, y, donors)
        probs, labels = predict(model, X)
        assert probs.shape  == (len(y),)
        assert labels.shape == (len(y),)

    def test_probs_in_unit_interval(self):
        X, y, donors = _synthetic_data()
        model, _ = train_loocv(X, y, donors)
        probs, _ = predict(model, X)
        assert (probs >= 0.0).all()
        assert (probs <= 1.0).all()

    def test_labels_are_binary(self):
        X, y, donors = _synthetic_data()
        model, _ = train_loocv(X, y, donors)
        _, labels = predict(model, X)
        assert set(labels).issubset({0, 1})


class TestSaveLoad:
    def test_roundtrip(self, tmp_path):
        X, y, donors = _synthetic_data()
        model, _ = train_loocv(X, y, donors)

        model_path = tmp_path / "test_model.pkl"
        save_model(model, model_path)

        loaded = load_model(model_path)
        probs_orig,   _ = predict(model,  X)
        probs_loaded, _ = predict(loaded, X)

        np.testing.assert_array_almost_equal(probs_orig, probs_loaded, decimal=6)
