"""Contract tests for the labeling module.

Verifies the (edited_frac, control_frac) → label mapping exactly.
"""

from __future__ import annotations

import pandas as pd
import pytest

from sieve.labels import assign_labels, EDIT_THRESHOLD, CONTROL_THRESHOLD


def _df(edit: list[float], ctrl: list[float]) -> pd.DataFrame:
    return pd.DataFrame({"indel_fraction": edit, "control_fraction": ctrl})


class TestAssignLabels:
    @pytest.mark.parametrize("edit,ctrl,expected_label", [
        (0.08, 0.005, 1),   # clearly edited, low control → Label 1
        (0.08, 0.02,  0),   # edited fraction high but control too high → Label 0
        (0.03, 0.005, 0),   # edit fraction below threshold → Label 0
        (0.05, 0.009, 1),   # exactly at thresholds → Label 1
        (0.05, 0.01,  0),   # control at threshold (not below) → Label 0
        (0.04, 0.009, 0),   # edit just below threshold → Label 0
        (0.0,  0.0,   0),   # no signal → Label 0
        (1.0,  0.0,   1),   # fully edited, no control → Label 1
    ])
    def test_label_contracts(self, edit, ctrl, expected_label):
        df     = _df([edit], [ctrl])
        labels = assign_labels(df)
        assert labels.iloc[0] == expected_label

    def test_vectorised(self):
        """All rows processed correctly in batch."""
        edits  = [0.08, 0.08, 0.03]
        ctrls  = [0.005, 0.02, 0.005]
        df     = _df(edits, ctrls)
        labels = assign_labels(df)
        assert list(labels) == [1, 0, 0]

    def test_thresholds_are_correct(self):
        assert EDIT_THRESHOLD    == 0.05
        assert CONTROL_THRESHOLD == 0.01
