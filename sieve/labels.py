"""Ground-truth labeling for training data.

Labeling rule (from ROADMAP):
    Label 1 (true edit):    indel_fraction >= 0.05 AND control_fraction < 0.01
    Label 0 (artifact):     otherwise

Hard negatives: cross-sample negatives from loci predicted by the guide
RNA to be cut but showing no editing signal in ANY sample.
"""

from __future__ import annotations

import pandas as pd

EDIT_THRESHOLD    = 0.05   # ≥5% in edited sample
CONTROL_THRESHOLD = 0.01   # <1% in control


def assign_labels(
    df: pd.DataFrame,
    edit_col:   str = "indel_fraction",
    control_col: str = "control_fraction",
    edit_thresh: float   = EDIT_THRESHOLD,
    ctrl_thresh: float   = CONTROL_THRESHOLD,
) -> pd.Series:
    """Return a boolean Series: True = Label 1, False = Label 0."""
    is_edit  = df[edit_col]    >= edit_thresh
    not_ctrl = df[control_col] <  ctrl_thresh
    return (is_edit & not_ctrl).astype(int)


def compute_control_fraction(
    num_control: pd.Series,
    total_control: pd.Series,
) -> pd.Series:
    """Safe division: num_control / total_control, 0 where total == 0."""
    return num_control.where(total_control == 0, 0.0).where(
        total_control > 0,
        num_control / total_control.replace(0, float("nan"))
    ).fillna(0.0)
