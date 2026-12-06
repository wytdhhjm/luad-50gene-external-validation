"""Predict 36-month mortality with the released joint TCGA ridge model.

Run `python predict_ridge.py` for a synthetic, directly executable example.
Values must have the same mapped feature and expression-processing scale as
their reference (e.g., deposited RMA probe intensity or log2[TPM+1]).
This routine starts after platform annotation and upstream assay processing.
"""
from pathlib import Path

import numpy as np
import pandas as pd

FIT = Path(__file__).resolve().parents[2] / "ablation/results"
CLINICAL = ["age", "male", "stage_ii"]
MODEL = "ranked50_ridge"


def predict_ridge(expression, reference_mean, reference_sd, age, male, stage_ii, *, log2p1=False):
    """Use log2p1=True for nonnegative abundances with a log2(x+1)-scale reference.

    Leave False for inputs supplied on the deposited log/RMA measurement scale.
    Reference summaries are always on the final (pre-z-score) scale.
    """
    coefficient = pd.read_csv(FIT / "coefficients.csv").query("model == @MODEL").set_index("term").coefficient
    hazard = pd.read_csv(FIT / "baselines.csv").set_index("model").at[MODEL, "cumulative_baseline_hazard"]
    genes = coefficient.drop(CLINICAL)
    features = []
    for item in (expression, reference_mean, reference_sd):
        if not item.index.is_unique or not genes.index.isin(item.index).all():
            raise ValueError("Each input must contain one named measurement for all 50 model genes.")
        features.append(item.loc[genes.index].to_numpy(dtype=float))
    values, mean, sd = features
    if not np.isfinite(features).all() or not np.all(sd > 0):
        raise ValueError("Provide finite measurements, finite means and positive reference SDs.")
    if log2p1:
        if (values < 0).any():
            raise ValueError("Values must be nonnegative when requesting log2(x+1).")
        values = np.log1p(values) / np.log(2)
    if not np.isfinite(age) or age <= 0 or male not in (0, 1) or stage_ii not in (0, 1):
        raise ValueError("Age is in years; male and stage_ii must be binary.")
    eta = np.dot([age, male, stage_ii], coefficient.loc[CLINICAL]) + np.dot((values - mean)/sd, genes)
    return float(-np.expm1(-hazard * np.exp(eta)))


if __name__ == "__main__":
    # A synthetic profile at the 50 Canadian GPL570 probe means.
    path = FIT.parents[1] / "clinical_utility/recalibrated/results/canadian_probe_reference.csv"
    reference = pd.read_csv(path).set_index("symbol")
    example = reference["mean"].copy()
    risk = predict_ridge(example, reference["mean"], reference.sd, age=65, male=0, stage_ii=0)
    # Artificial inverse-transform demonstrates equivalence, not cross-assay calibration.
    linear = np.exp2(example) - 1
    from_linear = predict_ridge(linear, reference["mean"], reference.sd, 65, 0, 0, log2p1=True)
    np.testing.assert_allclose(risk, from_linear, rtol=0, atol=1e-12)
    print(f"{risk:.8f}")
