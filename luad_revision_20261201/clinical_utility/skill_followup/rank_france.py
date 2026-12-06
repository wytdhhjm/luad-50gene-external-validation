"""Discrimination, risk and threshold decisions in the fixed French validation cohort."""
import argparse
import json
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
FRESH = HERE.parent / "recalibrated" / "fresh"
sys.path.insert(0, str(FRESH))
from grenoble import CLINICAL, HORIZON, MATRIX_SHA, REV, RIDGE, THRESHOLD, digest, predict, read_target

BOOTSTRAP_SEED = 20261201
REPLICATES = 5000


def pair_credits(probability, died):
    margin = probability[died, None] - probability[~died][None, :]
    return (margin > 0).astype(float) + .5 * (margin == 0)


def paired_interval(credits):
    """Paired DeLong U-statistic variance, with stratified patient bootstrap as a check."""
    difference = credits["ridge"] - credits["clinical"]
    deaths, survivors = difference.shape
    estimate = difference.mean()
    variance = difference.mean(axis=1).var(ddof=1) / deaths + difference.mean(axis=0).var(ddof=1) / survivors
    width = NormalDist().inv_cdf(.975) * np.sqrt(variance)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    cases = rng.multinomial(deaths, np.full(deaths, 1/deaths), REPLICATES)
    controls = rng.multinomial(survivors, np.full(survivors, 1/survivors), REPLICATES)
    boot = ((cases @ difference) * controls).sum(axis=1) / (deaths * survivors)
    low, high = np.quantile(boot, [.025, .975])
    return dict(cohort="GSE30219", deaths=deaths, survivors=survivors, auc_difference=estimate,
                delong_se=np.sqrt(variance), delong_low=estimate-width, delong_high=estimate+width,
                bootstrap_low=low, bootstrap_high=high, bootstrap_seed=BOOTSTRAP_SEED, replicates=REPLICATES)


def run(raw_run, matrix, results):
    fit = REV / "ablation" / "results"
    assert digest(matrix) == MATRIX_SHA
    coefficients = pd.read_csv(fit/"coefficients.csv").query("model in ['clinical', @RIDGE]")
    baselines = pd.read_csv(fit/"baselines.csv").set_index("model").loc[["clinical", RIDGE]]
    clinical, expression, *_ = read_target(matrix, raw_run/"公共数据", set(coefficients.term)-set(CLINICAL))
    raw = predict(clinical, expression, coefficients, baselines).rename(columns={RIDGE: "ridge"})
    multipliers = json.loads((FRESH/"results/source_checks.json").read_text())["baseline_multipliers"]
    died = (clinical.os_event.eq(1) & clinical.os_time_months.le(HORIZON)).to_numpy()
    assert len(died) == 84 and died.sum() == 25 and (died | clinical.os_time_months.gt(HORIZON).to_numpy()).all()
    performance = pd.read_csv(FRESH/"results/performance.csv").set_index(["baseline","strategy"])
    counts = pd.read_csv(FRESH/"results/classified.csv").set_index(["baseline","strategy"])
    rows, credits = [], {}
    for model in ["clinical", "ridge"]:
        original = raw[model].to_numpy()
        updated = -np.expm1(multipliers[model] * np.log1p(-original))
        original_credits = pair_credits(original, died)
        for baseline, risk in [("original", original), ("updated", updated)]:
            credit = pair_credits(risk, died)
            np.testing.assert_array_equal(credit, original_credits)
            auc = roc_auc_score(died, risk)
            np.testing.assert_allclose(auc, credit.mean(), atol=1e-14, rtol=0)
            brier = np.mean((risk-died)**2)
            flag = risk >= THRESHOLD
            reference = (baseline, "universal" if model == "ridge" else "clinical")
            np.testing.assert_allclose([brier,risk.mean()], performance.loc[reference,["brier","mean_predicted"]],
                                       atol=1e-12, rtol=0)
            assert flag.sum() == counts.loc[reference,"assessed"]
            rows.append(dict(cohort="GSE30219", model=model, baseline=baseline, n=len(risk), deaths=died.sum(),
                             pairs=credit.size, correct=(credit == 1).sum(), ties=(credit == .5).sum(),
                             incorrect=(credit == 0).sum(), auc=auc, mean_probability=risk.mean(),
                             brier=brier, flagged=flag.sum(), deaths_flagged=(died & flag).sum()))
        credits[model] = original_credits
    results.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(results/"rank_france_models.csv", index=False)
    pd.DataFrame([paired_interval(credits)]).to_csv(results/"rank_france_paired.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", type=Path, required=True)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=HERE/"results")
    args = parser.parse_args()
    run(args.raw_run, args.matrix, args.out)
