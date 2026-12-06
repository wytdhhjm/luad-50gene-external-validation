"""Recalculate the S6C paired contrasts and extract the S5E calibration slopes."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, t


HERE = Path(__file__).resolve().parent
ORIGINAL = ["GSE68465 external", "GSE31210", "GSE50081"]
COUNTRIES = dict(zip(ORIGINAL + ["GSE37745"], ["US", "Japan", "Canada", "Sweden"]))


def pool(effects, standard_errors):
    variances = standard_errors**2
    fixed_weights = 1 / variances
    fixed_mean = np.average(effects, weights=fixed_weights)
    k = len(effects)
    q = np.sum(fixed_weights * (effects - fixed_mean)**2)
    denominator = fixed_weights.sum() - np.sum(fixed_weights**2) / fixed_weights.sum()
    tau2 = max(0, (q - (k - 1)) / denominator)
    weights = 1 / (variances + tau2)
    mean = np.average(effects, weights=weights)
    variance_mean = 1 / weights.sum()
    residual = np.sum(weights * (effects - mean)**2)
    multiplier = max(1, residual / (k - 1))
    ci_width = t.ppf(0.975, k - 1) * np.sqrt(multiplier * variance_mean)
    pi_width = t.ppf(0.975, k - 2) * np.sqrt(variance_mean + tau2)
    return dict(k=k, estimate=mean, mkh_df=k - 1, mkh_low=mean-ci_width,
                mkh_high=mean+ci_width, pi_df=k - 2, pi_low=mean-pi_width,
                pi_high=mean+pi_width, tau2=tau2, i2_percent=100*max(0, (q-k+1)/q),
                mkh_multiplier=multiplier)


def check_swedish_slope(revision, matrix, public, expected):
    from statsmodels.duration.hazard_regression import PHReg
    sys.path.insert(0, str(revision / "external"))
    from validate import MATRIX_SHA, digest, load_series, predict

    assert digest(matrix) == MATRIX_SHA
    patients, expression, _ = load_series(matrix, public)
    results = revision / "replay/aggregate_results"
    beta = pd.read_csv(results / "model_coefficients_complete.csv")
    h0 = pd.read_csv(results / "model_baselines.csv").set_index("model")
    risks, _ = predict(patients, expression, {}, beta[beta.model.eq("top50")], h0)
    log_hazard = np.log(-np.log1p(-np.clip(risks.top50, 1e-8, 1-1e-8)))
    death = (risks.os_time_months <= 36) & risks.os_event.eq(1)
    fit = PHReg(risks.os_time_months.clip(upper=36), log_hazard,
                status=death.astype(int), ties="efron").fit(disp=0)
    recovered = fit.params[0] + np.array([0, -1.96, 1.96]) * fit.bse[0]
    np.testing.assert_allclose(recovered, expected, rtol=0, atol=1e-8)
    print("Swedish unpenalised slope and interval verified from the public array matrix:", recovered)


def main(output, sweden, public):
    revision = HERE.parents[2]
    results = revision / "ablation/results"
    archived = pd.read_csv(results / "pooled_contrasts.csv")
    contrasts = pd.read_csv(results / "contrasts.csv")
    cohort_rows, pooled_rows = [], []
    for reference in ["clinical", "ranked50_ordinary"]:
        for metric in ["brier", "auc"]:
            key = dict(model="ranked50_ridge", reference=reference, metric=metric)
            match = (contrasts[list(key)] == pd.Series(key)).all(axis=1)
            rows = contrasts.loc[match].set_index("cohort").loc[ORIGINAL].reset_index()
            errors = rows.se.to_numpy()
            effects = rows.estimate.to_numpy()
            assert len(effects) == 3 and np.all(errors > 0)
            # Within-cohort intervals were calculated by the released influence-function analysis.
            np.testing.assert_allclose(rows.low, effects - norm.ppf(0.975)*errors, atol=1e-11, rtol=0)
            np.testing.assert_allclose(rows.high, effects + norm.ppf(0.975)*errors, atol=1e-11, rtol=0)
            rows["cohort"] = rows["cohort"].map(COUNTRIES)
            cohort_rows.append(rows)
            summary = pool(effects, errors)
            check = ["estimate", "mkh_low", "mkh_high", "tau2", "mkh_multiplier"]
            record = archived.loc[(archived[list(key)] == pd.Series(key)).all(axis=1), check]
            assert len(record) == 1
            np.testing.assert_allclose([summary[field] for field in check], record.iloc[0],
                                       rtol=0, atol=1e-11)
            pooled_rows.append({**key, **summary})

    models = ["ranked50_ordinary", "ranked50_ridge"]
    core = pd.read_csv(results / "core_performance.csv")
    slopes = core.loc[core.model.isin(models) & core.cohort.isin(COUNTRIES),
                      ["cohort", "model", "n", "slope", "slope_low", "slope_high"]].copy()
    assert len(slopes) == 8 and not slopes.duplicated(["cohort", "model"]).any()
    slopes["cohort"] = slopes["cohort"].map(COUNTRIES)
    original = pd.read_csv(revision / "replay/aggregate_results/performance_main.csv")
    original = original.loc[original.model.eq("top50") & original.cohort.isin(ORIGINAL)].copy()
    original["cohort"] = original["cohort"].map(COUNTRIES)
    fields = ["slope", "slope_low", "slope_high"]
    indexed = slopes.set_index(["cohort", "model"])
    for row in original.itertuples():
        np.testing.assert_allclose(indexed.loc[(row.cohort, models[0]), fields],
                                   [getattr(row, x) for x in fields], rtol=0, atol=1e-8)
    ridge = pd.read_csv(revision / "CTO_work/revision_stats/calibration.csv").set_index("cohort")
    for country in COUNTRIES.values():
        np.testing.assert_allclose(indexed.loc[(country, models[1]), fields],
                                   ridge.loc[country, fields], rtol=0, atol=1e-8)
    if sweden is not None:
        check_swedish_slope(revision, sweden, public, indexed.loc[("Sweden", models[0]), fields])

    output.mkdir(exist_ok=True, parents=True)
    pd.concat(cohort_rows).to_csv(output / "cohort_contrasts.csv", index=False)
    pd.DataFrame(pooled_rows).to_csv(output / "pooled_intervals.csv", index=False)
    slopes.to_csv(output / "external_slopes.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--sweden", type=Path, help="Optional GSE37745 series matrix for a patient-based refit")
    parser.add_argument("--public", type=Path, help="Restored public input directory containing platforms/")
    args = parser.parse_args()
    if (args.sweden is None) != (args.public is None):
        parser.error("--sweden and --public must be supplied together")
    main(args.out, args.sweden, args.public)
