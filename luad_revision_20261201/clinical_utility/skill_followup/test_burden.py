"""Decision value after a hypothetical per-assay disutility, with paired resampling."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
UTILITY = HERE.parent
sys.path.insert(0, str(UTILITY))
from decision import HORIZON, RIDGE, REV, cohort_inputs, digest, resample_weights
from recalibrated import local_analysis as local
from recalibrated.fresh import grenoble

BURDENS = (0., .01, .02, .05)
NO_ASSAY = ("clinical", "all", "none")


def summarize(name, gains, fractions, anchors):
    scenarios, limits = [], []
    for strategy in ("selective", "universal"):
        for reference in (*NO_ASSAY, "universal") if strategy == "selective" else NO_ASSAY:
            difference = gains[strategy] - gains[reference]
            np.testing.assert_allclose(100 * difference[0], anchors.loc[strategy] - anchors.loc[reference],
                                       atol=1e-10, rtol=0)
            extra_tests = fractions[strategy] - fractions[reference]
            for cost in BURDENS:
                adjusted = 100 * (difference - cost * extra_tests)
                valid = np.isfinite(adjusted[1:])
                low, high = np.quantile(adjusted[1:][valid], [.025, .975])
                scenarios.append(dict(cohort=name, strategy=strategy, reference=reference, burden_per_test=cost,
                                      net_benefit_difference_per_100=adjusted[0], low=low, high=high,
                                      valid_bootstrap=int(valid.sum()), total_bootstrap=len(valid)))
            if reference in NO_ASSAY:
                limit = difference[0] / extra_tests[0]
                limits.append(dict(cohort=name, strategy=strategy, reference=reference,
                                   tests_per_100=100*extra_tests[0], unadjusted_difference_per_100=100*difference[0],
                                   break_even_burden_per_test=limit,
                                   tests_per_net_true_positive=1/limit if limit>0 else np.nan))
    return scenarios, limits


def local_inputs(name, data):
    n = len(data)
    rng = np.random.default_rng(np.random.SeedSequence([local.FOLD_SEED, int(name.split()[0][3:])]))
    weights = np.vstack([np.ones((1,n),dtype=int), resample_weights(n, rng, local.REPEATS)])
    folds = local.fold_ids(name, data.index)
    risks, _ = local.updated_risks(name, data, weights, folds)
    assert all(np.isfinite(r).all() for r in risks.values())
    tested, choices = local.strategies(risks)
    survival = local.Followup(data.os_time_months.to_numpy(),data.os_event.to_numpy())
    gains = {s:survival.risk_and_benefit(weights, mask)[1] for s,mask in choices.items()}
    fractions = {s:np.zeros(len(weights)) for s in NO_ASSAY}
    fractions.update(selective=(tested * weights).sum(axis=1)/n, universal=np.ones(len(weights)))
    return gains, fractions


def france_inputs(raw, matrix, cohorts):
    fits = REV/"ablation/results"
    coefs = pd.read_csv(fits/"coefficients.csv").query("model in ['clinical', @RIDGE]")
    baseline = pd.read_csv(fits/"baselines.csv").set_index("model").loc[["clinical",RIDGE]]
    assert digest(matrix) == grenoble.MATRIX_SHA
    genes = set(coefs.term) - set(grenoble.CLINICAL)
    clinical, expr, *_ = grenoble.read_target(matrix,raw/"公共数据",genes)
    data = grenoble.predict(clinical,expr,coefs,baseline).rename(columns={RIDGE:"ridge"}).join(clinical)
    donors = pd.concat([d for _,d in cohorts],verify_integrity=True)
    rng = np.random.default_rng(grenoble.SEED)
    donor_draws = np.concatenate([resample_weights(len(d),rng,grenoble.REPEATS) for _,d in cohorts],axis=1)
    donor_weights = np.vstack([np.ones((1,len(donors)),dtype=int),donor_draws])
    n = len(data)
    w = np.vstack([np.ones((1,n),dtype=int),resample_weights(n,rng,grenoble.REPEATS)])
    factors = grenoble.factors(donors,donor_weights)
    _, masks, tested = grenoble.policy(data,factors)
    dead = (data.os_time_months.le(HORIZON) & data.os_event.eq(1)).to_numpy()
    assert (dead | data.os_time_months.gt(HORIZON).to_numpy()).all()
    outcome_gain = np.where(dead, 1., -local.THRESHOLD/(1-local.THRESHOLD))
    gains = {s: ((w * mask) @ outcome_gain) / n for s, mask in masks.items()}
    fractions = {s:np.zeros(len(w)) for s in NO_ASSAY}
    fractions.update(selective=(tested*w).sum(axis=1)/n, universal=np.ones(len(w)))
    return gains, fractions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["raw-run","sweden","france"]:
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--out",type=Path,default=HERE/"results")
    args = parser.parse_args()
    cohorts = list(cohort_inputs(args.raw_run,args.sweden,REV/"ablation/results"))
    root = UTILITY/"recalibrated"
    old = pd.read_csv(root/"results/local_net_benefit.csv").query("evaluation=='crossfit' and reference=='absolute'")
    french = pd.read_csv(root/"fresh/results/net_benefit.csv").query("baseline=='updated' and reference=='absolute'")
    scenarios, limits = [], []
    for name, data in cohorts:
        anchors = old.loc[old.cohort.eq(name)].set_index("strategy").estimate_per_100
        rows, thresholds = summarize(name,*local_inputs(name,data),anchors)
        scenarios.extend(rows)
        limits.extend(thresholds)
    rows, thresholds = summarize("GSE30219",*france_inputs(args.raw_run,args.france,cohorts),
                                 french.set_index("strategy").per_100)
    scenarios.extend(rows)
    limits.extend(thresholds)
    args.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(scenarios).to_csv(args.out/"burden_scenarios.csv",index=False)
    pd.DataFrame(limits).to_csv(args.out/"burden_break_even.csv",index=False)


if __name__ == "__main__":
    main()
