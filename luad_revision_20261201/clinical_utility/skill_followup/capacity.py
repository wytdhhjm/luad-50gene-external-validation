"""Compare frozen rankings at a fixed capacity of ceil(n/5) assessments.

Each paired patient bootstrap sample has the original cohort size. Within each
draw, order resampled copies by descending prediction, ascending original
sample ID and then copy order. Take exactly k copies from the start of that
list. Repeated copies are bootstrap frequency weights. Both strategies use
identical draws and the same ID tie-break. Risks and expression preprocessing
remain frozen. An opposite ID ordering checks boundary ties in the point
estimates. No other assessment capacity is examined.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
UTILITY = HERE.parent
sys.path.insert(0, str(UTILITY))
from decision import CLINICAL, HORIZON, REV, RIDGE, cohort_inputs, digest, net_benefit, predict, resample_weights
from recalibrated.fresh.grenoble import MATRIX_SHA as FRANCE_SHA, read_target

N_BOOT = 2000
CAPACITY_DENOMINATOR = 5
SEED = 628104


def france_input(raw, matrix, fit_dir):
    assert digest(matrix) == FRANCE_SHA
    coefs = pd.read_csv(fit_dir/"coefficients.csv")
    coefs = coefs[coefs.model.isin(["clinical", RIDGE])]
    base = pd.read_csv(fit_dir/"baselines.csv").set_index("model").loc[["clinical", RIDGE]]
    early, expr, *_ = read_target(matrix, raw/"公共数据", set(coefs.term) - set(CLINICAL))
    probabilities = predict(early, expr, coefs, base).rename(columns={RIDGE:"ridge"})
    data = probabilities.join(early[["os_time_months","os_event"]]).sort_index()
    anchor = pd.read_csv(UTILITY/"recalibrated/fresh/results/performance.csv")
    for name, strategy in [("clinical", "clinical"), ("ridge", "universal")]:
        exp = anchor.query("baseline == 'original' and strategy == @strategy").iloc[0]
        np.testing.assert_allclose(data[name].mean(), exp.mean_predicted, atol=1e-12, rtol=0)
    return data


def take_top(weights, order, k):
    """Select weighted copies up to k, allocating boundary copies until full."""
    ranked = weights[:, order]
    remaining = np.maximum(k - (ranked.cumsum(axis=1) - ranked), 0)
    selected = np.empty_like(weights)
    selected[:, order] = np.minimum(ranked, remaining)
    assert np.all(selected.sum(axis=1) == k)
    return selected


def selected_case_yield(frame, selected):
    """Per cohort member, P(selected)*[1 - KM survival at three years | selected]."""
    times = frame.os_time_months.to_numpy()
    event = frame.os_event.to_numpy()
    order = np.argsort(times, kind="stable")
    times, first = np.unique(times[order], return_index=True)
    freq = selected[:, order]
    observed = np.add.reduceat(freq, first, axis=1)
    deaths = np.add.reduceat(freq * event[order], first, axis=1)
    at_risk = observed[:, ::-1].cumsum(axis=1)[:, ::-1]
    before = times <= HORIZON
    denominator = at_risk[:, before]
    hazard = np.divide(deaths[:, before], denominator, out=np.zeros(denominator.shape), where=denominator > 0)
    survival = np.prod(1.0 - hazard, axis=1)
    has_support = (observed[:, times >= HORIZON].sum(axis=1) > 0) | (survival == 0)
    return np.where(has_support, selected.sum(axis=1)/len(frame) * (1 - survival), np.nan)


def analysis(cohort, data):
    assert data.index.is_unique and data.index.is_monotonic_increasing
    n = len(data)
    k = (n + CAPACITY_DENOMINATOR - 1)//CAPACITY_DENOMINATOR
    rng = np.random.default_rng(np.random.SeedSequence([SEED, int(cohort.split()[0][3:])]))
    weights = np.vstack([np.ones(n, dtype=int), resample_weights(n, rng, N_BOOT)])
    status_event = (data.os_event.eq(1) & data.os_time_months.le(HORIZON)).to_numpy()
    early_censor = (data.os_event.eq(0) & data.os_time_months.le(HORIZON)).to_numpy()
    both_yields, flags, diagnostics, reverse_yield = {}, {}, [], {}
    for model in ["clinical", "ridge"]:
        risk = data[model].to_numpy()
        order = np.lexsort((np.arange(n), -risk))
        selected = take_top(weights, order, k)
        point_mask = selected[0].astype(bool)
        case_yield = selected_case_yield(data, selected)
        assert np.isfinite(case_yield[0])
        # Independent reconstruction from the existing survival decision curve.
        nb, _ = net_benefit(data, point_mask, .2, weights[:1])
        np.testing.assert_allclose(case_yield[0], (nb[0] + .25*k/n)/1.25, atol=1e-12, rtol=0)
        if not early_censor.any():
            np.testing.assert_allclose(case_yield, (selected @ status_event)/n, atol=1e-12, rtol=0)
        alternative = take_top(weights[:1], np.lexsort((-np.arange(n), -risk)), k)
        reverse_yield[model] = selected_case_yield(data, alternative)[0]
        cutoff = risk[order[k-1]]
        at_boundary = risk == cutoff
        diagnostics.append(dict(cohort=cohort, model=model, n=n, k=k, score_at_cutoff=cutoff,
                                tied_at_boundary=int(at_boundary.sum()),
                                tied_selected=int((at_boundary & point_mask).sum()),
                                tied_excluded=int((at_boundary & ~point_mask).sum()),
                                selected_observed_deaths=int((point_mask & status_event).sum()),
                                selected_early_censored=int((point_mask & early_censor).sum()),
                                selected_known_alive=int((point_mask & ~(early_censor|status_event)).sum()),
                                estimated_selected_deaths=case_yield[0]*n,
                                estimated_deaths_per_100=100*case_yield[0]))
        flags[model] = point_mask
        both_yields[model] = case_yield
    difference = 100*(both_yields["ridge"] - both_yields["clinical"])
    valid = np.isfinite(difference[1:])
    lo,hi = np.quantile(difference[1:][valid],[.025,.975])
    switches = []
    for name,mask in [("enter_with_genes", flags["ridge"] & ~flags["clinical"]),
                      ("leave_with_genes", flags["clinical"] & ~flags["ridge"])]:
        switches.append(dict(cohort=cohort, direction=name, n=int(mask.sum()),
                             observed_deaths=int((mask & status_event).sum()),
                             early_censored=int((mask & early_censor).sum()),
                             known_alive=int((mask & ~(status_event|early_censor)).sum())))
    assert switches[0]["n"] == switches[1]["n"]
    summary = dict(cohort=cohort, n=n, k=k, retained=int((flags["clinical"] & flags["ridge"]).sum()),
                   switched_each_direction=switches[0]["n"], difference_per_100=difference[0],
                   lower_95=lo, upper_95=hi, n_bootstrap=N_BOOT, n_valid=int(valid.sum()),
                   reverse_id_difference_per_100=100*(reverse_yield["ridge"]-reverse_yield["clinical"]))
    return summary, diagnostics, switches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", required=True, type=Path)
    parser.add_argument("--sweden", required=True, type=Path)
    parser.add_argument("--france", required=True, type=Path)
    parser.add_argument("--out", type=Path, default=HERE/"results")
    args = parser.parse_args()
    fit_dir = REV/"ablation/results"
    cohorts = list(cohort_inputs(args.raw_run,args.sweden,fit_dir))
    cohorts.append(("GSE30219",france_input(args.raw_run,args.france,fit_dir)))
    summary, scores, movements = [], [], []
    for name, frame in cohorts:
        r, s, m = analysis(name, frame)
        summary.append(r)
        scores.extend(s)
        movements.extend(m)
    args.out.mkdir(parents=True,exist_ok=True)
    for suffix,rows in [("summary",summary),("models",scores),("movement",movements)]:
        pd.DataFrame(rows).to_csv(args.out/f"capacity_{suffix}.csv",index=False)
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == "__main__":
    main()
