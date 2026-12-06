"""Paired, out-of-fold baseline updates of frozen three-year LUAD predictions.

Only aggregate CSV tables are written by default. Each bootstrap replicate
re-estimates clinical and molecular updates on matched patients in the other
four folds. Samples with the same original ID always share a fold.
"""
import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from decision import HORIZON, REV, cohort_inputs, resample_weights
from targeted import LOWER, THRESHOLD, UPPER

FOLD_SEED = 20261202
# Fixed in one block after the main split was evaluated. All are reported.
SENSITIVITY_SEEDS = tuple(range(310001, 310021))
FOLDS = 5
REPEATS = 2000
MODELS = ["clinical", "ridge"]
STRATEGIES = ["clinical", "universal", "selective", "all", "none"]
CONTRASTS = [("selective", "clinical"), ("selective", "universal"),
             ("selective", "all"), ("selective", "none"),
             ("universal", "clinical"), ("universal", "all"), ("universal", "none")]


def fold_ids(cohort, ids, seed=FOLD_SEED):
    keys = [hashlib.sha256(f"{seed}|{cohort}|{i}".encode()).hexdigest() for i in ids]
    assert len(set(keys)) == len(ids)
    order = np.argsort(keys)
    folds = np.empty(len(ids), dtype=int)
    folds[order] = np.arange(len(ids)) % FOLDS + 1
    return folds


class Followup:
    """Group weighted patients at tied follow-up times, deaths before censoring."""

    def __init__(self, time, event):
        self.order = np.argsort(time, kind="stable")
        self.times, self.first = np.unique(time[self.order], return_index=True)
        self.event = event[self.order]
        self.before = self.times <= HORIZON
        self.support = time >= HORIZON

    def group(self, values):
        return np.add.reduceat(values, self.first, axis=1)

    def riskset(self, counts):
        return np.cumsum(counts[:, ::-1], axis=1)[:, ::-1]

    def increments(self, deaths, riskset):
        deaths = deaths[:, self.before]
        at_risk = riskset[:, self.before]
        return np.divide(deaths, at_risk, out=np.zeros_like(deaths, dtype=float),
                         where=at_risk > 0)

    def update(self, weights, original_hazard):
        ordered = weights[:, self.order]
        death_counts = self.group(ordered * self.event)
        exposure = self.group(ordered * original_hazard[self.order])
        scale = self.increments(death_counts, self.riskset(exposure)).sum(axis=1)
        scale[weights[:, self.support].sum(axis=1) == 0] = np.nan
        return scale

    def risk_and_benefit(self, weights, flag):
        selected = weights * flag
        count = selected.sum(axis=1)
        ordered = selected[:, self.order]
        death_counts = self.group(ordered * self.event)
        riskset = self.riskset(self.group(ordered))
        survival = np.prod(1 - self.increments(death_counts, riskset), axis=1)
        supported = (selected[:, self.support].sum(axis=1) > 0) | (survival == 0)
        risk = np.where(supported, 1 - survival, np.nan)
        gain = risk - (1 - risk) * THRESHOLD / (1 - THRESHOLD)
        benefit = np.where(count == 0, 0, gain * count / weights.sum(axis=1))
        return risk, benefit


def n_event(time, event):
    return int(np.sum((time <= HORIZON) & (event == 1)))


def updated_risks(cohort, data, weights, folds):
    time = data.os_time_months.to_numpy()
    event = data.os_event.to_numpy()
    risks = {m: np.full(weights.shape, np.nan) for m in MODELS}
    records = []
    for fold in range(1, FOLDS + 1):
        held = folds == fold
        train = ~held
        follow = Followup(time[train], event[train])
        row = dict(cohort=cohort, fold=fold, train_n=int(train.sum()), test_n=int(held.sum()),
                   train_deaths_36m=n_event(time[train], event[train]),
                   test_deaths_36m=n_event(time[held], event[held]))
        for model in MODELS:
            h = -np.log1p(-data[model].to_numpy())
            assert np.isfinite(h).all() and (h > 0).all()
            scale = follow.update(weights[:, train], h[train])
            risks[model][:, held] = -np.expm1(-scale[:, None] * h[held])
            row[model + "_scale"] = scale[0]
            row[model + "_n_invalid_bootstrap"] = int((~np.isfinite(scale[1:])).sum())
        records.append(row)
    return risks, records


def strategies(risks):
    clinical, ridge = (risks[m] for m in MODELS)
    tested = (clinical >= LOWER) & (clinical <= UPPER)
    selected = {"clinical": clinical >= THRESHOLD, "universal": ridge >= THRESHOLD,
                "selective": np.where(tested, ridge, clinical) >= THRESHOLD,
                "all": np.ones_like(clinical, dtype=bool),
                "none": np.zeros_like(clinical, dtype=bool)}
    return tested, selected


def interval_row(cohort, evaluation, strategy, reference, values):
    values = 100 * np.asarray(values)
    finite = np.isfinite(values[1:])
    assert np.isfinite(values[0])
    low, high = np.quantile(values[1:][finite], [.025, .975]) if finite.any() else (np.nan, np.nan)
    return dict(cohort=cohort, evaluation=evaluation, strategy=strategy, reference=reference,
                estimate_per_100=values[0], low_per_100=low, high_per_100=high,
                n_bootstrap=len(finite), n_valid=int(finite.sum()))


def movement_rows(cohort, evaluation, reference, strategy, source, target, time, event):
    group = {"up": ~source & target, "down": source & ~target,
             "both_above": source & target, "both_below": ~source & ~target}
    died = (time <= HORIZON) & (event == 1)
    early_censor = (time <= HORIZON) & (event == 0)
    return [dict(cohort=cohort, evaluation=evaluation, reference=reference,
                 strategy=strategy, movement=key, n=int(mask.sum()),
                 observed_deaths_36m=int((mask & died).sum()),
                 censored_by_36m=int((mask & early_censor).sum()),
                 known_alive_36m=int((mask & ~died & ~early_censor).sum()))
            for key, mask in group.items()]


def split_sensitivity(cohort, data, follow):
    """Point estimates for each alternate partition of exactly the same patients."""
    one = np.ones((1, len(data)), dtype=int)
    rows = []
    for seed in SENSITIVITY_SEEDS:
        folds = fold_ids(cohort, data.index, seed)
        risks, _ = updated_risks(cohort, data, one, folds)
        assert all(np.isfinite(v).all() for v in risks.values())
        tested, flags = strategies(risks)
        nb = {s: 100 * follow.risk_and_benefit(one, flag)[1][0] for s, flag in flags.items()}
        rows.append(dict(cohort=cohort, split_seed=seed, n=len(data), tested=int(tested.sum()),
                         assessments_clinical=int(flags["clinical"].sum()),
                         assessments_selective=int(flags["selective"].sum()),
                         assessments_universal=int(flags["universal"].sum()),
                         clinical_nb_per_100=nb["clinical"], selective_nb_per_100=nb["selective"],
                         universal_nb_per_100=nb["universal"], all_nb_per_100=nb["all"],
                         selective_minus_clinical_per_100=nb["selective"]-nb["clinical"],
                         selective_minus_universal_per_100=nb["selective"]-nb["universal"]))
    return rows


def analyze(cohort, data, repeats):
    assert data.index.is_unique and data.index.is_monotonic_increasing
    n = len(data)
    time = data.os_time_months.to_numpy()
    event = data.os_event.to_numpy()
    follow = Followup(time, event)
    folds = fold_ids(cohort, data.index)
    rng = np.random.default_rng(np.random.SeedSequence([FOLD_SEED, int(cohort.split()[0][3:])]))
    weights = np.vstack([np.ones((1, n), dtype=int), resample_weights(n, rng, repeats)])
    raw = {m: data[m].to_numpy()[None, :] for m in MODELS}
    updated, fold_stats = updated_risks(cohort, data, weights, folds)
    output = {"folds": fold_stats, "split_sensitivity": split_sensitivity(cohort, data, follow),
              "net_benefit": [], "calibration": [],
              "decisions": [], "reclassification": []}
    all_values, all_flags = {}, {}
    for evaluation, risks in [("frozen", raw), ("crossfit", updated)]:
        tested, flags = strategies(risks)
        valid = {m: np.isfinite(risks[m]).all(axis=1) for m in MODELS}
        km, _ = follow.risk_and_benefit(weights[:1], np.ones(n, dtype=bool))
        for m in MODELS:
            output["calibration"].append(dict(cohort=cohort, evaluation=evaluation, model=m, n=n,
                    events_36m=n_event(time, event), observed_km_risk=km[0],
                    mean_risk=risks[m][0].mean(), mean_risk_minus_observed=risks[m][0].mean()-km[0]))
        values = {}
        for strategy, flag in flags.items():
            _, nb = follow.risk_and_benefit(weights, flag)
            if evaluation == "crossfit":
                if strategy == "clinical":
                    nb[~valid["clinical"]] = np.nan
                if strategy == "universal":
                    nb[~valid["ridge"]] = np.nan
                if strategy == "selective":
                    nb[~(valid["clinical"] & valid["ridge"])] = np.nan
            values[strategy] = nb
            output["net_benefit"].append(interval_row(cohort, evaluation, strategy, "absolute", nb))
        for s, ref in CONTRASTS:
            output["net_benefit"].append(interval_row(cohort, evaluation, s, ref, values[s]-values[ref]))
        for s, ref in [("selective", "clinical"), ("universal", "clinical"), ("selective", "universal")]:
            output["reclassification"] += movement_rows(cohort, evaluation, ref, s, flags[ref][0],
                                                         flags[s][0], time, event)
        output["decisions"].append(dict(cohort=cohort, evaluation=evaluation, n=n, tested=int(tested[0].sum()),
               assessments_clinical=int(flags["clinical"][0].sum()),
               assessments_selective=int(flags["selective"][0].sum()),
               assessments_universal=int(flags["universal"][0].sum()),
               different_from_universal=int((flags["selective"][0] != flags["universal"][0]).sum())))
        all_flags[evaluation] = flags
        all_values[evaluation] = values
    for s in ["clinical", "universal", "selective"]:
        delta = all_values["crossfit"][s] - all_values["frozen"][s]
        output["net_benefit"].append(interval_row(cohort, "crossfit_minus_frozen", s, "absolute", delta))
        output["reclassification"] += movement_rows(cohort, "crossfit_minus_frozen", "frozen_" + s,
                            "crossfit_" + s, all_flags["frozen"][s][0], all_flags["crossfit"][s][0], time, event)
    for s, ref in CONTRASTS:
        delta = ((all_values["crossfit"][s] - all_values["crossfit"][ref]) -
                 (all_values["frozen"][s] - all_values["frozen"][ref]))
        output["net_benefit"].append(interval_row(cohort, "crossfit_minus_frozen", s, ref, delta))
    verification = pd.DataFrame(dict(cohort=cohort, sample_id=data.index, fold=folds, time=time, event=event,
                        clinical=raw["clinical"][0], ridge=raw["ridge"][0],
                        clinical_oof=updated["clinical"][0], ridge_oof=updated["ridge"][0]))
    return output, verification


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", type=Path, required=True)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--fit-dir", type=Path, default=REV/"ablation/results")
    parser.add_argument("--out", type=Path, default=HERE/"results")
    parser.add_argument("--verification-input", type=Path, help="Optional temporary individual table for independent checking.")
    parser.add_argument("--repeats", type=int, default=REPEATS)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    summaries, verification = {}, []
    old = pd.read_csv(HERE.parent/"results/targeted_net_benefit.csv").set_index(["cohort","strategy","reference"])
    for cohort, data in cohort_inputs(args.raw_run, args.matrix, args.fit_dir):
        rows, patients = analyze(cohort, data, args.repeats)
        for key, items in rows.items():
            summaries.setdefault(key, []).extend(items)
        for row in rows["net_benefit"]:
            key = (cohort, row["strategy"], row["reference"])
            if row["evaluation"] == "frozen" and key in old.index:
                np.testing.assert_allclose(row["estimate_per_100"], old.loc[key, "estimate_per_100"], atol=1e-12)
        verification.append(patients)
    args.out.mkdir(parents=True, exist_ok=True)
    for key, items in summaries.items():
        pd.DataFrame(items).to_csv(args.out/f"local_{key}.csv", index=False)
    if args.verification_input:
        pd.concat(verification, ignore_index=True).to_csv(args.verification_input, index=False)


if __name__ == "__main__":
    main()
