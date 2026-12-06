"""Bootstrap the change in risk prediction beyond T/N across a fixed mix of cohorts."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
sys.path.insert(0, str(REV / "pathology"))
from compare import TARGETS, bootstrap_scores, resample_weights, score_group
sys.path.insert(0, str(REV / "clinical_utility/skill_followup"))
from capacity import selected_case_yield, take_top


def yield_difference(frame, weights):
    """Select the highest-risk fifth, preserving the archived stable ID tiebreak."""
    n = len(frame)
    k = (n + 4) // 5
    yields = []
    for model in ("tn", "tn_genes"):
        order = np.lexsort((np.arange(n), -frame[model].to_numpy()))
        selected = take_top(weights, order, k)
        assert (selected.sum(axis=1) == k).all()
        yields.append(selected_case_yield(frame, selected))
    return 100 * (yields[1] - yields[0])


def run(predictions_path, output):
    output.mkdir(parents=True, exist_ok=True)
    predictions = pd.read_csv(predictions_path)
    if set(predictions.cohort) != set(TARGETS) or predictions.sample_id.duplicated().any():
        raise ValueError("The file must contain exactly the three disjoint pathology cohorts.")
    archived = pd.read_csv(REV / "pathology/results/performance.csv").set_index(["cohort", "model", "metric"])
    archived_flow = pd.read_csv(REV / "pathology/results/flow.csv").set_index("cohort")
    archived_capacity = pd.read_csv(REV / "pathology/results/capacity.csv").set_index("cohort")
    metrics = ("auc", "brier")
    models = ("tn", "tn_genes")
    counts, deaths, draws = {}, {}, {}
    reps, seed, batch = 10000, 20261202, 500
    generators = [np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(len(TARGETS))]
    for cohort, rng in zip(TARGETS, generators):
        frame = predictions[predictions.cohort.eq(cohort)].sort_values("sample_id")
        counts[cohort] = n = len(frame)
        deaths[cohort] = int((frame.os_event.eq(1) & frame.os_time_months.le(36)).sum())
        assert n == archived_flow.loc[cohort, "paired_TN"]
        assert deaths[cohort] == archived_flow.loc[cohort, "paired_TN_events_36m"]
        assert np.isfinite(frame[list(models) + ["os_time_months", "os_event"]]).all().all()
        assert frame[list(models)].apply(lambda series: series.between(0, 1).all()).all()
        point = bootstrap_scores(frame, np.ones((1, n), dtype=np.int32))
        for model in models:
            independent = score_group(frame, frame[model].to_numpy())
            for i, metric in enumerate(metrics):
                np.testing.assert_allclose(point[model, metric][0], independent[i], atol=1e-10, rtol=0)
                np.testing.assert_allclose(point[model, metric][0], archived.loc[(cohort, model, metric), "estimate"], atol=1e-10, rtol=0)
        samples = {metric: [point["tn_genes", metric] - point["tn", metric]] for metric in metrics}
        yield_key = "selected_deaths_per_100"
        capacity_point = yield_difference(frame, np.ones((1, n), dtype=np.int32))
        np.testing.assert_allclose(capacity_point[0], archived_capacity.loc[cohort, "difference_per_100"], atol=1e-10, rtol=0)
        samples[yield_key] = [capacity_point]
        for start in range(0, reps, batch):
            weights = resample_weights(n, rng, min(batch, reps - start))
            scores = bootstrap_scores(frame, weights)
            if start == 0:
                expanded = frame.iloc[np.repeat(np.arange(n), weights[0])]
                for model in models:
                    exact = score_group(expanded, expanded[model].to_numpy())
                    np.testing.assert_allclose([scores[model, m][0] for m in metrics], exact, atol=1e-10, rtol=0)
            for metric in metrics:
                samples[metric].append(scores["tn_genes", metric] - scores["tn", metric])
            samples[yield_key].append(yield_difference(frame, weights))
        for metric in samples:
            draws[cohort, metric] = np.concatenate(samples[metric])
            assert len(draws[cohort, metric]) == reps + 1 and np.isfinite(draws[cohort, metric]).all()

    records = []
    sets = {**{c: [c] for c in TARGETS}, "US and Canada": TARGETS[:2], "US, Canada and France": TARGETS}
    for label, cohorts in sets.items():
        sizes = np.array([counts[c] for c in cohorts])
        for metric in (*metrics, yield_key):
            values = np.average(np.stack([draws[c, metric] for c in cohorts]), axis=0, weights=sizes)
            lo, hi = np.quantile(values[1:], [0.025, 0.975])
            records.append(dict(population=label, metric=metric, n=int(sizes.sum()), deaths_36m=sum(deaths[c] for c in cohorts),
                                estimate=values[0], low=lo, high=hi, replicates=reps))
    pd.DataFrame(records).to_csv(output / "results.csv", index=False)
    provenance = dict(seed=seed, bootstrap_replicates=reps, cohort_order=TARGETS,
                      weights_as_counts=counts, input_sha256=hashlib.sha256(predictions_path.read_bytes()).hexdigest(),
                      denominator="combined sample size in the contributing cohorts",
                      separate_cohort_random_streams=True, max_allowed_point_error=1e-10,
                      original_reference="pathology/results/performance.csv")
    (output / "checks.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(pd.DataFrame(records).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    run(args.predictions, args.output)
