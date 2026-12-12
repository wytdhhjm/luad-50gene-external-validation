"""Exact paired three-year performance ranges for fixed predictions (Python 3.10+).

Only aggregate results are written. Outcome assignments vary within the same
person in both models. No model parameters are estimated from these inputs.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
import sys
from pathlib import Path

COHORTS = [
    ("GSE68465", "US"), ("GSE31210", "Japan"), ("GSE50081", "Canada"),
    ("GSE37745", "Sweden"), ("GSE30219", "France"),
    ("GSE72094", "Moffitt"), ("TRACERx", "TRACERx")
]


def midranks(x):
    order = sorted(range(len(x)), key=x.__getitem__)
    result = [0.0] * len(x)
    start = 1
    for _, group in itertools.groupby(order, key=x.__getitem__):
        indices = list(group)
        for i in indices:
            result[i] = start + (len(indices) - 1) / 2
        start += len(indices)
    return result


def assignment_bounds(a, b, y):
    """Returns separate lower and upper bounds for AUC and Brier differences.

    a = reference risk, b = candidate risk, y = 0 (alive), 1 (death) or None.
    For a fixed number k of additional deaths, sort each person's additive
    contribution. Divide the AUC rank-sum difference by cases times controls.
    """
    n = len(y)
    if len(a) != n or len(b) != n or not n:
        raise ValueError("Expected three non-empty, equally sized inputs")
    if any(v not in (None, 0, 1) for v in y):
        raise ValueError("Use 0, 1 or None for an unknown outcome")
    if any(not 0 <= v <= 1 for group in (a, b) for v in group):
        raise ValueError("Risks must be finite probabilities")
    deaths = y.count(1)
    if not deaths or not y.count(0):
        raise ValueError("Need a known case and a known control to bound the AUC")
    delta = [v - u for u, v in zip(midranks(a), midranks(b))]
    fixed_rank = math.fsum(d for d, state in zip(delta, y) if state == 1)
    unknown_rank = sorted(d for d, state in zip(delta, y) if state is None)
    low, high = math.inf, -math.inf
    low_sum = high_sum = fixed_rank
    for k in range(len(unknown_rank) + 1):
        if k:
            low_sum += unknown_rank[k-1]
            high_sum += unknown_rank[-k]
        d = deaths + k
        low = min(low, low_sum / (d * (n-d)))
        high = max(high, high_sum / (d * (n-d)))
    initial = math.fsum((q - (state or 0))**2 - (p - (state or 0))**2
                        for p, q, state in zip(a, b, y))
    changes = [2*(p-q) for p, q, state in zip(a, b, y) if state is None]
    return {
        "auc_min": low, "auc_max": high,
        "brier_min": (initial + math.fsum(min(0., v) for v in changes)) / n,
        "brier_max": (initial + math.fsum(max(0., v) for v in changes)) / n
    }


def boundary(risk, capacity):
    cut = sorted(risk, reverse=True)[capacity-1]
    certain = frozenset(i for i, x in enumerate(risk) if x > cut)
    tied = tuple(i for i, x in enumerate(risk) if x == cut)
    return certain, tied, capacity-len(certain)


def options(parts):
    certain, tied, pick = parts
    for selected in itertools.combinations(tied, pick):
        yield certain.union(selected)


def list_bounds(a, b, y, capacity):
    """Enumerate cutoff tie resolutions separately for each fixed list.

    Overlapping and jointly unselected records cancel. For each pair of lists
    the sharp minimum assigns unknown deaths only to the reference-only group.
    The maximum assigns them only to the candidate-only group.
    """
    if not 1 <= capacity <= len(y):
        raise ValueError("Invalid list size")
    clinical = boundary(a, capacity)
    combined = boundary(b, capacity)
    pairs = math.prod(math.comb(len(ties), need)
                      for _, ties, need in (clinical, combined))
    if pairs > 100000:
        raise ValueError("Too many cutoff tie resolutions to enumerate")
    counts = []
    for ca in options(clinical):
        for cb in options(combined):
            enter, leave = cb-ca, ca-cb
            e1 = sum(y[i] == 1 for i in enter)
            e0 = sum(y[i] == 1 for i in leave)
            u1 = sum(y[i] is None for i in enter)
            u0 = sum(y[i] is None for i in leave)
            counts.append((len(ca & cb), len(enter), e1, u1, e0, u0,
                           e1-e0-u0, e1-e0+u1))
    result = {"places": capacity, "list_pairs": pairs}
    for idx, key in enumerate(("shared", "exchanged", "enter_deaths", "enter_unknown",
                               "leave_deaths", "leave_unknown")):
        values = [row[idx] for row in counts]
        result[key+"_min"] = min(values)
        result[key+"_max"] = max(values)
    result["gain_min"] = min(row[6] for row in counts)
    result["gain_max"] = max(row[7] for row in counts)
    return result


def evaluate(path, cohort, capacity=None):
    a, b, y = [], [], []
    at_horizon = 0
    with Path(path).open("r", encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            t, d = float(row["os_time_months"]), float(row["os_event"])
            if not math.isfinite(t) or t < 0 or d not in (0, 1):
                raise ValueError("Invalid follow-up or death indicator")
            a.append(float(row["clinical"]))
            b.append(float(row["ridge"]))
            y.append(1 if d and t <= 36 else 0 if t >= 36 else None)
            at_horizon += int(t == 36 and not d)
    metrics = assignment_bounds(a, b, y)
    size = (len(y)+4)//5 if capacity is None else capacity
    counts = list_bounds(a, b, y, size)
    return {"cohort": cohort, "n": len(y), "observed_deaths": y.count(1),
            "unknown": y.count(None), "alive_last_seen_at_36": at_horizon,
            **{k: round(v, 10) for k, v in metrics.items()}, **counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--features", type=Path, help="Directory with seven *.features.csv files")
    group.add_argument("--example", action="store_true", help="Run the synthetic example")
    group.add_argument("--file", type=Path, help="Another CSV with the same four columns")
    args = parser.parse_args()
    if args.example:
        rows = [evaluate(Path(__file__).with_name("synthetic.csv"), "synthetic")]
    elif args.file:
        rows = [evaluate(args.file, "user")]
    else:
        rows = [evaluate(args.features/(key+".features.csv"), label) for key, label in COHORTS]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
