"""Audit single-profile prediction on the deposited GPL570 RMA scale (Table S14).

Python 3.11; numpy, pandas and scipy. See README.md for input paths.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
REVISION = HERE.parents[2]
RESULTS = REVISION / "clinical_utility/recalibrated/results"
sys.path.insert(0, str(REVISION / "clinical_utility/recalibrated"))
sys.path.insert(0, str(REVISION / "CTO_work/revision_stats"))
from historical_reference import (
    CLINICAL, MATRIX_SHA, digest, freeze_reference, load_series, matrix_rows,
    read_target, score, target_clinical,
)
from predict_ridge import MODEL, predict_ridge


def metrics(cases, risk):
    # Status is known at 36 months for every included target patient.
    d = cases.sum()
    auc = (rankdata(risk)[cases].sum() - d * (d + 1) / 2) / (d * (~cases).sum())
    return {"mean_risk": np.mean(risk), "brier": np.mean((risk - cases) ** 2), "auc": auc}


def compare(args):
    reference = pd.read_csv(RESULTS / "canadian_probe_reference.csv").set_index("symbol")
    assert len(reference) == 50 and reference.index.is_unique and reference.probe.is_unique
    donor, _, rebuilt = freeze_reference(args.raw_root, reference.index.to_list())
    pd.testing.assert_frame_equal(reference, rebuilt, check_names=False, atol=1e-12, rtol=0)
    fit = REVISION / "ablation/results"
    coef = pd.read_csv(fit / "coefficients.csv").query("model == @MODEL")
    hazard = pd.read_csv(fit / "baselines.csv").set_index("model").loc[[MODEL], "cumulative_baseline_hazard"]
    previous = pd.read_csv(RESULTS / "historical_counts.csv").query("strategy == 'universal'").set_index("country")
    previous_changes = pd.read_csv(RESULTS / "historical_expression_only.csv").query("strategy == 'universal'").set_index("country")
    checks, performance = [], []
    for country, path, checksum in [
        ("Sweden", args.sweden, MATRIX_SHA),
        ("France", args.france, "c587ad74755691a6084d0d8fc57213e88e44cc98bce7ac910b89cc0b88bacc42"),
    ]:
        assert digest(path) == checksum, f"Series matrix differs from release: {country}"
        probe_data, meta = matrix_rows(path, set(reference.probe))
        target = target_clinical(meta, country)
        assert donor.index.intersection(target.index).empty
        values = probe_data.loc[reference.probe, target.index].set_axis(reference.index)
        singles = np.array([
            predict_ridge(values[sample], reference["mean"], reference.sd, row.age, row.male, row.stage_ii)
            for sample, row in target[CLINICAL].iterrows()
        ])
        together = -np.expm1(-score(target, values, reference, coef, hazard)[MODEL].to_numpy())
        discrepancy = np.max(np.abs(singles - together))
        np.testing.assert_allclose(singles, together, atol=1e-12, rtol=0)
        # Baseline update is shared across all three arms. It is distinct
        # from the original TCGA baseline used by the released scoring function.
        anchor = previous.loc[country]
        multiplier = float(anchor.canadian_molecular_multiplier)
        fixed = -np.expm1(multiplier * np.log1p(-singles))
        np.testing.assert_allclose(fixed.mean(), anchor.mean_molecular_risk, atol=1e-12, rtol=0)
        if country == "Sweden":
            _, adaptive_values, _ = load_series(path, args.raw_root / "公共数据")
        else:
            _, adaptive_values, *_ = read_target(path, args.raw_root / "公共数据", set(reference.index))

        def adaptive_scale(expression):
            expression = expression.loc[reference.index, target.index]
            target_reference = pd.DataFrame({"mean": expression.mean(axis=1), "sd": expression.std(axis=1)})
            cumulative_hazard = score(target, expression, target_reference, coef, hazard)[MODEL].to_numpy()
            return -np.expm1(-multiplier * cumulative_hazard)

        adaptive = adaptive_scale(adaptive_values)
        fixed_probe_only = adaptive_scale(values)
        cases = (target.os_event.eq(1) & target.os_time_months.le(36)).to_numpy()
        assert (cases | target.os_time_months.gt(36).to_numpy()).all()
        assert len(cases) == anchor.n and cases.sum() == anchor.deaths
        for label, risk in [("target probes and scale", adaptive),
                            ("Canadian probes, target scale", fixed_probe_only),
                            ("Canadian probes and scale", fixed)]:
            summary = metrics(cases, risk)
            summary.update(country=country, method=label, n=len(target), deaths=int(cases.sum()),
                           referred_at_20_percent=int((risk >= .20).sum()))
            performance.append(summary)
        changes = int(np.sum((fixed >= .20) != (adaptive >= .20)))
        assert changes == previous_changes.at[country, "reference_discordant"]
        checks.append(dict(
            country=country, cases_scored_individually=len(singles),
            max_abs_difference_single_vs_vectorized_TCGA_risk=discrepancy,
            donor_baseline_multiplier=multiplier,
            median_abs_change_fixed_vs_adaptive_risk=np.median(np.abs(fixed - adaptive)),
            p90_abs_change_fixed_vs_adaptive_risk=np.quantile(np.abs(fixed - adaptive), .90),
            changes_at_20_percent_fixed_vs_adaptive=changes,
        ))
    return pd.DataFrame(checks), pd.DataFrame(performance)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-root", required=True, type=Path, help="Root with public and processed Canadian inputs")
    parser.add_argument("--sweden", required=True, type=Path, help="GSE37745 deposited series matrix .txt.gz")
    parser.add_argument("--france", required=True, type=Path, help="GSE30219 deposited series matrix .txt.gz")
    parser.add_argument("--out", default=HERE, type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    checks, performance = compare(args)
    checks.to_csv(args.out / "single_profile_checks.csv", index=False)
    performance.to_csv(args.out / "fixed_reference_performance.csv", index=False)
    print(checks.to_string(index=False))
    print(performance.to_string(index=False))
