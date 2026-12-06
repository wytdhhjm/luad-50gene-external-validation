"""Apply the manuscript's fixed assessment capacity to the pathology comparison."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FOLLOWUP = HERE.parent / "clinical_utility/skill_followup"
sys.path.insert(0, str(FOLLOWUP))
from capacity import analysis


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", required=True, type=Path)
    parser.add_argument("--out", default=HERE / "results/capacity.csv", type=Path)
    args = parser.parse_args()
    predictions = pd.read_csv(args.predictions)
    prior = pd.read_csv(FOLLOWUP / "results/capacity_summary.csv").set_index("cohort")
    targets = {"GSE68465 external": 165, "GSE50081": 127, "GSE30219": 84}
    if predictions.groupby("cohort", dropna=False).size().to_dict() != targets:
        raise ValueError("Expected every paired external patient in the three pathology cohorts.")
    output = []
    for cohort, frame in predictions.groupby("cohort", sort=False):
        frame = frame.set_index("sample_id", verify_integrity=True).sort_index()
        old = frame.rename(columns={"frozen_clinical": "clinical", "frozen_genes": "ridge"})
        anchor = analysis(cohort, old)[0]
        for col in ("n", "k", "retained", "difference_per_100"):
            np.testing.assert_allclose(anchor[col], prior.loc[cohort, col], atol=1e-9, rtol=0)
        new = frame.rename(columns={"tn": "clinical", "tn_genes": "ridge"})
        summary, diagnostics, _ = analysis(cohort, new)
        if cohort == "GSE30219":
            before, after = diagnostics
            assert not before["selected_early_censored"] and not after["selected_early_censored"]
            np.testing.assert_allclose(
                summary["difference_per_100"],
                100 * (after["selected_observed_deaths"] - before["selected_observed_deaths"]) / len(frame))
        for model, diagnostic in zip(("tn", "tn_genes"), diagnostics):
            for col in ("selected_observed_deaths","selected_early_censored","selected_known_alive",
                        "estimated_selected_deaths","tied_at_boundary","tied_excluded"):
                summary[model + "_" + col] = diagnostic[col]
        output.append(summary)
    result = pd.DataFrame(output)
    assert len(result) == 3 and result.n.sum() == 376
    args.out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
