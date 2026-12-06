"""Test the fixed 15%–25% selective-testing window at a 20% decision threshold."""
import argparse
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from decision import HORIZON, REV, SEED, cohort_inputs, net_benefit, resample_weights


THRESHOLD = .20
LOWER, UPPER = .15, .25
REPEATS = 2000
HERE = Path(__file__).resolve().parent


def evaluate(cohort, data, private):
    n = len(data)
    clinical = data.clinical.to_numpy()
    ridge = data.ridge.to_numpy()
    tested = (clinical >= LOWER) & (clinical <= UPPER)
    selective = np.where(tested, ridge, clinical)
    positive = {name: risk >= THRESHOLD for name, risk in
                [("clinical", clinical), ("universal", ridge), ("selective", selective)]}
    clin = positive["clinical"]
    targeted = positive["selective"]
    up = ~clin & targeted
    down = clin & ~targeted
    assert not ((up | down) & ~tested).any()
    assert np.array_equal(targeted[tested], positive["universal"][tested])
    assert int(clin.sum() + up.sum() - down.sum()) == int(targeted.sum())
    dead = (data.os_event.eq(1) & data.os_time_months.le(HORIZON)).to_numpy()
    censored = (data.os_event.eq(0) & data.os_time_months.le(HORIZON)).to_numpy()
    counts = dict(cohort=cohort, n=n, clinical_window_low=LOWER, clinical_window_high=UPPER,
                  decision_threshold=THRESHOLD, assessed_with_clinical=int(clin.sum()),
                  assessed_with_universal=int(positive["universal"].sum()),
                  assessed_with_selective=int(targeted.sum()))
    for label, group in [("tested", tested), ("up", up), ("down", down)]:
        counts[label] = int(group.sum())
        counts[label + "_per_100"] = 100 * group.mean()
        counts[label + "_observed_deaths_36m"] = int((group & dead).sum())
        counts[label + "_censored_by_36m"] = int((group & censored).sum())
        counts[label + "_known_event_free_36m"] = int((group & ~(dead | censored)).sum())
    counts["not_tested"] = n - counts["tested"]
    counts["not_tested_per_100"] = 100 - counts["tested_per_100"]
    counts["different_from_universal"] = int((targeted != positive["universal"]).sum())

    rng = np.random.default_rng(np.random.SeedSequence([SEED, int(cohort.split()[0][3:])]))
    draws = resample_weights(n, rng, REPEATS)
    one = np.ones((1,n), dtype=np.int32)
    points = {s: net_benefit(data, mask, THRESHOLD, one)[0][0] for s, mask in positive.items()}
    stats = {s: net_benefit(data, mask, THRESHOLD, draws)[0] for s, mask in positive.items()}
    rows = []
    for a,b in [("clinical","absolute"), ("universal","absolute"), ("selective","absolute"),
                ("selective","clinical"), ("selective","universal")]:
        if b=="absolute":
            estimate, bs = points[a], stats[a]
        else:
            estimate, bs = points[a] - points[b], stats[a] - stats[b]
        valid = np.isfinite(bs)
        assert np.isfinite(estimate) and valid.any()
        low,high = np.quantile(bs[valid], [.025,.975])
        rows.append(dict(cohort=cohort, decision_threshold=THRESHOLD, strategy=a, reference=b,
                         estimate=estimate, low=low, high=high, n_bootstrap=REPEATS, n_valid=int(valid.sum()),
                         estimate_per_100=100*estimate, low_per_100=100*low, high_per_100=100*high))
    pd.DataFrame(dict(time=data.os_time_months, event=data.os_event, clinical=clinical,
                      universal=ridge, selective=selective)).to_csv(private / f"{cohort}.csv", index=False)
    return counts,rows


def run(raw_run, matrix, fit_dir, output, rscript):
    counts, effects = [], []
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for cohort, data in cohort_inputs(raw_run, matrix, fit_dir):
            c, e = evaluate(cohort, data, tmp)
            counts.append(c)
            effects.extend(e)
        subprocess.run([rscript,"--vanilla",str(HERE/"targeted_reference.R"),str(raw_run.resolve()),
                        str(tmp)],check=True)
        independent = pd.read_csv(tmp/"dcurves_check.csv")
    effects = pd.DataFrame(effects)
    absolute = effects.query("reference == 'absolute'")[["cohort","strategy","estimate"]]
    check = absolute.merge(independent,on=["cohort","strategy"],validate="one_to_one")
    assert len(check)==len(absolute)==len(independent)==12
    check["abs_difference"] = np.abs(check.estimate - check.dcurves_net_benefit)
    np.testing.assert_allclose(check.estimate,check.dcurves_net_benefit,rtol=0,atol=1e-12)
    output.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(counts).to_csv(output/"targeted_classification.csv",index=False)
    effects.to_csv(output/"targeted_net_benefit.csv",index=False)
    check.to_csv(output/"targeted_reference_checks.csv",index=False)
    print(f"Evaluated {len(counts)} cohorts and {len(effects)} effects; checked {len(check)} dcurves estimates.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw-run",type=Path,required=True,help="Corrected-model workspace.")
    p.add_argument("--matrix",type=Path,required=True,help="Frozen GSE37745 series matrix.")
    p.add_argument("--fit-dir",type=Path,default=REV/"ablation/results")
    p.add_argument("--out",type=Path,default=HERE/"results")
    p.add_argument("--rscript",default=shutil.which("Rscript") or "Rscript")
    args=p.parse_args()
    run(args.raw_run,args.matrix,args.fit_dir,args.out,args.rscript)
