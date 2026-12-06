"""Run the principal source, parameter and external-result checks from public caches.

Requires Python 3.11+, R and the packages in the analysis supplement README.
Run with --help for arguments. All patient-level intermediates are temporary.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import numpy as np
from scipy.stats import t


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare_csv(actual, expected):
    pd.testing.assert_frame_equal(pd.read_csv(actual), pd.read_csv(expected),
                                  check_dtype=False, check_exact=False, atol=1e-10, rtol=0)


def pooled_brier(rev):
    directory = rev/"ablation/results"
    estimates = pd.read_csv(directory/"contrasts.csv")
    pooled = pd.read_csv(directory/"pooled_contrasts.csv")
    cohorts = ["GSE68465 external", "GSE31210", "GSE50081"]
    results = {}
    for reference in ["clinical", "ranked50_ordinary"]:
        criteria = "model == 'ranked50_ridge' and metric == 'brier' and reference == @reference"
        rows = estimates.query(criteria).set_index("cohort").loc[cohorts]
        y, var = rows.estimate.to_numpy(), rows.se.to_numpy()**2
        w = 1 / var
        q = sum(w*(y-np.average(y,weights=w))**2)
        tau2 = max(0, (q-2)/(w.sum()-(w*w).sum()/w.sum()))
        w = 1 / (var+tau2)
        mean = np.average(y, weights=w)
        halfwidth = t.ppf(0.975,df=2)*np.sqrt(max(1,sum(w*(y-mean)**2)/2)/w.sum())
        result = [mean, mean-halfwidth, mean+halfwidth]
        expected = pooled.query(criteria)[["estimate","mkh_low","mkh_high"]]
        np.testing.assert_allclose(result, expected.iloc[0], rtol=0, atol=1e-10)
        results[reference] = result
    return results


def main(args):
    here = Path(__file__).resolve().parent
    rev = here.parents[2]
    mo = rev / "challenge_20261202/moffitt"
    uk = rev / "challenge_20261202/tracerx"
    raw = args.corrected_run.resolve()
    args.moffitt = args.moffitt.resolve()
    args.tracerx = args.tracerx.resolve()
    if args.moffitt_matrix:
        args.moffitt_matrix = args.moffitt_matrix.resolve()
    matrix = args.moffitt_matrix or args.moffitt/"GSE72094_series_matrix.txt.gz"
    expected_matrix = json.loads((mo/"audit.json").read_text())["sha256"]["GSE72094_series_matrix.txt.gz"]
    if digest(matrix) != expected_matrix:
        raise ValueError("Moffitt series-matrix digest differs from the released file.")
    via_python = [sys.executable]
    via_r = [args.rscript, "--vanilla", "--encoding=UTF-8"]
    audit = {}
    with (rev / "replay/audit/raw_sources_sha256.csv").open(encoding="utf-8-sig") as handle:
        sources = list(csv.DictReader(handle))
    for row in sources:
        path = raw / "公共数据" / row["relative_path"]
        if path.stat().st_size != int(row["bytes"]) or digest(path) != row["sha256"]:
            raise ValueError(f"Source mismatch: {row['relative_path']}")
    audit["original_input_hashes_matched"] = len(sources)
    audit["original_three_cohort_pooled_brier_from_released_contrasts"] = pooled_brier(rev)
    def run(*command):
        environment = os.environ.copy()
        if os.name == "nt" and environment.get("LC_ALL", environment.get("LANG", "")).lower() in {"c.utf-8", "c.utf8"}:
            environment["LC_ALL"] = ".UTF-8"
        subprocess.run([str(x) for x in command], check=True, cwd=rev.parent, env=environment)

    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        run(*via_python, rev/"replay/scripts/check_alignment.py", raw, out)
        alignment = json.loads((out/"alignment_check.json").read_text())
        audit["tcga_expression_entries_verified_at_export_precision"] = alignment["corrected_tcga_expression_entries"]
        run(*via_python, rev/"replay/scripts/check_performance.py", raw/"分析数据/modeling_v2", out)
        compare_csv(out/"performance_check.csv",rev/"replay/audit/performance_check.csv")
        audit["cohort_model_pairs_rescored"] = len(pd.read_csv(out/"performance_check.csv"))
        run(*via_r, here/"refit_fixed.R", raw, rev, out/"refit.csv")
        audit["fixed_panel_tcga_refit"] = pd.read_csv(out/"refit.csv").iloc[0].to_dict()
        run(*via_python, mo/"validate.py", "--matrix", matrix,
            "--annotation", args.moffitt/"GPL15048_full.soft", "--out", out/"us", "--rscript", args.rscript)
        for name in ["metrics.csv", "r_check.csv"]:
            compare_csv(out/"us"/name, mo/name)
        rebuilt = json.loads((out/"us/audit.json").read_text())
        released = json.loads((mo/"audit.json").read_text())
        for key in ["sha256","platform_table_sha256","n","deaths_by_36","censored_by_36","valid_draws"]:
            if rebuilt[key] != released[key]:
                raise ValueError(f"Moffitt mismatch: {key}")
        audit["moffitt"] = {"patients": rebuilt["n"], "bootstrap_draws": rebuilt["valid_draws"],
                            "max_python_R_risk_difference": pd.read_csv(out/"us/r_check.csv").max_probability_discrepancy.max()}
        run(*via_r, uk/"extract.R", args.tracerx, rev/"ablation/results/coefficients.csv", out/"selected.csv")
        run(*via_python, uk/"evaluate.py", out/"selected.csv", "--out", out/"uk")
        compare_csv(out/"uk/contrasts.csv", uk/"contrasts.csv")
        run(*via_r, uk/"verify.R", out/"selected.csv", rev, out/"uk/contrasts.csv")
        audit["tracerx"] = {"patients":len(pd.read_csv(out/"selected.csv")), "r_verified_point_estimates":8,
                            "contrast_intervals_reproduced":len(pd.read_csv(out/"uk/contrasts.csv"))}
        uk_files = ["2022-10-17_rsem_tpm_mat.fst","2022-10-18all_metadata.fst","sampleOverview.txt",
                    "20221109_TRACERx421_all_patient_df.rds","20221109_TRACERx421_all_tumour_df.rds"]
        audit["tracerx_source_sha256"] = {f:digest(args.tracerx/f) for f in uk_files}
    args.report.write_text(json.dumps(audit, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(args.report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("corrected-run", "moffitt", "tracerx", "report"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--moffitt-matrix", type=Path, help="Override the series-matrix filename within the public cache.")
    main(parser.parse_args())
