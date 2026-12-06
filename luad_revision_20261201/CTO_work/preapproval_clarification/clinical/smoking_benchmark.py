"""Post hoc comparison of frozen molecular scores against a smoking-adjusted clinical model.

From the project root run:
  python smoking_benchmark.py --raw-run PATH_TO_CORRECTED_REPLAY
The only newly fetched patient data are GDC tobacco-history fields, processed in memory.
"""
from pathlib import Path
import argparse
import hashlib
import io
import json
import os
import subprocess
import sys
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd
import requests
from statsmodels.duration.hazard_regression import PHReg

HERE = Path(__file__).resolve().parent
REV = HERE.parents[2]
sys.path.insert(0, str(REV))
sys.path.insert(0, str(REV / "pathology"))
from ablation.component_check import original_inputs, breslow36
from analysis.independent_scores import score_group
from compare import bootstrap_scores
from decision import resample_weights
from inputs import read_pathology, geo_fields

GDC = "https://api.gdc.cancer.gov/cases"
GDC_SHA256 = "1d6223d3b908d57c40d396a478bdd010942c3ae40d729b237075f143f2af76b8"
TCGA, US, CA = "TCGA-LUAD", "GSE68465 external", "GSE50081"
BASE = ["age", "male", "t2", "t3plus", "npos"]
EXTENDED = BASE + ["former", "current"]
LABELS = {"tn": "TN_smoking", "tn_genes": "TN_smoking_genes",
          "coarse": "TN_matched", "coarse_genes": "TN_matched_genes",
          "frozen_clinical": "TN_original", "frozen_genes": "TN_original_genes"}
LABEL_CATEGORIES = {
    "Lifelong Non-Smoker": "never", "Never smoked": "never", "Never": "never",
    "Current Smoker": "current", "Currently smoking": "current", "Current": "current",
    "Current Reformed Smoker for < or = 15 yrs": "former",
    "Current Reformed Smoker for > 15 yrs": "former",
    "Current Reformed Smoker, Duration Not Specified": "former",
    "Smoked in the past": "former", "Ex-smoker": "former",
    "Unknown": None, "Not Reported": None, "Unable to determine": None, "--": None,
}


def validate_snapshot(encoded):
    fingerprint = hashlib.sha256(encoded).hexdigest()
    if fingerprint != GDC_SHA256:
        raise ValueError("GDC exposure records differ from the analysed snapshot; review source changes before replay.")
    return pd.Series(json.loads(encoded)), fingerprint


def get_tcga(cache, offline):
    if cache and cache.is_file():
        return validate_snapshot(cache.read_bytes())
    if offline:
        raise ValueError("--offline requires an existing --gdc-cache snapshot.")
    params = {
        "filters": json.dumps({"op": "=", "content": {"field": "project.project_id",
                                                      "value": [TCGA]}}),
        "fields": "submitter_id,exposures.tobacco_smoking_status",
        "size": 2000,
    }
    res = requests.get(GDC, params=params, timeout=90)
    res.raise_for_status()
    result = res.json()
    assert not result.get("warnings")
    data = result["data"]
    assert len(data["hits"]) == data["pagination"]["total"]
    records = {}
    for patient in data["hits"]:
        pid = patient["submitter_id"]
        assert pid not in records
        histories = [e["tobacco_smoking_status"] for e in patient.get("exposures", [])
                     if e.get("tobacco_smoking_status")]
        known = {LABEL_CATEGORIES[h] for h in histories} - {None}
        if len(known) > 1:
            raise ValueError(f"Conflicting smoking categories in GDC case {pid}")
        records[pid] = next(iter(known), None)
    encoded = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    verified = validate_snapshot(encoded)
    if cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=cache.parent, delete=False) as temp:
            temp.write(encoded)
        try:
            # An existing cache is immutable, including one supplied by a concurrent run.
            os.link(temp.name, cache)
        except FileExistsError:
            return validate_snapshot(cache.read_bytes())
        finally:
            Path(temp.name).unlink()
    return verified


def prepare(raw_run, cache, offline):
    tcga, fingerprint = get_tcga(cache, offline)
    raw = raw_run / "公共数据"
    data = raw_run / "分析数据"
    frozen = pd.read_csv(REV / "ablation/results/coefficients.csv")
    gene_b = frozen.query("model == 'ranked50_ridge'").set_index("term").coefficient.drop(
        ["age", "male", "stage_ii"])
    assert len(gene_b) == 50 and gene_b.index.is_unique
    preds = pd.read_csv(data / "modeling_v2/predictions_36m.csv")
    sets, flow = {}, []
    for cohort in [TCGA, US, CA]:
        source = cohort.split()[0]
        cl, expr, _ = original_inputs(data, preds, gene_b.index, cohort)
        path = (raw / "TCGA-LUAD_PanCancerAtlas/data_clinical_patient.txt" if cohort == TCGA
                else raw / source / (source + "_series_matrix.txt.gz"))
        pathology = read_pathology(cohort, path, cl.index)
        if cohort == TCGA:
            ids = cl.index.str.slice(0, 12)
            assert ids.is_unique and ids.isin(tcga.index).all()
            exposure = tcga.loc[ids].set_axis(cl.index)
        else:
            field = "smoking_history" if cohort == US else "smoking"
            raw_values = geo_fields(path).loc[cl.index, field]
            assert set(raw_values.dropna()) <= set(LABEL_CATEGORIES)
            exposure = raw_values.map(LABEL_CATEGORIES)
        x = expr.loc[gene_b.index, cl.index].T
        molecular = ((x - x.mean()) / x.std(ddof=1).replace(0, 1)) @ gene_b
        cl = cl[["age", "male", "os_time_months", "os_event"]].assign(
            molecular=molecular, t2=pathology.t_stage.eq(2), t3plus=pathology.t_stage.ge(3),
            npos=pathology.n_stage.gt(0), former=exposure.eq("former"),
            current=exposure.eq("current"))
        tn = pathology[["t_stage", "n_stage"]].notna().all(axis=1)
        included = tn & exposure.notna()
        deaths = cl.os_time_months.le(36) & cl.os_event.eq(1)
        flow.append(dict(cohort=cohort, eligible=len(cl), paired_TN=int(tn.sum()),
                         complete=int(included.sum()), events_36m=int(deaths[included].sum()),
                         missing_TN=int((~tn).sum()), smoking_unknown_given_TN=int((tn & exposure.isna()).sum()),
                         never=int((included & exposure.eq("never")).sum()),
                         former=int((included & exposure.eq("former")).sum()),
                         current=int((included & exposure.eq("current")).sum())))
        sets[cohort] = cl.loc[included].sort_index()
        if cohort == TCGA:
            sets["TCGA_full_TN"] = cl.loc[tn].sort_index()
    return sets, pd.DataFrame(flow), fingerprint


def fit_clinical(train, cols, has_genes):
    t = train.os_time_months.to_numpy()
    event = (t <= 36) & train.os_event.eq(1).to_numpy()
    offset = train.molecular.to_numpy() if has_genes else np.zeros(len(train))
    x = train[cols].astype(float)
    fit = PHReg(np.minimum(t, 36), x, status=event, offset=offset, ties="efron").fit()
    coef = pd.Series(fit.params, index=cols)
    if has_genes:
        coef.loc["molecular"] = 1
    return coef, breslow36(train, (train[coef.index] @ coef).to_numpy(dtype=float))


def run(raw_run, rscript=None, cache=None, offline=False):
    sets, flow, fingerprint = prepare(raw_run, cache, offline)
    archive = pd.read_csv(REV / "pathology/results/coefficients.csv")
    hazards = pd.read_csv(REV / "pathology/results/baseline.csv").set_index("model").baseline_h36
    fitted, rows = {}, []
    for key, train, cols in [("tn", sets[TCGA], EXTENDED), ("coarse", sets[TCGA], BASE),
                             ("frozen", sets["TCGA_full_TN"], BASE)]:
        for gene in [False, True]:
            prefix = "frozen_clinical" if key == "frozen" and not gene else key
            model = prefix + ("_genes" if gene else "")
            beta, h0 = fit_clinical(train, cols, gene)
            if key == "frozen":
                old = "tn_genes" if gene else "tn"
                original = archive[archive.model.eq(old)].set_index("term").coefficient
                np.testing.assert_allclose(beta, original[beta.index], atol=1e-8, rtol=0)
                np.testing.assert_allclose(h0, hazards[old], atol=1e-8, rtol=0)
            fitted[model] = (beta, h0)
            rows.extend(dict(model=LABELS[model], term=term, value=value) for term, value in beta.items())
            rows.append(dict(model=LABELS[model], term="baseline_hazard_36", value=h0))
    rng = np.random.default_rng(193712)
    perf, draws, sizes = [], {}, []
    for cohort in [US, CA]:
        frame = sets[cohort].copy()
        for key, (beta, h0) in fitted.items():
            eta = (frame[beta.index] @ beta).to_numpy(dtype=float)
            frame[key] = -np.expm1(-h0 * np.exp(eta))
        n = len(frame)
        w = np.vstack((np.ones(n, dtype=np.int32), resample_weights(n, rng, 2000)))
        values = bootstrap_scores(frame, w)
        for key in fitted:
            auc, brier = score_group(frame, frame[key].to_numpy())
            np.testing.assert_allclose([auc, brier], [values[key, "auc"][0], values[key, "brier"][0]],
                                       atol=1e-11, rtol=0)
            perf.append(dict(cohort=cohort, model=LABELS[key], n=n, auc=auc, brier=brier))
        for key, ref in [("tn_genes", "tn"), ("coarse_genes", "coarse"), ("tn", "coarse"),
                         ("frozen_genes", "frozen_clinical")]:
            for metric in ["auc", "brier"]:
                draws[cohort, key, ref, metric] = values[key, metric] - values[ref, metric]
        sizes.append(n)
    contrast_rows = []
    for group in [US, CA, "US + Canada (sample-size weighted)"]:
        for _, key, ref, metric in [k for k in draws if k[0] == US]:
            arr = (draws[group, key, ref, metric] if group in [US, CA] else
                   np.average(np.stack([draws[c, key, ref, metric] for c in [US, CA]]),
                              axis=0, weights=sizes))
            lo, hi = np.quantile(arr[1:], [0.025, 0.975])
            contrast_rows.append(dict(cohort=group, model=LABELS[key], reference=LABELS[ref],
                                      metric=metric, estimate=arr[0], lo=lo, hi=hi))
    flow.to_csv(HERE / "flow.csv", index=False)
    pd.DataFrame(rows).to_csv(HERE / "parameters.csv", index=False)
    if rscript:
        cl = sets[TCGA].copy()
        for col in BASE + ["current", "former"]:
            cl[col] = pd.to_numeric(cl[col]).astype(float)
        checked = subprocess.run(
            [rscript, "--vanilla", "--encoding=UTF-8", str(HERE / "check_smoking_fit.R")],
            input=cl.to_csv(index=False), capture_output=True, text=True, check=True,
        )
        rfit = pd.read_csv(io.StringIO(checked.stdout))
        compare = pd.DataFrame(rows).merge(rfit, on=["model", "term"], validate="one_to_one",
                                           suffixes=("_python", "_r"))
        assert len(compare) == 16
        np.testing.assert_allclose(compare.value_python, compare.value_r, atol=1e-8, rtol=0)
        compare["absolute_difference"] = abs(compare.value_python - compare.value_r)
        compare.to_csv(HERE / "reference_checks.csv", index=False)
    pd.DataFrame(perf).to_csv(HERE / "performance.csv", index=False)
    pd.DataFrame(contrast_rows).to_csv(HERE / "contrasts.csv", index=False)
    inputs = [REV / "ablation/results/coefficients.csv", REV / "pathology/results/coefficients.csv",
              REV / "pathology/results/baseline.csv", raw_run / "分析数据/modeling_v2/predictions_36m.csv",
              raw_run / "公共数据/TCGA-LUAD_PanCancerAtlas/data_clinical_patient.txt"]
    for source in [TCGA, US.split()[0], CA]:
        inputs.extend([raw_run / "分析数据/clinical" / (source + ".csv"),
                       raw_run / "分析数据/expression" / (source + ".tsv.gz")])
        if source != TCGA:
            inputs.append(raw_run / "公共数据" / source / (source + "_series_matrix.txt.gz"))
    stage_checksums = {}
    for path in inputs:
        rel = ("revision/" + path.relative_to(REV).as_posix() if path.is_relative_to(REV) else
               "raw-run/" + path.relative_to(raw_run).as_posix())
        with path.open("rb") as stream:
            stage_checksums[rel] = hashlib.file_digest(stream, "sha256").hexdigest()
    audit = dict(gdc_query_url=GDC, gdc_case_category_sha256=fingerprint,
                 bootstrap_seed=193712, bootstrap_replicates=2000,
                 inputs_sha256=stage_checksums)
    (HERE / "sources.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n",
                                      encoding="utf-8")
    print("GDC canonical case-to-category SHA256:", fingerprint)
    print(flow.to_string(index=False))
    print(pd.DataFrame(contrast_rows).query("model == 'TN_smoking_genes'").to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", type=Path, required=True)
    parser.add_argument("--rscript", help="Optionally check the smoking-adjusted fits against R survival.")
    parser.add_argument("--gdc-cache", type=Path, help="Read a verified canonical GDC smoking snapshot, or create it on first successful fetch.")
    parser.add_argument("--offline", action="store_true", help="Use the existing verified GDC snapshot without an HTTP request.")
    args = parser.parse_args()
    run(args.raw_run, args.rscript, args.gdc_cache, args.offline)
