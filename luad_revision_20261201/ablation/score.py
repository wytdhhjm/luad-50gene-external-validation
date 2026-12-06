"""Apply frozen models in four validation cohorts and summarise paired contrasts."""
import argparse
from itertools import combinations
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import t

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "external"))
sys.path.insert(0, str(HERE.parent / "analysis"))
from validate import MATRIX_SHA, digest, load_series, predict as predict_reference
from independent_scores import score_group

COHORTS = ["GSE68465 external", "GSE31210", "GSE50081", "GSE37745"]
CORE = ["clinical", "ranked50_ordinary", "ranked50_ridge"]
CLINICAL = ["age", "male", "stage_ii"]
REF_MODELS = {"clinical": "clinical", "ranked50_ordinary": "top50"}
RANDOM_FITS = ["ordinary", "ridge", "rankedlambda"]


def predict(clin, expr, coefs, baseline):
    terms = pd.Index(coefs.term.unique())
    genes = terms.difference(CLINICAL)
    mat = expr.loc[genes, clin.index].T
    z = (mat - mat.mean()) / mat.std(ddof=1).replace(0, 1)
    design = pd.concat([clin[CLINICAL], z], axis=1)
    assert np.isfinite(design.to_numpy()).all()
    risks = {}
    for model, b in coefs.groupby("model", sort=False):
        lp = design[b.term].to_numpy() @ b.coefficient.to_numpy()
        cumhaz = baseline.loc[model, "cumulative_baseline_hazard"] * np.exp(lp)
        risks[model] = 1 - np.exp(-cumhaz)
    out = pd.DataFrame(risks, index=clin.index)
    clinical_beta = coefs.loc[coefs.model.eq("clinical")].set_index("term").coefficient
    for model in baseline.index[baseline["lambda"].eq(np.inf)].difference(["clinical"]):
        beta = coefs.loc[coefs.model.eq(model)].set_index("term").coefficient
        assert beta.drop(CLINICAL).eq(0).all()
        np.testing.assert_allclose(beta[CLINICAL],clinical_beta[CLINICAL],rtol=0,atol=1e-12)
        np.testing.assert_allclose(out[model],out["clinical"],rtol=0,atol=1e-12)
        # Exact analytic clinical-only limit; remove round-off from matrix dimensions.
        out[model] = out["clinical"]
    assert np.isfinite(out.to_numpy()).all() and np.all((out >= 0) & (out <= 1))
    return out


def pool_three(c):
    """DerSimonian–Laird and modified Knapp–Hartung on three original cohorts."""
    assert len(c)==3 and set(c.cohort)==set(COHORTS[:3])
    x, var = c.estimate.to_numpy(), c.se.to_numpy() ** 2
    if np.all(var==0):
        assert np.ptp(x) < 1e-12
        return dict(k=3, estimate=x[0], dl_low=x[0], dl_high=x[0], mkh_low=x[0],
                    mkh_high=x[0], tau2=0., mkh_multiplier=1.)
    # The three-study DL moment formula after multiplying numerator and
    # denominator by the product of variances. An exact zero variance is valid.
    pairs = list(combinations(range(3), 2))
    pair_weights = np.array([var[3-i-j] for i,j in pairs])
    sum_pairs = sum(var[i]*var[j] for i,j in pairs)
    tau2 = max(0., (sum(w*(x[i]-x[j])**2 for w,(i,j) in zip(pair_weights,pairs))
                    - 2*sum_pairs)/(2*pair_weights.sum()))
    adjusted = var + tau2
    if (adjusted == 0).any():
        exact = x[adjusted == 0]
        assert np.ptp(exact) < 1e-12
        mu, se = exact[0], 0.
        imprecise = adjusted > 0
        residual = sum((x[imprecise]-mu)**2/adjusted[imprecise])
    else:
        w = 1./adjusted
        mu, se = np.average(x,weights=w), np.sqrt(1./w.sum())
        residual = sum(w*(x-mu)**2)
    multiplier = max(1.,residual/2)
    width = t.ppf(.975, 2)*se*np.sqrt(multiplier)
    return dict(k=3, estimate=mu, dl_low=mu-1.96*se, dl_high=mu+1.96*se,
                mkh_low=mu-width, mkh_high=mu+width, tau2=tau2, mkh_multiplier=multiplier)


def random_scores(cohort, clin, risks, baseline):
    scores = {}
    for model in risks:
        a,b = score_group(clin, risks[model].to_numpy())
        scores[model] = {"auc":a, "brier":b}
    # Each contrast uses the same patients and (for shrinkage) same gene set.
    rows = []
    for model, s in scores.items():
        row = dict(cohort=cohort, model=model, panel=baseline.loc[model,"panel"],
                   fit=baseline.loc[model,"fit"], **s)
        panel = row["panel"]
        if model=="clinical":
            continue
        ordinary = scores[panel+"_ordinary"]
        for m in ["auc","brier"]:
            row[m+"_minus_clinical"] = s[m]-scores["clinical"][m]
            row[m+"_minus_ordinary"] = s[m]-ordinary[m]
        rows.append(row)
    table = pd.DataFrame(rows)
    summaries = []
    for fit in RANDOM_FITS:
        random = table[table.panel.str.startswith("random") & table.fit.eq(fit)]
        assert len(random)==50 and random.panel.nunique()==50
        ranked = table.set_index("model").loc[CORE[1 if fit=="ordinary" else 2]]
        measures = ["auc","brier","auc_minus_clinical","brier_minus_clinical"]
        if fit!="ordinary":
            measures += ["auc_minus_ordinary","brier_minus_ordinary"]
        for m in measures:
            q25,median,q75 = np.quantile(random[m],[.25,.5,.75])
            benefit = (ranked[m]-random[m]) * (1 if m.startswith("auc") else -1)
            summaries.append(dict(cohort=cohort,fit=fit,metric=m,n_panels=50,ranked=ranked[m],
                median=median,q25=q25,q75=q75,ranked_better=int(sum(benefit>1e-12)),
                tied=int(sum(abs(benefit)<=1e-12)),ranked_worse=int(sum(benefit< -1e-12))))
    return scores, table[table.panel.str.startswith("random")], pd.DataFrame(summaries)


def run(args, temporary):
    results = args.out.resolve()
    results.mkdir(parents=True,exist_ok=True)
    coefs = pd.read_csv(args.fit_dir/"coefficients.csv")
    baseline = pd.read_csv(args.fit_dir/"baselines.csv").set_index("model",verify_integrity=True)
    expected = set(CORE) | {f"random{i:02d}_{fit}" for i in range(1,51) for fit in RANDOM_FITS}
    assert set(baseline.index)==expected==set(coefs.model) and baseline.horizon_months.eq(36).all()
    assert not coefs.duplicated(["model","term"]).any() and np.isfinite(coefs.coefficient).all()
    assert np.isfinite(baseline.cumulative_baseline_hazard).all() and (baseline.cumulative_baseline_hazard>0).all()
    original_coefs = pd.read_csv(args.model_dir/"model_coefficients_complete.csv")
    original_baselines = pd.read_csv(args.model_dir/"model_baselines.csv").set_index("model")
    old_pred = pd.read_csv(args.model_dir/"predictions_36m.csv")
    old_performance = pd.read_csv(args.model_dir/"performance_main.csv")
    sweden_performance = pd.read_csv(args.reference_sweden).assign(cohort=COHORTS[-1])
    reference = pd.concat([old_performance,sweden_performance]).set_index(["cohort","model"])
    assert digest(args.matrix)==MATRIX_SHA
    checks, manual, rand, summaries = [],[],[],[]
    def check(cohort,model,test,difference,n):
        maximum = float(np.max(np.abs(difference)))
        assert np.isfinite(maximum) and maximum < 1e-8, (cohort,model,test,maximum)
        checks.append(dict(cohort=cohort,model=model,check=test,n_compared=n,max_abs_error=maximum))
    for cohort in COHORTS:
        print(f"Scoring {cohort}",flush=True)
        if cohort==COHORTS[-1]:
            clin,expr,_ = load_series(args.matrix,args.project_root/"公共数据")
            reference_pred,_ = predict_reference(clin,expr,{},original_coefs[
                original_coefs.model.isin(REF_MODELS.values())],original_baselines)
        else:
            series = cohort.split()[0]
            reference_pred = old_pred[old_pred.cohort==cohort].set_index("sample_id",verify_integrity=True)
            clin = pd.read_csv(args.analysis_data/"clinical"/(series+".csv")).set_index(
                "sample_id",verify_integrity=True).loc[reference_pred.index].copy()
            for col in ["age","os_time_months","os_event"]:
                clin[col] = pd.to_numeric(clin[col],errors="raise")
            clin["male"] = clin.sex.eq("male").astype(int)
            clin["stage_ii"] = reference_pred.stage_num.eq(2).astype(int)
            clin["os_time_months"] = clin.os_time_months.mask(clin.os_time_months<=0,.01)
            check(cohort,"all","follow_up",clin.os_time_months-reference_pred.os_time_months,len(clin))
            check(cohort,"all","event",clin.os_event-reference_pred.os_event,len(clin))
            expr = pd.read_table(args.analysis_data/"expression"/(series+".tsv.gz"),index_col=0)
        assert len(clin)=={"GSE68465 external":165,"GSE31210":204,"GSE50081":127,"GSE37745":89}[cohort]
        predictions = predict(clin,expr,coefs,baseline)
        for model,old in REF_MODELS.items():
            check(cohort,model,"patient_risk_vs_frozen_reference",
                  predictions[model]-reference_pred[old],len(clin))
        risk_input = pd.concat([clin[["os_time_months","os_event"]],predictions[CORE]],axis=1)
        risk_input.to_csv(temporary/(cohort+".csv"),index=False)
        direct,r,s = random_scores(cohort,clin,predictions,baseline)
        rand.append(r)
        summaries.append(s)
        manual += [dict(cohort=cohort,model=m,**direct[m]) for m in CORE]
    subprocess.run([args.rscript,"--vanilla",str(HERE/"score.R"),str(temporary),str(results)],
                   check=True,cwd=args.project_root.resolve())
    perf = pd.read_csv(results/"core_performance.csv").set_index(["cohort","model"])
    contrasts = pd.read_csv(results/"contrasts.csv")
    manual = pd.DataFrame(manual).set_index(["cohort","model"])
    for (cohort,model), p in perf.iterrows():
        for m in ["auc","brier"]:
            check(cohort,model,m+"_independent",p[m]-manual.loc[(cohort,model),m],1)
        if model in REF_MODELS:
            prev = reference.loc[(cohort,REF_MODELS[model])]
            cols = ["auc","auc_low","auc_high","brier","brier_low","brier_high",
                    "mean_predicted_risk","observed_risk","oe"]
            if pd.notna(prev.slope):
                cols += ["slope","slope_low","slope_high"]
            check(cohort,model,"absolute_performance_vs_frozen_reference",
                  p[cols].to_numpy(dtype=float)-prev[cols].to_numpy(dtype=float),len(cols))
    for c in contrasts.itertuples():
        diff = perf.loc[(c.cohort,c.model),c.metric] - perf.loc[(c.cohort,c.reference),c.metric]
        check(c.cohort,c.model,c.metric+"_paired_point_vs_subtraction_"+c.reference,c.estimate-diff,1)
        if c.model==CORE[1] and c.reference==CORE[0]:
            cols = ["delta_"+c.metric+s for s in ["","_se","_low","_high"]]
            prev = reference.loc[(c.cohort,REF_MODELS[c.model]),cols]
            check(c.cohort,c.model,c.metric+"_paired_vs_frozen_reference",
                  np.array([c.estimate,c.se,c.low,c.high])-prev.to_numpy(dtype=float),len(cols))
    pooled = []
    pooled_reference = pd.read_csv(args.model_dir/"pooled_external.csv").set_index(["model","measure"])
    for (m,ref,metric),group in contrasts[contrasts.cohort.isin(COHORTS[:3])].groupby(
            ["model","reference","metric"],sort=False):
        row = pool_three(group)
        if m==CORE[1] and ref==CORE[0]:
            prev = pooled_reference.loc[("top50","delta_"+metric)]
            check("Original three",m,metric+"_pooled_vs_frozen_reference",
                  np.array([row["estimate"],row["dl_low"],row["dl_high"],row["tau2"]])
                  -prev[["estimate","low","high","tau2"]].to_numpy(dtype=float),4)
        pooled.append(dict(model=m,reference=ref,metric=metric,**row))
    pd.DataFrame(pooled).to_csv(results/"pooled_contrasts.csv",index=False)
    pd.concat(rand).to_csv(results/"random_performance.csv",index=False)
    pd.concat(summaries).to_csv(results/"random_summary.csv",index=False)
    pd.DataFrame(checks).to_csv(results/"reference_checks.csv",index=False)
    print(f"Scored {len(baseline)} frozen models and passed {len(checks)} checks.",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["analysis-data","model-dir","project-root","matrix","fit-dir","reference-sweden","out"]:
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--rscript",default=shutil.which("Rscript") or "Rscript")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        run(options,Path(folder))
