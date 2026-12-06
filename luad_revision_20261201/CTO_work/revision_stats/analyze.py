"""Rebuild calibration, horizon, censoring and decision analyses from public inputs."""
import argparse
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
sys.path.insert(0, str(REV))
from ablation.component_check import original_inputs
from ablation.score import pool_three
from external.validate import load_series, digest, MATRIX_SHA as SWEDISH_SHA
from clinical_utility.recalibrated.fresh.grenoble import read_target, factors, MATRIX_SHA as FRENCH_SHA
from predict_ridge import predict_ridge, CLINICAL

MODELS = {"clinical": "clinical", "ordinary": "ranked50_ordinary", "ridge": "ranked50_ridge"}
NAMES = {"TCGA-LUAD": "TCGA", "GSE68465 external": "US", "GSE31210": "Japan",
         "GSE50081": "Canada", "GSE37745": "Sweden", "GSE30219": "France"}
SETTINGS = {"US": "GSE68465 external", "Japan": "GSE31210", "Canada": "GSE50081"}


def inputs(args, genes):
    raw = args.raw_run
    archived = pd.read_csv(raw / "分析数据/modeling_v2/predictions_36m.csv")
    for cohort, label in NAMES.items():
        if label == "Sweden":
            assert digest(args.sweden) == SWEDISH_SHA
            clinic, expression, _ = load_series(args.sweden, raw / "公共数据")
        elif label == "France":
            assert digest(args.france) == FRENCH_SHA
            clinic, expression, *_ = read_target(args.france, raw / "公共数据", set(genes))
        else:
            clinic, expression, _ = original_inputs(raw / "分析数据", archived, genes, cohort)
        yield label, clinic, expression.loc[genes, clinic.index].T
    spec = importlib.util.spec_from_file_location("moffitt_reader", REV/"challenge_20261202/moffitt/validate.py")
    moffitt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(moffitt)
    audit = json.loads((REV/"challenge_20261202/moffitt/audit.json").read_text())
    assert digest(args.moffitt) == audit["sha256"]["GSE72094_series_matrix.txt.gz"]
    annotation = moffitt.read_annotation(args.platform, REV/"replay/resources/Homo_sapiens.gene_info.gz", set(genes))
    clinic, expr, *_ = moffitt.extract(args.moffitt, annotation, set(genes))
    yield "Moffitt", clinic, expr.loc[genes, clinic.index].T
    frame = pd.read_csv(args.tracerx).set_index("patient", verify_integrity=True)
    assert frame.region.is_unique and len(frame) == 129
    yield "TRACERx", frame, frame[genes]


def baseline(time, event, eta, horizon):
    times, counts = np.unique(time[(event == 1) & (time <= horizon)], return_counts=True)
    exposure = np.exp(eta)
    return sum(d / exposure[time >= t].sum() for t, d in zip(times, counts))


def validate_scores(frames, out, raw_run):
    """Independent checks of score directions, 36-month inputs and censoring fits."""
    cal=pd.read_csv(out/"calibration.csv").set_index("cohort")
    original=pd.read_csv(REV/"ablation/results/core_performance.csv").query("model=='ranked50_ridge'")
    old_predictions=pd.read_csv(raw_run/"分析数据/modeling_v2/predictions_36m.csv")
    for cohort,name in list(NAMES.items())[:4]:
        old=old_predictions.query("cohort==@cohort").set_index("sample_id").loc[frames[name].index]
        np.testing.assert_allclose(frames[name][["clinical36","ordinary36"]],old[["clinical","top50"]],atol=1e-10,rtol=0)
    for row in original.itertuples():
        found=cal.loc[NAMES[row.cohort]]
        np.testing.assert_allclose(found[["oe","slope","predicted","observed"]].to_numpy(dtype=float),
                                   [row.oe,row.slope,row.mean_predicted_risk,row.observed_risk],atol=1e-11,rtol=0)
    french=pd.read_csv(out/"decision_curves.csv").query("threshold==0.2").set_index(["baseline","strategy"])
    old=pd.read_csv(REV/"clinical_utility/recalibrated/fresh/results/net_benefit.csv").query("reference=='absolute'")
    for row in old[old.strategy.isin(["clinical","universal","all","none"])].itertuples():
        key=("four" if row.baseline=="updated" else "original","ridge" if row.strategy=="universal" else row.strategy)
        np.testing.assert_allclose(french.loc[key,"net_benefit_per100"],row.per_100,atol=1e-11,rtol=0)
    capdir=REV/"clinical_utility/skill_followup/results"
    cap=pd.read_csv(capdir/"capacity_models.csv").pivot(index="cohort",columns="model",values="estimated_selected_deaths")
    capref=pd.read_csv(capdir/"capacity_summary.csv").set_index("cohort").loc[cap.index]
    gain=100*(cap.ridge-cap.clinical)/capref.n
    np.testing.assert_allclose(gain,capref.difference_per_100,atol=1e-11,rtol=0)
    # Implement the Cox censoring model independently of survival::coxph.
    f=frames["Moffitt"]
    t=f.os_time_months.to_numpy()
    e=f.os_event.to_numpy()
    xc=f[[*CLINICAL,"molecular"]].to_numpy(dtype=float)
    xc=(xc-xc.mean(axis=0))/xc.std(axis=0)
    censor=(e==0)&(t<=36)
    u,counts=np.unique(t[censor],return_counts=True)
    at=(t[None,:]>u[:,None]) | ((t[None,:]==u[:,None]) & (e==0))
    obs=xc[censor].sum(axis=0)
    def objective(b):
        total=at*np.exp(xc@b)
        denom=total.sum(axis=1)
        return counts@np.log(denom)-obs@b, counts@((total@xc)/denom[:,None])-obs
    fit=minimize(objective,np.zeros(4),method="BFGS",jac=True,options={"gtol":1e-8})
    assert np.max(np.abs(fit.jac))<1e-5
    rel=np.exp(xc@fit.x)
    bh=np.r_[0,np.cumsum(counts/(at@rel))]
    cases=(e==1)&(t<=36)
    ctrl=t>36
    w=np.zeros(len(t))
    w[cases]=np.exp(bh[np.searchsorted(u,t[cases],side="left")]*rel[cases])
    w[ctrl]=np.exp(bh[-1]*rel[ctrl])
    reported=pd.read_csv(out/"moffitt_ipcw.csv").query("method=='conditional'").set_index(["cap","metric"])
    for cap,v in [("full",w),("p99",np.minimum(w,np.quantile(w[w>0],.99)))]:
        differences=np.zeros(2)
        for model,sign in [("ridge36",1),("clinical36",-1)]:
            p=f[model].to_numpy()
            h=p[cases,None]; l=p[None,ctrl]
            pair=v[cases,None]*v[None,ctrl]
            auc=np.sum(((h>l)+.5*(h==l))*pair)/pair.sum()
            differences+=sign*np.array([auc,np.mean(v*(cases-p)**2)])
        expected=[reported.loc[(cap,m),"estimate"] for m in ("auc","brier")]
        np.testing.assert_allclose(differences,expected,rtol=0,atol=1e-8)


def check_objective(z, clinical, coefficient):
    """Verify Efron score equations, including glmnet's penalty-factor rescaling."""
    x = pd.concat([clinical[CLINICAL], z], axis=1)[coefficient.index].to_numpy()
    time = clinical.os_time_months.to_numpy()
    event = clinical.os_event.eq(1).to_numpy() & (time <= 36)
    rel = np.exp(x @ coefficient.to_numpy())
    grad = x[event].sum(axis=0)
    for t in np.unique(time[event]):
        at = time >= t
        d = (time == t) & event
        d_total = d.sum()
        for fraction in np.arange(d_total) / d_total:
            weighted = rel * (at.astype(float) - fraction * d)
            grad -= weighted @ x / weighted.sum()
    penalty_factor = np.array([0 if k in CLINICAL else len(coefficient)/len(z.columns)
                               for k in coefficient.index])
    residual = grad / len(x) - 3.0 * penalty_factor * coefficient.to_numpy()
    max_gene = float(np.max(np.abs(residual[penalty_factor > 0])))
    max_clinical = float(np.max(np.abs(residual[penalty_factor == 0])))
    assert max_gene < 1e-4 and max_clinical < 1e-3, (max_gene, max_clinical)
    return {"n": len(x), "lambda": 3, "gene_penalty_factor": 53/50,
            "equivalent_unnormalized_lambda": len(x)*3*53/50,
            "max_gene_gradient_residual": max_gene, "max_clinical_gradient_residual": max_clinical}


def add_predictions(args, out):
    coefs = pd.read_csv(REV/"ablation/results/coefficients.csv")
    frozen = {key: coefs.query("model == @source").set_index("term").coefficient for key, source in MODELS.items()}
    h36 = pd.read_csv(REV/"ablation/results/baselines.csv").set_index("model").cumulative_baseline_hazard
    genes = frozen["ridge"].drop(CLINICAL).index.tolist()
    frames, h0, descriptors = {}, {}, []
    for label, clinic, expr in inputs(args, genes):
        frame = clinic[["os_time_months", "os_event", *CLINICAL]].copy()
        assert frame.index.is_unique and (expr.index == frame.index).all() and (expr.std() > 0).all()
        z = (expr - expr.mean()) / expr.std(ddof=1)
        if label == "TCGA":
            audit = check_objective(z, frame, frozen["ridge"])
            (out/"objective_check.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
        frame["molecular"] = z @ frozen["ridge"].loc[genes]
        full_x = pd.concat([frame[CLINICAL], z], axis=1)
        for key, b in frozen.items():
            eta = (full_x[b.index] @ b).to_numpy()
            for horizon in (24, 36):
                if label == "TCGA":
                    h0[key, horizon] = baseline(frame.os_time_months.to_numpy(), frame.os_event.to_numpy(), eta, horizon)
                    if horizon == 36:
                        np.testing.assert_allclose(h0[key,horizon], h36[MODELS[key]], atol=1e-12, rtol=0)
                frame[f"{key}{horizon}"] = -np.expm1(-h0[key,horizon]*np.exp(eta))
        example = predict_ridge(expr.iloc[0], expr.mean(), expr.std(), *frame[CLINICAL].iloc[0])
        np.testing.assert_allclose(example, frame.ridge36.iloc[0], rtol=0, atol=1e-12)
        descriptors.append(dict(cohort=label, n=len(frame), molecular_sd=frame.molecular.std(ddof=1)))
        frame["cohort"] = label
        frames[label] = frame
    pd.DataFrame(descriptors).to_csv(out/"molecular_sd.csv",index=False)
    pd.DataFrame([dict(model=k, horizon=h, H0=v) for (k,h),v in h0.items()]).to_csv(out/"baseline_horizons.csv",index=False)
    return frames


def plots(frames,out):
    plt.rcParams.update({"font.size": 9, "axes.spines.top":False, "axes.spines.right":False,
                         "pdf.fonttype":42, "font.family":"DejaVu Sans"})
    fig, axes = plt.subplots(1, 2, figsize=(6.7,3.1), sharex=True, sharey=True, layout="constrained")
    rows = []
    for ax, label in zip(axes, ["Sweden","France"]):
        f = frames[label]
        assert ((f.os_time_months>36) | f.os_event.eq(1)).all()
        for group,q in f.groupby(pd.qcut(f.ridge36,5,labels=False),sort=True):
            n = len(q)
            deaths = (q.os_event.eq(1) & q.os_time_months.le(36)).sum()
            ci = binomtest(deaths,n).proportion_ci(method="wilson")
            avg = q.ridge36.mean()
            rows.append(dict(cohort=label,quintile=group+1,n=n,deaths=deaths,mean_prediction=avg,
                             observed=deaths/n,low=ci.low,high=ci.high))
            ax.errorbar(avg,deaths/n,yerr=[[deaths/n-ci.low],[ci.high-deaths/n]],capsize=3,
                        color="#0a6175",marker="o",lw=1.1,ms=4.7)
        ax.plot([0,.9],[0,.9],"--",lw=1,color="#787878")
        ax.set(title=label, xlabel="Mean predicted risk", xlim=(0,.9),ylim=(0,.9),aspect="equal")
    axes[0].set_ylabel("Observed 36-month mortality")
    fig.savefig(out/"calibration_quintiles.pdf"); plt.close(fig)
    pd.DataFrame(rows).to_csv(out/"quintiles.csv",index=False)

    f=frames["France"]
    outcome=(f.os_event.eq(1)&f.os_time_months.le(36)).to_numpy()
    curves=[]; updates=[]
    fig,axes=plt.subplots(1,3,figsize=(7.0,2.85),sharex=True,sharey=True,layout="constrained")
    for ax, (label, donors, title) in zip(axes, [
        ("original", [],"TCGA baseline"),("four", ["US","Japan","Canada","Sweden"],"Four donors"),
        ("no_japan", ["US","Canada","Sweden"],"Three donors\n(excluding Japan)")]):
        def model_frame(d):
            return d.rename(columns={"ridge36":"ridge", "clinical36":"clinical"})
        mult={"clinical":1.0, "ridge":1.0}
        if donors:
            donor = model_frame(pd.concat([frames[k] for k in donors],ignore_index=True))
            scales=factors(donor,np.ones((1,len(donor))))
            mult={key:float(value[0]) for key,value in scales.items()}
        strategies={key: -np.expm1(k*np.log1p(-f[key+"36"].to_numpy())) for key,k in mult.items()}
        for key, risk in strategies.items():
            updates.append(dict(baseline=label,model=key,multiplier=mult[key],mean_predicted=risk.mean(),
                                observed=outcome.mean(),brier=np.mean((risk-outcome)**2)))
        thresholds=np.arange(5,41)/100.
        for key, style, colour in [("clinical","--","#bf6900"),("ridge","-","#006477"),
                                   ("all",":","#555555"),("none","-.","#333333")]:
            line=[]
            for t in thresholds:
                select=(strategies[key]>=t) if key in strategies else np.repeat(key=="all",len(f))
                tp=np.sum(select & outcome); fp=np.sum(select & ~outcome)
                nb=(tp-fp*t/(1-t))/len(f)*100
                curves.append(dict(baseline=label,threshold=t,strategy=key,tp=tp,fp=fp,net_benefit_per100=nb))
                line.append(nb)
            ax.plot(100*thresholds,line,style,color=colour,label={"all":"Refer all","none":"Refer none",
                    "ridge":"Ridge","clinical":"Clinical"}[key], lw=1.3)
        ax.set(title=title,xlabel="Threshold (%)",xticks=[5,20,40])
    axes[0].set_ylabel("Net benefit per 100")
    axes[1].legend(loc="lower left",fontsize=7,frameon=False)
    fig.savefig(out/"decision_curves.pdf"); plt.close(fig)
    pd.DataFrame(curves).to_csv(out/"decision_curves.csv",index=False)
    pd.DataFrame(updates).to_csv(out/"donor_baseline.csv",index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("raw-run","sweden","france","moffitt","platform","tracerx"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--out",type=Path,default=HERE)
    a=parser.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    frames=add_predictions(a,a.out)
    plots(frames,a.out)
    with tempfile.TemporaryDirectory() as scratch:
        path=Path(scratch)/"predictions.csv"
        pd.concat(frames.values(),ignore_index=True).to_csv(path,index=False)
        subprocess.run([a.rscript,"--vanilla","--encoding=UTF-8",str(HERE/"metrics.R"),str(path),scratch],
                       cwd=a.raw_run,check=True)
        for filename in ("calibration.csv","horizon24.csv","moffitt_weights.csv","moffitt_ipcw.csv","support24.csv"):
            shutil.copyfile(Path(scratch)/filename,a.out/filename)
    comparisons=pd.read_csv(a.out/"horizon24.csv")
    original=comparisons[comparisons.cohort.isin(SETTINGS)].copy()
    original["cohort"]=original.cohort.map(SETTINGS)
    original["se"]=original.se_influence
    pooled=[]
    for (metric,reference), group in original.groupby(["metric","reference"]):
        pooled.append(dict(metric=metric,reference=reference,**pool_three(group)))
    pd.DataFrame(pooled).to_csv(a.out/"pooled24.csv",index=False)
    validate_scores(frames,a.out,a.raw_run)


if __name__ == "__main__":
    main()
