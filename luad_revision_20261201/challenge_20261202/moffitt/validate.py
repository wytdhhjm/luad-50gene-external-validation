"""Score both locked TCGA models in GSE72094 and bootstrap their paired difference."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
sys.path.insert(0, str(REV / "analysis"))
from independent_scores import score_group

HORIZON, REPEATS, SEED = 36, 2000, 720942026
CLINICAL = ["age", "male", "stage_ii"]
MODELS = ["clinical", "ranked50_ridge"]


def read_annotation(path, ncbi, genes):
    raw = path.read_text(encoding="utf-8")
    if "!platform_table_begin" in raw:
        raw = raw.split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    annotations = pd.read_csv(io.StringIO(raw), sep="\t", dtype=str, keep_default_na=False)
    assert len(annotations) == 60607 and annotations.ID.is_unique
    current = pd.read_table(ncbi, usecols=["GeneID", "Symbol"], dtype=str).set_index("GeneID").Symbol
    single = annotations.loc[annotations.EntrezGeneID.str.fullmatch(r"\d+")].copy()
    single["gene"] = single.EntrezGeneID.map(current)
    targets = single.loc[single.gene.isin(genes)].set_index("ID")
    if set(targets.gene) != genes:
        raise ValueError(f"Missing uniquely mapped genes: {sorted(genes-set(targets.gene))}")
    return targets


def extract(matrix, targets, genes):
    source, fields = {}, []
    with gzip.open(matrix, "rt", encoding="utf-8", newline="") as src:
        for row in csv.reader(src, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] == "!Sample_characteristics_ch1":
                fields.append(row[1:])
            elif row[0].startswith("!Sample_"):
                source[row[0]] = row[1:]
        assert source["!Sample_geo_accession"] == (header := next(csv.reader(src, delimiter="\t"))[1:])
        assert len(header) == len(set(header)) == 442 and set(source["!Sample_platform_id"]) == {"GPL15048"}
        assert all("adenocarcinoma" in x.lower() for x in source["!Sample_source_name_ch1"])
        assert all("IRON" in x for x in source["!Sample_data_processing"])
        recovered = {}
        for row in csv.reader(src, delimiter="\t"):
            if row and row[0] in targets.index:
                assert row[0] not in recovered and len(row) == 1 + len(header)
                recovered[row[0]] = [float(x) for x in row[1:]]
    assert set(recovered) == set(targets.index)
    patient_records = []
    for sample, columns in zip(header, zip(*fields)):
        traits = {k.lower(): v.strip() for k,v in (x.split(":",1) for x in columns if ":" in x)}
        patient_records.append([sample, traits["patient_id"], traits["age_at_diagnosis"], traits["gender"],
                                traits["stage"], traits["survival_time_in_days"], traits["vital_status"]])
    all_clin = pd.DataFrame(patient_records,columns=["sample","patient","age","sex","stage","days","status"]).set_index("sample")
    assert all_clin.patient.is_unique
    for field in ["age","days"]:
        all_clin[field] = pd.to_numeric(all_clin[field],errors="coerce")
    clin = all_clin.loc[all_clin.stage.isin(["1","1A","1B","2","2A","2B","I","IA","IB","II","IIA","IIB"]) &
                        all_clin.age.between(0,120,inclusive="right") & all_clin.days.gt(0) &
                        all_clin.sex.isin(["M","F"]) & all_clin.status.isin(["Dead","Alive"])].copy()
    clin["male"] = clin.sex.eq("M").astype(int)
    clin["stage_ii"] = clin.stage.isin(["2","2A","2B","II","IIA","IIB"]).astype(int)
    clin["os_time_months"] = clin.days * 12 / 365.25
    clin["os_event"] = clin.status.eq("Dead").astype(int)
    assert len(clin)==321
    expression = pd.DataFrame.from_dict(recovered,orient="index",columns=header)
    assert np.isfinite(expression.to_numpy()).all()
    variances = expression.var(axis=1,ddof=1)
    candidates = targets.loc[expression.index].assign(variance=variances)
    # Ties retain deposited matrix order, as in the original probe selection.
    reps = candidates.groupby("gene",sort=False).variance.idxmax()
    assert len(reps)==len(genes)==50
    expr = expression.loc[reps,clin.index].set_axis(reps.index)
    expr = pd.DataFrame(np.char.mod("%.7g",expr.to_numpy()).astype(float),index=expr.index,columns=expr.columns)
    assert expr.std(axis=1,ddof=1).gt(0).all()
    return clin, expr, candidates, reps


def resample(clin, predictions):
    t, e = clin.os_time_months.to_numpy(), clin.os_event.to_numpy(bool)
    times, idx = np.unique(t,return_inverse=True)
    case, control = e & (t<=HORIZON), t>HORIZON
    case_idx, at36 = idx[case], np.searchsorted(times,HORIZON,side="right")
    concordance = [(p[case][:,None]>p[control])+0.5*(p[case][:,None]==p[control]) for p in predictions]
    n = len(t)
    def scores(w):
        obs = np.bincount(idx,weights=w,minlength=len(times))
        dead = np.bincount(idx,weights=w*e,minlength=len(times))
        risk = np.cumsum(obs[::-1])[::-1]
        rate = np.divide(obs-dead,risk-dead,out=np.zeros_like(obs),where=risk>dead)
        g = np.r_[1.,np.cumprod(1.-rate)]
        if not (g[at36] > 0 and np.all(g[case_idx] > 0)):
            return None
        wc, wn = w[case]/g[case_idx], w[control]
        if not wc.sum() or not wn.sum():
            return None
        out = []
        for p,c in zip(predictions,concordance):
            b = (wc @ (1-p[case])**2 + (wn @ p[control]**2)/g[at36]) / n
            a = np.sum(c*wc[:,None]*wn[None,:]) / (wc.sum()*wn.sum())
            out.append([b,a])
        return np.array(out),g
    original, g = scores(np.ones(n))
    for row, p in zip(original, predictions):
        auc,brier=score_group(clin,p,HORIZON)
        np.testing.assert_allclose([brier,auc],row,rtol=0,atol=1e-12)
    rng = np.random.default_rng(SEED)
    bootstrap = []
    for _ in range(REPEATS):
        value = scores(np.bincount(rng.integers(n,size=n),minlength=n))
        if value is not None:
            bootstrap.append(value[0])
    if len(bootstrap)<0.99*REPEATS:
        raise ValueError("Insufficient support in bootstrap draws")
    estimates=np.vstack([original,original[1]-original[0]])
    draws=np.array(bootstrap)
    draws=np.concatenate([draws,(draws[:,1]-draws[:,0])[:,None,:]],axis=1)
    intervals=np.quantile(draws,[.025,.975],axis=0)
    rows=[]
    for i,obj in enumerate([*MODELS,"ridge_minus_clinical"]):
        for j,metric in enumerate(["brier","auc"]):
            rows.append(dict(target=obj,metric=metric,estimate=estimates[i,j],low=intervals[0,i,j],high=intervals[1,i,j]))
    info = dict(n=n, deaths_by_36=int(case.sum()), censored_by_36=int((~e & (t<=HORIZON)).sum()),
                observed_beyond_36=int(control.sum()), kg_at_36=float(g[at36]), max_ipcw=float(max(1/g[at36],np.max(1/g[case_idx]))),
                at_risk_12_24_36=[int(sum(t>=v)) for v in [12,24,36]], valid_draws=len(bootstrap),bootstrap_seed=SEED)
    return rows,info


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix",type=Path,required=True)
    parser.add_argument("--annotation",type=Path,required=True)
    parser.add_argument("--gene-info",type=Path,default=REV/"replay/resources/Homo_sapiens.gene_info.gz")
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--rscript",help="Optionally cross-check complete linear predictions and scores in R")
    args=parser.parse_args()
    coeffpath=REV/"ablation/results/coefficients.csv"; basepath=REV/"ablation/results/baselines.csv"
    coefs=pd.read_csv(coeffpath).query("model in @MODELS")
    base=pd.read_csv(basepath).set_index("model")
    genes=set(coefs.term)-set(CLINICAL)
    targets=read_annotation(args.annotation,args.gene_info,genes)
    clin,expr,candidates,reps=extract(args.matrix,targets,genes)
    z=expr.T
    x=pd.concat([clin[CLINICAL],(z-z.mean())/z.std(ddof=1)],axis=1)
    predictions=[]
    for model in MODELS:
        b=coefs.query("model==@model")
        assert len(b)==(3 if model=="clinical" else 53) and int(base.loc[model,"horizon_months"])==36
        risk=-np.expm1(-base.loc[model,"cumulative_baseline_hazard"]*np.exp(x[b.term].to_numpy()@b.coefficient.to_numpy()))
        assert np.isfinite(risk).all()
        predictions.append(risk)
    rows,info=resample(clin,predictions)
    args.out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(args.out/"metrics.csv",index=False)
    audit=candidates.assign(selected=candidates.index.isin(reps)).rename_axis("probe")
    audit[["EntrezGeneID","GeneSymbol","gene","variance","selected"]].to_csv(args.out/"probes.csv")
    info.update(platform="GPL15048",assayed=442,measured_panel=len(reps),number_of_candidate_probes=len(targets),
                clinical_mean_predicted=float(predictions[0].mean()),ridge_mean_predicted=float(predictions[1].mean()))
    info["sha256"]={}
    for name, path in [("GSE72094_series_matrix.txt.gz",args.matrix),("Homo_sapiens.gene_info.gz",args.gene_info),
                       ("coefficients.csv",coeffpath),("baselines.csv",basepath)]:
        with path.open("rb") as source:
            info["sha256"][name]=hashlib.file_digest(source,"sha256").hexdigest()
    info["platform_table_sha256"]=hashlib.sha256(read_table_bytes(args.annotation)).hexdigest()
    (args.out/"audit.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
    from censoring_sensitivity import check as stage_censoring
    sensitivity,stage_support=stage_censoring(clin,predictions)
    sensitivity.to_csv(args.out/"stage_censoring.csv",index=False)
    stage_support.to_csv(args.out/"stage_support.csv",index=False)
    if args.rscript:
        with tempfile.TemporaryDirectory() as work:
            private=Path(work)/"inputs.csv"
            checkdata=clin[CLINICAL+["os_time_months","os_event"]].join(expr.T)
            for model,p in zip(MODELS,predictions):
                checkdata[model]=p
            checkdata.to_csv(private,index=False)
            subprocess.run([args.rscript,"--vanilla",str(HERE/"independent.R"),str(private),
                            str(coeffpath),str(basepath),str((args.out/"r_check.csv").resolve())],check=True)
            computed=pd.read_csv(args.out/"r_check.csv")
            assert computed.max_probability_discrepancy.max()<1e-12
            for i,name in enumerate(MODELS):
                for j,metric in enumerate(["brier","auc"]):
                    np.testing.assert_allclose(computed.loc[computed.model.eq(name),metric].iloc[0],
                                               rows[2*i+j]["estimate"],atol=1e-10,rtol=0)
    print(pd.DataFrame(rows).to_string(index=False));print(json.dumps(info,indent=2))


def read_table_bytes(path):
    raw=path.read_text(encoding="utf-8")
    if "!platform_table_begin" in raw:
        raw=raw.split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    return raw.encode("utf-8")


if __name__=="__main__":
    main()
