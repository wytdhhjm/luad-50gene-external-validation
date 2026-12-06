"""External test of the pre-specified policy in the Grenoble surgical series."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
UTILITY = HERE.parents[1]
sys.path.insert(0, str(UTILITY))
from decision import CLINICAL, HORIZON, REV, RIDGE, cohort_inputs, digest, net_benefit, predict, resample_weights

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30219/matrix/GSE30219_series_matrix.txt.gz"
MATRIX_SHA = "c587ad74755691a6084d0d8fc57213e88e44cc98bce7ac910b89cc0b88bacc42"
THRESHOLD, LOWER, UPPER = .20, .15, .25
REPEATS, SEED = 2000, 302192026
TARGET = "GSE30219"


def metadata(stream):
    m, characteristics = {}, []
    for line in stream:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith("!Sample_"):
            k, *values = next(csv.reader([line], delimiter="\t"))
            if k == "!Sample_characteristics_ch1":
                characteristics.append(values)
            else:
                m[k] = values
    return m, characteristics


def clinical_frame(meta, chars):
    rows = []
    for sample, values in zip(meta["!Sample_geo_accession"], zip(*chars)):
        fields = dict(v.lower().split(": ", 1) for v in values if ": " in v)
        if fields.get("histology") != "adc" or fields.get("tissue") != "lung tumour":
            continue
        t, n, m = (fields[k] for k in ("pt stage", "pn stage", "pm stage"))
        # Broad historical grouping. T3N1M0 is IIIA.
        early = m == "m0" and (t, n) in {("t1","n0"),("t2","n0"),("t1","n1"),
                                          ("t2","n1"),("t3","n0")}
        if not early:
            assert (t, n, m) == ("t3", "n1", "m0")
        sex = {"m": 1, "f": 0}[fields["gender"]]
        rows.append(dict(sample_id=sample, early=early, stage_ii=int(t=="t3" or n=="n1"),
                         male=sex, age=float(fields["age at surgery"]),
                         os_time_months=float(fields["follow-up time (months)"]),
                         os_event={"alive":0,"dead":1}[fields["status"]]))
    frame = pd.DataFrame(rows).set_index("sample_id", verify_integrity=True)
    assert (frame.age > 0).all() and (frame.os_time_months >= 0).all() and not frame.isna().any().any()
    return frame


def chip_labels(meta, ids):
    selected = set(ids)
    out = set()
    for sid, name in zip(meta["!Sample_geo_accession"], meta.get("!Sample_supplementary_file", [])):
        if sid in selected:
            # GEO prefixes the original basename with the series-specific GSM accession.
            label = re.sub(r"^GSM\d+[_-]?", "", name.rsplit("/",1)[-1], flags=re.I)
            label = re.sub(r"\.cel(?:\.gz)?$", "", label, flags=re.I)
            if label and label.upper() != "NONE":
                out.add(label.upper())
    return out


def read_target(matrix, public, genes):
    platforms = public/"platforms"
    genes_by_id = pd.read_table(platforms/"Homo_sapiens.gene_info.gz", usecols=["GeneID","Symbol"],
                                dtype=str).set_index("GeneID").Symbol
    with sqlite3.connect(platforms/"hgu133plus2.sqlite") as conn:
        mapping = pd.read_sql("select probe_id, gene_id, is_multiple from probes",conn)
    single = mapping.loc[mapping.is_multiple.eq(0)].copy()
    single["symbol"] = single.gene_id.astype(str).map(genes_by_id)
    desired = single.dropna(subset=["symbol"]).drop_duplicates("probe_id",keep="last")
    desired = desired.loc[desired.symbol.isin(genes)].set_index("probe_id").symbol
    with gzip.open(matrix, "rt", encoding="utf-8", newline="") as handle:
        meta, chars = metadata(handle)
        assert set(meta["!Sample_platform_id"]) == {"GPL570"} and len(meta["!Sample_geo_accession"])==307
        assert all("RMA" in s for s in meta["!Sample_data_processing"])
        clinical = clinical_frame(meta, chars)
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)[1:]
        assert header == meta["!Sample_geo_accession"]
        sel = [header.index(s)+1 for s in clinical.index]
        records = {}
        for row in reader:
            if row[0] in desired.index:
                assert len(row) == len(header)+1 and row[0] not in records
                records[row[0]] = [float(row[i]) for i in sel]
    vals = pd.DataFrame.from_dict(records, orient="index",columns=clinical.index)
    assert np.isfinite(vals).all().all() and len(vals)>50
    var = pd.DataFrame({"symbol":desired.loc[vals.index],"var":vals.var(axis=1,ddof=1)})
    representatives = var.groupby("symbol",sort=False)["var"].idxmax()
    early = clinical[clinical.early].copy()
    assert set(representatives.index)==genes and len(early)==84 and early.stage_ii.sum()==3
    assert len(clinical) - len(early) == 1
    expr = vals.loc[representatives,early.index].set_axis(representatives.index)
    expr = pd.DataFrame(np.char.mod("%.7g", expr.to_numpy()).astype(float),index=expr.index,columns=expr.columns)
    assert expr.std(axis=1).gt(0).all()
    return early, expr, meta, representatives, len(vals)


def factors(donor, weights):
    time = donor.os_time_months.to_numpy()
    event = donor.os_event.eq(1).to_numpy()
    event_times = np.unique(time[(time<=HORIZON) & event])
    deaths = weights @ ((time[:,None]==event_times) & event[:,None]).astype(float)
    risk_set = time[:,None]>=event_times
    output = {}
    for model in ["clinical","ridge"]:
        intensity = -np.log1p(-donor[model].to_numpy())
        denominator = weights @ (risk_set * intensity[:,None])
        hazard = np.divide(deaths, denominator, out=np.zeros_like(deaths),where=denominator>0)
        output[model] = hazard.sum(axis=1)
    return output


def policy(frame, factors):
    probabilities = {}
    for model in ["clinical","ridge"]:
        p = frame[model].to_numpy()
        probabilities[model] = -np.expm1(factors[model][:,None] * np.log1p(-p))
    clinical, universal = probabilities["clinical"], probabilities["ridge"]
    tested = (clinical>=LOWER) & (clinical<=UPPER)
    selective = np.where(tested,universal,clinical)
    score = {"clinical":clinical,"universal":universal,"selective":selective}
    masks = {key:prob>=THRESHOLD for key,prob in score.items()}
    masks["all"], masks["none"] = np.ones_like(tested), np.zeros_like(tested)
    return score, masks, tested


def evaluate(label, frame, scale, weights, patterns):
    p, positive, tested = policy(frame, scale)
    dead = frame.os_event.eq(1).to_numpy() & frame.os_time_months.le(HORIZON).to_numpy()
    assert np.all(dead | frame.os_time_months.gt(HORIZON).to_numpy())
    benefit = {}
    classification, outcomes, performance = [], [], []
    for name, mask in positive.items():
        true = (mask*weights) @ dead.astype(float)
        false = (mask*weights) @ (~dead).astype(float)
        benefit[name] = (true-false*THRESHOLD/(1-THRESHOLD))/len(frame)
        classification.append(dict(baseline=label,strategy=name,assessed=int(mask[0].sum()),
                                   tests={"universal":len(frame),"selective":int(tested[0].sum())}.get(name,0),
                                   assessed_deaths=int(true[0]),assessed_alive=int(false[0])))
        independent = net_benefit(frame,mask[0],THRESHOLD,np.ones((1,len(frame)),dtype=int))[0][0]
        np.testing.assert_allclose(independent,benefit[name][0],rtol=0,atol=1e-12)
        if name in p:
            performance.append(dict(baseline=label,strategy=name,
                                    mean_predicted=p[name][0].mean(),observed_risk=dead.mean(),
                                    brier=np.mean((dead-p[name][0])**2)))
    movement=[]
    for ref in ["clinical","universal"]:
        for direction,mask in [("up",positive["selective"][0]&~positive[ref][0]),
                               ("down",~positive["selective"][0]&positive[ref][0])]:
            movement.append(dict(baseline=label,strategy="selective",reference=ref,direction=direction,
                                 n=int(mask.sum()),deaths=int(dead[mask].sum()),censored=0,
                                 alive=int((~dead[mask]).sum())))
    for name,reference in patterns:
        delta = 100*(benefit[name] if reference=="absolute" else benefit[name]-benefit[reference])
        assert np.isfinite(delta).all()
        lo,hi=np.quantile(delta[1:],[.025,.975])
        outcomes.append(dict(baseline=label,strategy=name,reference=reference,per_100=delta[0],
                             low=lo,high=hi,replicates=len(delta)-1))
    return p, benefit, outcomes, classification, movement, performance


def run(args):
    out = args.out
    out.mkdir(parents=True,exist_ok=True)
    fit = REV/"ablation/results"
    coefs = pd.read_csv(fit/"coefficients.csv").query("model in ['clinical',@RIDGE]")
    base = pd.read_csv(fit/"baselines.csv").set_index("model").loc[["clinical",RIDGE]]
    genes = set(coefs.term)-set(CLINICAL)
    assert len(genes)==50
    assert digest(args.matrix)==MATRIX_SHA, "Unexpected GSE30219 series matrix"
    early,expr,meta,reps,probes = read_target(args.matrix,args.raw_run/"公共数据",genes)
    data = predict(early,expr,coefs,base).rename(columns={RIDGE:"ridge"}).join(early)
    donors = list(cohort_inputs(args.raw_run,args.sweden,fit))
    donor = pd.concat([d for _,d in donors],verify_integrity=True)
    assert len(donor)==585 and not set(data.index)&set(donor.index)
    chips = chip_labels(meta,early.index)
    lab_by_gsm = dict(zip(meta["!Sample_geo_accession"],meta["!Sample_description"]))
    lab = {lab_by_gsm[s].strip().upper() for s in early.index}
    assert len(lab)==len(early) and all(re.fullmatch(r"[CE]BA_\d+[A-Z]?",s) for s in lab)
    overlap_counts = {}
    for name, c in donors:
        gse = name.split()[0]
        source = args.sweden if gse=="GSE37745" else args.raw_run/"公共数据"/gse/(gse+"_series_matrix.txt.gz")
        with gzip.open(source,"rt",encoding="utf-8") as fh:
            old, _ = metadata(fh)
        labels = chip_labels(old,c.index)
        # French CEL filenames are GSM-only; the source lab uses CBA_ and EBA_ identifiers.
        selected = [i for i,s in enumerate(old["!Sample_geo_accession"]) if s in c.index]
        source_strings = [v[i].upper() for k,v in old.items() if k in
                          ["!Sample_title","!Sample_description","!Sample_supplementary_file"]
                          for i in selected]
        source_labs = set(re.findall(r"\b[CE]BA_\d+[A-Z]?\b"," ".join(source_strings)))
        overlap_counts[name] = dict(donor_raw_labels=len(labels),common_raw=len(chips & labels),
                                    common_lab_labels=len(lab & source_labs))
        assert not chips & labels
        assert not lab & source_labs
    rng = np.random.default_rng(SEED)
    draws = np.concatenate([resample_weights(len(d),rng,REPEATS) for _,d in donors],axis=1)
    weight_donor = np.vstack([np.ones(len(donor),dtype=int), draws])
    weight_test = np.vstack([np.ones(len(data),dtype=int), resample_weights(len(data),rng,REPEATS)])
    updated = factors(donor,weight_donor)
    pairs = [(s,"absolute") for s in ["clinical","universal","selective","all","none"]]
    pairs += [("selective",s) for s in ["clinical","universal","all","none"]]+[("universal","clinical")]
    output = {k:[] for k in ("net_benefit","classified","movement","performance")}
    paired = {}
    with tempfile.TemporaryDirectory() as scratch:
        temp = Path(scratch)
        donor.to_csv(temp/"donors.csv",index=False)
        for label,scale in [("original",{k:np.ones(REPEATS+1) for k in updated}),("updated",updated)]:
            p,paired[label],*reports = evaluate(label,data,scale,weight_test,pairs)
            for key,report in zip(output,reports):
                output[key].extend(report)
            inp = data[["os_time_months","os_event"]].copy()
            for k in p:
                inp[k] = p[k][0]
            inp.to_csv(temp/(label+".csv"),index=False)
        subprocess.run([args.rscript,"--vanilla",str(HERE/"independent.R"),str(temp),str(args.raw_run)],check=True)
        r = pd.read_csv(temp/"ref.csv")
        nb = pd.DataFrame(output["net_benefit"]).query("reference=='absolute'")
        check = nb.merge(r,on=["baseline","strategy"],validate="one_to_one")
        assert len(check)==10
        np.testing.assert_allclose(check.per_100,100*check.r_net_benefit,rtol=0,atol=1e-11)
        r_factors = pd.read_csv(temp/"tau.csv").set_index("model").tau
        for k in updated:
            np.testing.assert_allclose(updated[k][0],r_factors[k],rtol=0,atol=1e-12)
    for key,rows in output.items():
        pd.DataFrame(rows).to_csv(out/(key+".csv"),index=False)
    baseline_changes = []
    for strategy in ["clinical","selective","universal"]:
        difference = 100*(paired["updated"][strategy]-paired["original"][strategy])
        low,high = np.quantile(difference[1:],[.025,.975])
        baseline_changes.append(dict(strategy=strategy,contrast="updated_minus_original",
                                     per_100=difference[0],low=low,high=high,replicates=REPEATS))
    pd.DataFrame(baseline_changes).to_csv(out/"update_effects.csv",index=False)
    check[["baseline","strategy","per_100","r_net_benefit"]].to_csv(out/"reference_checks.csv",index=False)
    reps.sort_index().rename("probe_id").to_csv(out/"probes.csv",index_label="gene")
    flags = dict(matrix_url=URL,matrix_sha256=digest(args.matrix),eligible=len(data),gene_count=len(reps),
                 platform="GPL570",mapped_probes=probes,n_arrays=307,n_complete_adeno=85,stage_I=int((early.stage_ii==0).sum()),
                 stage_II=int(early.stage_ii.sum()),deaths_by_36=int((data.os_event.eq(1)&data.os_time_months.le(36)).sum()),
                 censored_by_36=int((data.os_event.eq(0)&data.os_time_months.le(36)).sum()),target_raw_labels=len(chips),
                 target_informative_cel_labels=sorted(chips),target_unique_lab_labels=len(lab),
                 same_GSM=0,raw_labels_vs_donors=overlap_counts,donor_counts={k:len(d) for k,d in donors},
                 baseline_multipliers={k:float(scale[0]) for k,scale in updated.items()},
                 r_survival_multipliers={k:float(v) for k,v in r_factors.items()},random_seed=SEED,
                 coefficient_sha256=digest(fit/"coefficients.csv"),baseline_sha256=digest(fit/"baselines.csv"),
                 bimap_sha256=digest(args.raw_run/"公共数据/platforms/hgu133plus2.sqlite"),
                 gene_info_sha256=digest(args.raw_run/"公共数据/platforms/Homo_sapiens.gene_info.gz"))
    (out/"source_checks.json").write_text(json.dumps(flags,indent=2)+"\n",encoding="utf-8")
    print(pd.DataFrame(output["net_benefit"]).query("strategy=='selective' and reference=='clinical'").to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix",type=Path,required=True)
    p.add_argument("--sweden",type=Path,required=True)
    p.add_argument("--raw-run",type=Path,required=True)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--out",type=Path,default=HERE/"results")
    run(p.parse_args())
