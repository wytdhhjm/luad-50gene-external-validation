"""Verify GEO feature processing, transport frozen coefficients, then evaluate in R."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
from urllib.request import urlopen

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37745/matrix/GSE37745_series_matrix.txt.gz"
MATRIX_SHA = "9a448a7f41796f4f664f5cfd343f1e962e63d5783268ae980b20c9e02c094ea8"
MODELS = ["clinical", "shedden_combined", "enet_combined", "enet_combined_1se", "top5", "top10", "top20", "top50"]


def digest(p):
    with p.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load_series(matrix, public):
    meta = {}
    characteristics = []
    with gzip.open(matrix, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            row = next(csv.reader([line], delimiter="\t"))
            if row[0] == "!Sample_characteristics_ch1":
                characteristics.append(row[1:])
            elif row[0].startswith("!Sample_"):
                meta[row[0]] = row[1:]
        probes = pd.read_csv(handle, sep="\t", index_col=0, skipfooter=1, engine="python")
    assert meta["!Sample_geo_accession"] == list(probes.columns)
    assert set(meta["!Sample_platform_id"]) == {"GPL570"} and len(probes.columns) == 196
    assert len(set(meta["!Sample_title"])) == len(probes.columns)
    assert all("RMA" in x for x in meta["!Sample_data_processing"])
    groups = []
    for sample, fields in zip(probes.columns, zip(*characteristics)):
        rec = dict(v.split(": ", 1) for v in fields)
        groups.append(dict(sample_id=sample, age=float(rec["age"]), sex=rec["gender"],
                           histology=rec["histology"], stage=rec["tumor stage"],
                           os_time_months=float(rec["days to determined death status"])/30.4375,
                           os_event={"yes":1,"no":0}[rec["dead"]]))
    clinical = pd.DataFrame(groups).set_index("sample_id", verify_integrity=True)
    adeno = clinical.loc[(clinical.histology=="adeno") & clinical.age.gt(0)
                         & clinical.os_time_months.ge(0) & clinical.sex.isin(["male","female"])].copy()
    assert set(adeno.stage) <= {"1a","1b","2a","2b","3a","3b","4"}
    early = adeno.loc[adeno.stage.isin(["1a","1b","2a","2b"])].copy()
    early["stage_ii"] = early.stage.str.startswith("2").astype(int)
    early["male"] = early.sex.eq("male").astype(int)
    assert len(early)==89 and sum(early.os_event.eq(1) & early.os_time_months.le(36))==33
    # Equivalent to the primary script's non-outcome-based probe collapse.
    plat = public/"platforms"
    genes = pd.read_table(plat/"Homo_sapiens.gene_info.gz", usecols=["GeneID","Symbol"], dtype="str")
    gene_symbols = genes.set_index("GeneID").Symbol
    with sqlite3.connect(plat/"hgu133plus2.sqlite") as con:
        mapping = pd.read_sql("SELECT probe_id, gene_id, is_multiple FROM probes",con)
    single = mapping.loc[mapping.is_multiple.eq(0)].copy()
    single["symbol"] = single.gene_id.astype(str).map(gene_symbols)
    probe_symbols = single.dropna(subset=["symbol"]).drop_duplicates("probe_id",keep="last").set_index("probe_id").symbol
    probes = probes.loc[probes.index.isin(probe_symbols.index), adeno.index]
    assert np.isfinite(probes.to_numpy()).all() and probes.index.is_unique
    tmp = pd.DataFrame({"symbol":probe_symbols.loc[probes.index], "var":probes.var(axis=1)})
    reps = tmp.groupby("symbol",sort=False)["var"].idxmax()
    expr = probes.loc[reps, early.index].set_axis(reps.index)
    # The original pipeline stored expression values to seven significant digits.
    expr = pd.DataFrame(np.char.mod("%.7g",expr.to_numpy()).astype(float), index=expr.index, columns=expr.columns)
    return early, expr, len(adeno)


def original_clinical(data, predictions):
    o = pd.read_csv(data/"clinical/GSE50081.csv").set_index("sample_id")
    c = o.loc[predictions.index].copy()
    c["male"] = c.sex.eq("male").astype(int)
    c["stage_ii"] = predictions.stage_num.eq(2).astype(int)
    return c


def predict(clinical, expr, clusters, coefficients, baselines):
    required = set(coefficients.term) - {"age","male","stage_ii",*clusters}
    cluster_members = {k for genes in clusters.values() for k in genes}
    available = expr.index.intersection(required | cluster_members)
    mat = expr.loc[available,clinical.index].T
    z = (mat-mat.mean()) / mat.std(ddof=1).replace(0,1)
    z = pd.concat([clinical[["age","male","stage_ii"]],z],axis=1)
    for cluster, members in clusters.items():
        if set(members) <= set(z.columns):
            score = z[members].mean(axis=1)
            if score.std(ddof=1) > 0:
                z[cluster] = (score - score.mean())/score.std(ddof=1)
    assert np.isfinite(z.to_numpy()).all()
    predictions = clinical[["os_time_months","os_event"]].copy()
    status = []
    for model in MODELS:
        beta = coefficients[coefficients.model.eq(model)].set_index("term").coefficient
        assert beta.index.is_unique
        missing = set(beta.index)-set(z.columns)
        gene_count = len(set(beta.index)-{"age","male","stage_ii"})
        if not len(beta) or (model.startswith("enet") and gene_count==0):
            decision = "no transcriptomic increment fitted"
        elif missing:
            decision = "frozen predictors unavailable"
        else:
            cumhaz = baselines.loc[model,"cumulative_baseline_hazard"] * np.exp(z[beta.index] @ beta)
            predictions[model] = -np.expm1(-cumhaz)
            decision = "evaluated"
        status.append(dict(model=model, status=decision, coefficients=len(beta), missing="|".join(sorted(missing))))
    return predictions, status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, required=True,
                        help="Directory containing frozen model coefficients, baselines, predictions and performance")
    parser.add_argument("--project-root", type=Path, default=ROOT, help="Directory with public annotation inputs and R libraries")
    parser.add_argument("--analysis-data", type=Path, help="Clinical, expression and common gene outputs from preparation")
    parser.add_argument("--matrix", type=Path, help="GEO GSE37745 series matrix file")
    parser.add_argument("--download", action="store_true", help="Retrieve the GEO matrix if it is absent")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default=shutil.which("Rscript") or "Rscript")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    root = args.project_root.resolve()
    public = root/"公共数据"
    data = args.analysis_data or root/"分析数据"
    args.matrix = args.matrix or root/"recalibration_study/data/raw/GSE37745_series_matrix.txt.gz"
    modeldir = args.model_dir.resolve()
    coefs = pd.read_csv(modeldir/"model_coefficients_complete.csv")
    baselines = pd.read_csv(modeldir/"model_baselines.csv").set_index("model")
    assert baselines.horizon_months.eq(36).all()
    common = set((data/"common_genes.txt").read_text().splitlines())
    signatures = sorted((public/"signatures").glob("SHEDDEN*.gmt"))
    clusters = {}
    for s in signatures:
        cluster = s.stem.split("_")[-1]
        members = s.read_text().split()[2:]
        clusters[cluster] = list(dict.fromkeys(g for g in members if g in common))
    assert set(clusters)=={"A4","A5","A6","A12"}
    if args.download and not args.matrix.is_file():
        args.matrix.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.matrix.parent) as td:
            part=Path(td)/"matrix.gz"
            with urlopen(MATRIX_URL,timeout=120) as resp, part.open("wb") as handle:
                shutil.copyfileobj(resp,handle)
            assert digest(part)==MATRIX_SHA
            part.replace(args.matrix)
    if not args.matrix.is_file():
        raise FileNotFoundError(f"Download the GEO series matrix from {MATRIX_URL} to {args.matrix}")
    assert digest(args.matrix)==MATRIX_SHA
    clin, expr, adeno_count = load_series(args.matrix,public)
    saved = pd.read_csv(modeldir/"predictions_36m.csv")
    original = saved.loc[saved.cohort.eq("GSE50081")].set_index("sample_id", verify_integrity=True)
    assert len(original)==127
    old_clin = original_clinical(data, original)
    orig_expr = pd.read_table(data/"expression/GSE50081.tsv.gz",index_col=0)
    base_pred, reference_status = predict(old_clin,orig_expr,clusters,coefs,baselines)
    scoring_models = [x["model"] for x in reference_status if x["status"]=="evaluated"]
    max_patient_diff = float(abs(base_pred[scoring_models]-original[scoring_models]).max().max())
    assert max_patient_diff < 1e-8, max_patient_diff
    pred, status = predict(clin,expr,clusters,coefs,baselines)
    original_ids = set()
    for table in (data/"clinical").glob("*.csv"):
        original_ids.update(pd.read_csv(table,usecols=["sample_id"]).sample_id)
    overlap = set(clin.index) & original_ids
    assert not overlap
    cluster_coverage = {k:{"expected":len(v),"found":sum(m in expr.index for m in v)} for k,v in clusters.items()}
    metadata = dict(matrix_url=MATRIX_URL,publications=["https://pubmed.ncbi.nlm.nih.gov/23032747/"],
                    array="GPL570",source_processing="RMA; deposited log scale",source_records=196,
                    complete_adenocarcinoma_all_stages=adeno_count,eligible=len(clin),cases_36m=int(sum((clin.os_time_months<=36)&clin.os_event.eq(1))),
                    earlier_censored=int(sum(clin.os_time_months.le(36)&clin.os_event.eq(0))),
                    stage_I=int(sum(clin.stage_ii==0)), stage_II=int(sum(clin.stage_ii==1)), overlapping_study_sample_identifiers=len(overlap),
                    gse50081_test_patients=len(original),max_abs_reference_patient_prediction_error=max_patient_diff,
                    cluster_coverage=cluster_coverage,source_sha256=digest(args.matrix),
                    annotation_sha256={p.name:digest(p) for p in [public/"platforms"/"Homo_sapiens.gene_info.gz",public/"platforms"/"hgu133plus2.sqlite",*signatures]},
                    model_sha256={p:digest(modeldir/p) for p in ["model_coefficients_complete.csv","model_baselines.csv","predictions_36m.csv","performance_main.csv"]})
    with tempfile.TemporaryDirectory() as tmp:
        temp = Path(tmp)
        for label,tab in [("reference", base_pred),("GSE37745", pred)]:
            tab.to_csv(temp/(label+".csv"),index=False)
        subprocess.run([args.rscript,"--vanilla",str(HERE/"score.R"),str(temp),str(modeldir),str(out)],check=True,cwd=root)
    # No early censoring here. Direct pair counting and mean quadratic loss
    # therefore provide an independent check of all seven absolute endpoints.
    actual = pd.read_csv(out/"performance.csv").set_index("model")
    cases = pred.os_time_months.le(36) & pred.os_event.eq(1)
    assert (cases | pred.os_time_months.gt(36)).all()
    manual = []
    for model in actual.index:
        arr = pred[model].to_numpy()
        dif = arr[cases, None] - arr[~cases][None, :]
        auc = float(((dif > 0) + .5*(dif == 0)).mean())
        brier = float(np.mean((arr-cases.to_numpy(dtype=float))**2))
        np.testing.assert_allclose([auc,brier],actual.loc[model,["auc","brier"]],atol=1e-12,rtol=0)
        manual.append(dict(model=model,auc_from_event_control_pairs=auc,brier_from_squared_errors=brier))
    pd.DataFrame(manual).to_csv(out/"direct_score_checks.csv",index=False)
    (out/"input_checks.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="utf-8")
    pd.DataFrame(status).to_csv(out/"feature_availability.csv",index=False)
    print(json.dumps(metadata, indent=2))


if __name__=="__main__":
    main()
