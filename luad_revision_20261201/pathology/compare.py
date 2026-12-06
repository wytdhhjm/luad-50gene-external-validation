"""Refit clinical terms in TCGA and test a frozen molecular offset at 36 months."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parent
sys.path.insert(0, str(REV))
sys.path.insert(0, str(REV / "clinical_utility"))
from ablation.component_check import breslow36, original_inputs
from analysis.independent_scores import score_group
from decision import CLINICAL, RIDGE, digest, resample_weights
from inputs import read_pathology, write_field_audit
from recalibrated.fresh.grenoble import MATRIX_SHA, read_target

TRAIN = "TCGA-LUAD"
TARGETS = ["GSE68465 external", "GSE50081", "GSE30219"]
MODELS = ["tn", "tn_genes", "coarse", "coarse_genes", "frozen_clinical", "frozen_genes"]
PAIRS = [("tn_genes", "tn"), ("coarse_genes", "coarse"), ("frozen_genes", "frozen_clinical")]
REPEATS = 2000


def inputs(raw, france):
    public, data = raw / "公共数据", raw / "分析数据"
    fit = REV / "ablation/results"
    coefficients = pd.read_csv(fit / "coefficients.csv")
    frozen = {key: coefficients[coefficients.model.eq(key)].set_index("term").coefficient
              for key in ["clinical", RIDGE]}
    h0 = pd.read_csv(fit / "baselines.csv").set_index("model").cumulative_baseline_hazard
    archived = pd.read_csv(data / "modeling_v2/predictions_36m.csv")
    gene_beta = frozen[RIDGE].drop(CLINICAL)
    assert len(gene_beta) == 50 and gene_beta.index.is_unique
    assert digest(france) == MATRIX_SHA
    for cohort in [TRAIN, *TARGETS]:
        source = cohort.split()[0]
        if cohort == "GSE30219":
            clinic, expr, *_ = read_target(france, public, set(gene_beta.index))
            path = france
        else:
            clinic, expr, _ = original_inputs(data, archived, gene_beta.index, cohort)
            path = (public / "TCGA-LUAD_PanCancerAtlas/data_clinical_patient.txt"
                    if cohort == TRAIN else public / source / (source + "_series_matrix.txt.gz"))
        # Preserve the original expression reference before restricting to paired T/N.
        genes = expr.loc[gene_beta.index, clinic.index].T
        molecular = ((genes - genes.mean()) / genes.std(ddof=1).replace(0,1)) @ gene_beta
        pathology = read_pathology(cohort, path, clinic.index)
        paired = pathology[["t_stage","n_stage"]].notna().all(axis=1)
        eligible = clinic[["age","male","stage_ii","os_time_months","os_event"]].copy()
        eligible["molecular"] = molecular
        eligible["t2"] = pathology.t_stage.eq(2).astype(int)
        eligible["t3plus"] = pathology.t_stage.ge(3).astype(int)
        eligible["npos"] = pathology.n_stage.gt(0).astype(int)
        for key, name in [("clinical","frozen_clinical"), (RIDGE,"frozen_genes")]:
            linear = eligible[CLINICAL] @ frozen[key].loc[CLINICAL]
            if key == RIDGE:
                linear += molecular
            eligible[name] = -np.expm1(-h0.loc[key] * np.exp(linear))
        assert np.isfinite(eligible.to_numpy(dtype=float)).all()
        eligible["cohort"] = cohort
        yield eligible.loc[paired].rename_axis("sample_id").reset_index()


def bootstrap_scores(frame, weights):
    time = frame.os_time_months.to_numpy()
    event = frame.os_event.to_numpy(dtype=bool)
    order = np.argsort(time, kind="stable")
    times, first = np.unique(time[order], return_index=True)
    freq = weights[:,order]
    total = np.add.reduceat(freq, first, axis=1)
    deaths = np.add.reduceat(freq*event[order], first, axis=1)
    risksets = total[:,::-1].cumsum(axis=1)[:,::-1]
    denominator = risksets-deaths
    jumps = np.divide(total-deaths, denominator, out=np.zeros_like(total,dtype=float),
                      where=denominator>0)
    g = np.column_stack((np.ones(len(weights)), np.cumprod(1-jumps, axis=1)))
    cases = event & (time <= 36)
    controls = time > 36
    g_cases = g[:,np.searchsorted(times,time[cases],side="left")]
    g_controls = g[:,np.searchsorted(times,36,side="right")]
    assert (g_cases>0).all() and (g_controls>0).all()
    case_weights = weights[:,cases] / g_cases
    control_counts = weights[:,controls]
    pairs = case_weights.sum(axis=1) * control_counts.sum(axis=1)
    assert (pairs>0).all()
    scores = {}
    for model in MODELS:
        risk = frame[model].to_numpy()
        high, low = risk[cases], risk[controls]
        concordance = (high[:,None]>low[None,:]) + 0.5*(high[:,None]==low[None,:])
        scores[model,"auc"] = (case_weights * (control_counts @ concordance.T)).sum(axis=1) / pairs
        scores[model,"brier"] = ((case_weights @ ((1-high)**2))
                                 + (control_counts @ (low**2)) / g_controls) / weights.sum(axis=1)
    return scores


def summarize(draws):
    assert len(draws) == REPEATS+1 and np.isfinite(draws).all()
    low, high = np.quantile(draws[1:], [0.025,0.975])
    return dict(estimate=draws[0], low=low, high=high, replicates=REPEATS)


def require_match(checks, cohort, model, source, actual, expected, tolerance=1e-10):
    error = float(np.max(np.abs(np.asarray(actual)-np.asarray(expected))))
    if not np.isfinite(error) or error > tolerance:
        raise ValueError(f"{cohort} {model} {source}: maximum error {error}")
    checks.append(dict(cohort=cohort, model=model, comparison=source, max_absolute_error=error))


def check_baselines(train, coefs, baseline, checks):
    for row in baseline.itertuples():
        beta = coefs[coefs.model.eq(row.model)].set_index("term").coefficient
        require_match(checks, TRAIN, row.model, "breslow_baseline",
                      breslow36(train, (train[beta.index] @ beta).to_numpy()), row.baseline_h36)


def evaluate(predictions, r_score, checks):
    usa_can = pd.read_csv(REV / "ablation/results/core_performance.csv").set_index(["cohort","model"])
    france = pd.read_csv(REV / "clinical_utility/skill_followup/results/rank_france_models.csv")
    france = france[france.baseline.eq("original")].set_index("model")
    rng = np.random.default_rng(20261201)
    performance, contrasts, interaction = [], [], []
    for cohort in TARGETS:
        frame = predictions[predictions.cohort.eq(cohort)].sort_values("sample_id")
        assert frame.sample_id.is_unique and not frame.isna().any().any()
        n = len(frame)
        weights = np.vstack((np.ones(n,dtype=np.int32), resample_weights(n,rng,REPEATS)))
        draws = bootstrap_scores(frame, weights)
        for model in MODELS:
            values = [draws[model,m][0] for m in ["auc","brier"]]
            require_match(checks,cohort,model,"independent_point",values,
                          score_group(frame,frame[model].to_numpy()))
            # Explicit duplicate patient rows verify multiplicities, tied risk scores
            # and the re-estimated censoring distribution in bootstrap replicates.
            boot_diffs = []
            for replicate in [1,REPEATS//2,REPEATS]:
                expanded = frame.iloc[np.repeat(np.arange(n),weights[replicate])]
                direct = score_group(expanded,expanded[model].to_numpy())
                boot_diffs.extend(draws[model,m][replicate]-v
                                  for m,v in zip(["auc","brier"],direct))
            require_match(checks,cohort,model,"three_expanded_patient_bootstraps",boot_diffs,0.)
            reference = r_score.loc[(cohort,model), "estimate"]
            require_match(checks,cohort,model,"riskRegression_point",values,reference.loc[["auc","brier"]])
            if model.startswith("frozen_"):
                if cohort=="GSE30219":
                    reference = france.loc[{"frozen_clinical":"clinical","frozen_genes":"ridge"}[model]]
                else:
                    original = {"frozen_clinical":"clinical","frozen_genes":RIDGE}[model]
                    reference = usa_can.loc[(cohort,original)]
                require_match(checks,cohort,model,"archived_frozen_AUC_Brier",values,
                              reference.loc[["auc","brier"]].to_numpy(dtype=float))
            for metric in ["auc","brier"]:
                performance.append(dict(cohort=cohort,model=model,metric=metric,n=n,
                                        **summarize(draws[model,metric])))
        for metric in ["auc","brier"]:
            pair_draws = {}
            for added, base in PAIRS:
                difference = draws[added,metric]-draws[base,metric]
                pair_draws[base] = difference
                contrasts.append(dict(cohort=cohort,added=added,base=base,metric=metric,
                                      **summarize(difference)))
            interaction.append(dict(cohort=cohort,metric=metric,
                                    **summarize(pair_draws["tn"]-pair_draws["coarse"])))
    return {name: pd.DataFrame(table) for name,table in [("performance",performance),
                                                         ("contrasts",contrasts),("interaction",interaction)]}


def run(args):
    raw, out = args.raw_run.resolve(), args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if args.export_private and args.export_private.resolve().is_relative_to(REV):
        raise ValueError("Choose a private export directory outside the public release.")
    with tempfile.TemporaryDirectory() as temp:
        private = Path(temp)
        frames = pd.concat(inputs(raw,args.france.resolve()),ignore_index=True)
        frames.to_csv(private/"input.csv",index=False)
        subprocess.run([args.rscript,"--vanilla","--encoding=UTF-8",str(HERE/"fit_score.R"),str(private)],
                       check=True,cwd=raw)
        predictions = pd.read_csv(private/"predictions.csv")
        r_score = pd.read_csv(private/"r-point.csv").set_index(["cohort","model","metric"]).sort_index()
        coefs = pd.read_csv(private/"coefficients.csv")
        base = pd.read_csv(private/"baseline.csv")
        checks = []
        check_baselines(frames[frames.cohort.eq(TRAIN)],coefs,base,checks)
        results = evaluate(predictions,r_score,checks)
        write_field_audit(raw,args.sweden.resolve(),args.france.resolve(),out/"pathology_fields.csv")
        flow = pd.read_csv(out/"pathology_fields.csv")[
            ["cohort","eligible","events_36m","paired_TN","paired_TN_events_36m"]].copy()
        flow["missing_T_or_N"] = flow.eligible - flow.paired_TN
        flow["participation"] = np.select([flow.cohort.eq(TRAIN),flow.paired_TN.gt(0)],
                                          ["development","external"],default="no recorded T/N pair")
        for row in flow.itertuples():
            included = frames[frames.cohort.eq(row.cohort)]
            assert len(included)==row.paired_TN
            assert (included.os_event.eq(1)&included.os_time_months.le(36)).sum()==row.paired_TN_events_36m
        results.update(coefficients=coefs,baseline=base,flow=flow,checks=pd.DataFrame(checks))
        for name, table in results.items():
            table.to_csv(out/(name+".csv"),index=False)
        if args.export_private:
            args.export_private.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(private/"predictions.csv",args.export_private/"predictions.csv")
    print(f"Verified {len(checks)} comparisons; wrote pathology results for {len(TARGETS)} external cohorts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["raw-run","sweden","france"]:
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--out",type=Path,default=HERE/"results")
    parser.add_argument("--export-private",type=Path)
    run(parser.parse_args())
