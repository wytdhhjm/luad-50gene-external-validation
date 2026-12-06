"""Three-year decision curves for frozen clinical and clinical-plus-ridge models."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

REV = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REV))
from ablation.component_check import original_inputs
from ablation.score import CLINICAL, COHORTS, predict
from analysis.independent_scores import score_group
from external.validate import MATRIX_SHA, digest, load_series

HORIZON = 36.
SEED = 20261201
RIDGE = "ranked50_ridge"
STRATEGIES = ["clinical","ridge","all","none"]


def cohort_inputs(raw_run, matrix, fit_dir):
    """Yield one external cohort with outcomes and frozen probabilities in memory."""
    data = raw_run/"分析数据"
    coefs = pd.read_csv(fit_dir/"coefficients.csv")
    coefs = coefs[coefs.model.isin(["clinical",RIDGE])]
    base = pd.read_csv(fit_dir/"baselines.csv").set_index("model").loc[["clinical",RIDGE]]
    genes = sorted(set(coefs.term)-set(CLINICAL))
    assert len(genes)==50 and base.horizon_months.eq(HORIZON).all()
    assert not coefs.duplicated(["model","term"]).any()
    assert digest(matrix)==MATRIX_SHA
    archived = pd.read_csv(data/"modeling_v2/predictions_36m.csv")
    scores = pd.read_csv(fit_dir/"core_performance.csv").set_index(["cohort","model"])
    for cohort in COHORTS:
        if cohort==COHORTS[-1]:
            clin,expr,_ = load_series(matrix,raw_run/"公共数据")
        else:
            clin,expr,saved = original_inputs(data,archived,genes,cohort)
        clin["age"] = pd.to_numeric(clin.age)
        assert clin.index.is_unique
        probabilities = predict(clin,expr,coefs,base)
        if cohort!=COHORTS[-1]:
            np.testing.assert_allclose(probabilities.clinical,saved.clinical,atol=1e-12,rtol=0)
        for model in ["clinical",RIDGE]:
            anchor = scores.loc[(cohort,model)]
            auc,brier = score_group(clin,probabilities[model].to_numpy())
            np.testing.assert_allclose([auc,brier,probabilities[model].mean()],
                                       anchor[["auc","brier","mean_predicted_risk"]],atol=1e-12,rtol=0)
            assert len(clin)==anchor.n
        frame = pd.concat([clin[["os_time_months","os_event"]],probabilities],axis=1).sort_index()
        yield cohort,frame.rename(columns={RIDGE:"ridge"})


def resample_weights(n, rng, repeats=2000):
    draws = rng.integers(n,size=(repeats,n))
    multiplicities = np.zeros((repeats,n),dtype=np.int32)
    np.add.at(multiplicities,(np.arange(repeats)[:,None],draws),1)
    return multiplicities


def net_benefit(frame, positive, threshold, weights):
    """Flagged proportion times the KM-adjusted gain, for each set of patient weights."""
    positive = np.asarray(positive,dtype=bool)
    weights = np.asarray(weights)
    assert 0<threshold<1 and weights.ndim==2 and weights.shape[1]==len(frame)==len(positive)
    n = weights.sum(axis=1)
    flagged = weights[:,positive].sum(axis=1)
    assert (n>0).all()
    if not positive.any():
        return np.zeros(len(weights)), flagged
    positive_rows = np.flatnonzero(positive)
    times = frame.os_time_months.to_numpy()[positive]
    sort = np.argsort(times,kind="stable")
    times,first = np.unique(times[sort],return_index=True)
    event = frame.os_event.to_numpy()[positive_rows[sort]]
    freq = weights[:,positive_rows[sort]]
    observed = np.add.reduceat(freq,first,axis=1)
    deaths = np.add.reduceat(freq*event,first,axis=1)
    risksets = observed[:,::-1].cumsum(axis=1)[:,::-1]
    before = times<=HORIZON
    with np.errstate(divide="ignore",invalid="ignore"):
        hazards = np.divide(deaths[:,before],risksets[:,before],
                            out=np.zeros((len(n),int(before.sum()))),where=risksets[:,before]>0)
    survival = np.prod(1.-hazards,axis=1)
    # The horizon is identified with follow-up through 36 months, or if the KM
    # curve has already reached zero. No positive decision gives NB=0 exactly.
    supported = (observed[:,times>=HORIZON].sum(axis=1)>0) | (survival==0.) | (flagged==0)
    benefit = flagged/n * ((1.-survival)-survival*threshold/(1.-threshold))
    benefit[~supported] = np.nan
    return benefit,flagged


def masks(frame, threshold):
    return {"clinical":frame.clinical.to_numpy()>=threshold,
            "ridge":frame.ridge.to_numpy()>=threshold,
            "all":np.ones(len(frame),dtype=bool),"none":np.zeros(len(frame),dtype=bool)}


def bootstrap_table(cohort, frame, threshold, boot, point):
    strategies = masks(frame,threshold)
    draws = {s:net_benefit(frame,mask,threshold,boot)[0] for s,mask in strategies.items()}
    output = []
    for strategy,reference in ([(s,"absolute") for s in STRATEGIES]
                               + [("ridge",s) for s in ["clinical","all","none"]]):
        if reference=="absolute":
            estimate = point[strategy]
            values = draws[strategy]
        else:
            estimate = point[strategy]-point[reference]
            values = draws[strategy]-draws[reference]
        valid = np.isfinite(values)
        # Preserve the number of unsupported resamples and use the paired,
        # jointly estimable resamples for the percentile interval.
        low,high = np.quantile(values[valid],[.025,.975]) if valid.any() and np.isfinite(estimate) else (np.nan,np.nan)
        output.append(dict(cohort=cohort,threshold=threshold,strategy=strategy,reference=reference,
                           estimate=estimate,low=low,high=high,n_bootstrap=len(boot),n_valid=int(valid.sum())))
    return output


def movements(cohort, frame, threshold):
    selected = masks(frame,threshold)
    high,ridge = selected["clinical"],selected["ridge"]
    groups = {"both_below":~high & ~ridge, "up":~high & ridge,
              "down":high & ~ridge,"both_above":high & ridge}
    cases = frame.os_event.eq(1) & frame.os_time_months.le(HORIZON)
    censored = frame.os_event.eq(0) & frame.os_time_months.le(HORIZON)
    observed = frame.os_time_months.gt(HORIZON)
    assert (cases.astype(int)+censored.astype(int)+observed.astype(int)).eq(1).all()
    return [dict(cohort=cohort,threshold=threshold,group=name,n=int(g.sum()),
                 observed_deaths_by_36=int((cases&g).sum()),censored_by_36=int((censored&g).sum()),
                 known_event_free_at_36=int((observed&g).sum())) for name,g in groups.items()]


def run(raw_run, matrix, fit_dir, output):
    points,at20,reclassified,checks = [],[],[],[]
    ref = pd.read_csv(raw_run/"分析数据/modeling_v2/dca_36m.csv")
    ref["threshold_pct"] = (100*ref.threshold).round().astype(int)
    ref = ref.set_index(["cohort","variable","threshold_pct"])
    for cohort, frame in cohort_inputs(raw_run,matrix,fit_dir):
        n = len(frame)
        one = np.ones((1,n),dtype=np.int32)
        rng = np.random.default_rng(np.random.SeedSequence([SEED,int(cohort.split()[0][3:])]))
        boot = resample_weights(n,rng)
        for pct in range(5,51):
            threshold=pct/100
            nb = {}
            for s,positive in masks(frame,threshold).items():
                values,flagged = net_benefit(frame,positive,threshold,one)
                nb[s] = values[0]
                points.append(dict(cohort=cohort,threshold=threshold,strategy=s,n=n,
                                   flagged=int(flagged[0]),net_benefit=nb[s]))
                if cohort!=COHORTS[-1] and s in ["clinical","all","none"]:
                    reference = ref.loc[(cohort,s,pct),"net_benefit"]
                    # dcurves returns NA when all subjects in the positive group
                    # are observed past 36 months but no follow-up time ends before
                    # 36, or when follow-up ends early even with KM survival zero.
                    # Both special cases have identifiable 36-month mortality.
                    if np.isfinite(reference):
                        assert abs(nb[s]-reference)<1e-12, (cohort,s,threshold,nb[s],reference)
                        note = "matched"
                    elif np.isfinite(nb[s]):
                        follow = frame.loc[positive,"os_time_months"]
                        assert follow.min()>HORIZON or follow.max()<HORIZON
                        note = "identified_endpoint_outside_dcurves_range"
                    else:
                        note = "both_unestimable"
                    checks.append(dict(cohort=cohort,threshold=threshold,strategy=s,
                                       original_net_benefit=reference,computed_net_benefit=nb[s],status=note))
                if cohort==COHORTS[-1]:
                    assert not (frame.os_event.eq(0)&frame.os_time_months.le(HORIZON)).any()
                    died = (frame.os_event.eq(1)&frame.os_time_months.le(HORIZON)).to_numpy()
                    direct = ((positive&died).sum()-(positive&~died).sum()*threshold/(1-threshold))/n
                    np.testing.assert_allclose(nb[s],direct,atol=1e-12,rtol=0)
            if pct==20:
                at20 += bootstrap_table(cohort,frame,threshold,boot,nb)
                reclassified += movements(cohort,frame,threshold)
    output.mkdir(parents=True,exist_ok=True)
    for name,data in [("decision_curves",points),("decision_20",at20),
                      ("decision_reclassification",reclassified),("decision_reference_checks",checks)]:
        pd.DataFrame(data).to_csv(output/(name+".csv"),index=False)
    print(f"{len(points)} curve points, {len(checks)} archived comparisons, {len(at20)} bootstrap summaries.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run",type=Path,required=True,help="Corrected replay root with processed and public data.")
    parser.add_argument("--matrix",type=Path,required=True,help="Verified GSE37745 series matrix gzip.")
    parser.add_argument("--fit-dir",type=Path,default=REV/"ablation/results")
    parser.add_argument("--out",type=Path,default=REV/"clinical_utility/results")
    args=parser.parse_args()
    run(args.raw_run,args.matrix,args.fit_dir,args.out)
