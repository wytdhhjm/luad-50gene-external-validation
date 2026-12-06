"""Render insertable supplementary tables from the analysis output."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
COHORTS = ["TCGA","US","Japan","Canada","Sweden","France","Moffitt","TRACERx"]
END = r"\\" + "\n"


def export(name, text):
    (HERE/name).write_text(text.strip()+"\n", encoding="utf-8")


def table(columns, heads, rows):
    body = "".join(" & ".join(map(str,row))+END for row in rows)
    return (r"\begin{center}\small\begin{tabular}{@{}"+columns+r"@{}}\toprule"+"\n"
            +heads+END+r"\midrule"+"\n"+body+r"\bottomrule\end{tabular}\end{center}"+"\n")


def ci(r, cols, digits, signed=False):
    fmt = ("+" if signed else "")+"."+str(digits)+"f"
    a,b,c = [format(r[k],fmt) for k in cols]
    return f'\u0024{a}\u0024 (\u0024{b}\u0024, \u0024{c}\u0024)'


def calibration():
    f=pd.read_csv(HERE/"calibration.csv").set_index("cohort")
    sd=pd.read_csv(HERE/"molecular_sd.csv").set_index("cohort").molecular_sd
    lines=[]
    for cohort in COHORTS:
        r=f.loc[cohort]
        lines.append([cohort,int(r.n),f"{r.observed:.3f}",f"{r.predicted:.3f}",
                      ci(r,["oe","oe_low","oe_high"],2),ci(r,["slope","slope_low","slope_high"],2),f"{sd[cohort]:.3f}"])
    text = r"""\paragraph{Table S5b. Calibration of the joint ridge model at 36 months.}
The molecular linear predictor is the sum of gene coefficients times standardised expression; its sample SD measures the spread of the entire molecular score. The apparent TCGA result uses the development sample. Observed risk is the Kaplan--Meier estimate. O/E divides observed mortality by mean predicted risk; the 95\% interval uses the Greenwood standard error on the log ratio scale with predictions held fixed. The slope and Wald interval come from a Cox model through 36 months with the frozen log cumulative hazard as its only covariate.
"""
    text += table("lrrrrrr",r"Cohort & $n$ & Observed & Predicted & O/E (95\% CI) & Slope (95\% CI) & Score SD",lines)
    text += r"""
\begin{center}\includegraphics[width=.86\linewidth]{revision_stats/calibration_quintiles.pdf}\end{center}
\textbf{Figure S1. Observed and predicted mortality across fifths of joint ridge risk.} Each point represents 16--18 patients, grouped separately in Sweden and France. Vertical lines show Wilson 95\% binomial intervals. Three-year status was complete in both cohorts. The dashed line marks agreement.
"""
    export("s5_calibration.tex",text)


def parameters():
    coeff=pd.read_csv(REV/"ablation/results/coefficients.csv").query("model == 'ranked50_ridge'").set_index("term").coefficient
    clinical=["age","male","stage_ii"]
    genes=coeff.drop(clinical).sort_index()
    p=pd.read_csv(REV/"pathology/results/coefficients.csv").set_index(["model","term"]).coefficient
    h=pd.read_csv(REV/"pathology/results/baseline.csv").set_index("model").baseline_h36
    h0=pd.read_csv(HERE/"baseline_horizons.csv").set_index(["model","horizon"]).H0
    assert len(genes)==50
    rows=[]
    for j in range(17):
        row=[]
        for k in (j,j+17,j+34):
            row.extend([genes.index[k],f"\u0024{genes.iloc[k]:.8f}\u0024"] if k<len(genes) else ["",""])
        rows.append(row)
    text = r"""\clearpage
\paragraph{Table S8b. Parameters for the joint ridge and fixed-offset models.}
\textit{Panel A.} Frozen TCGA gene coefficients. For a gene with measured expression $x_j$, reference mean $\mu_j$ and sample standard deviation $s_j$, define $z_j=(x_j-\mu_j)/s_j$ and $M=\sum_j b_jz_j$. Expression units and probe choices must match the reference. The primary analyses used a separate reference within each cohort. The GPL570 fixed-reference analysis used the Canadian parameters described in S14.
"""
    text+=r"\begingroup\renewcommand{\arraystretch}{1.02}"+"\n"
    text+=table("lrlrlr",r"Gene & $b_j$ & Gene & $b_j$ & Gene & $b_j$",rows)
    text+=r"\endgroup"+"\n"
    text+=r"""\textit{Panel B.} Prediction coefficients by clinical specification. Age is in years. Male, stage II, T2, T3/4 and node-positive each use a 0/1 indicator. T1 and N0 are the reference categories in the separate T/N model. For the joint fit the molecular contribution is the fitted sum in Panel A. Each offset fit fixes that same sum with coefficient one. The absolute risk is $1-\exp[-H_0(36)\exp(\eta)]$ where $\eta$ is the clinical linear predictor plus $M$.
"""
    labels={"age":"Age","male":"Male","stage_ii":"Stage II","t2":"T2","t3plus":"T3/4","npos":"Node-positive"}
    clinical_rows=[]
    for term,label in labels.items():
        vals=[coeff.get(term),p.get(("coarse_genes",term)),p.get(("tn_genes",term))]
        clinical_rows.append([label]+[f"\u0024{v:.8f}\u0024" if v is not None else "---" for v in vals])
    clinical_rows+= [["Molecular score","Panel A","1 (fixed)","1 (fixed)"],
                     [r"$H_0(36)$",f"{h0.loc['ridge',36]:.10f}",f"{h['coarse_genes']:.10f}",f"{h['tn_genes']:.10f}"]]
    text+=table("lrrr",r"Term & Joint ridge ($n=383$) & Stage offset ($n=377$) & T/N offset ($n=377$)",clinical_rows)
    text+=r"""
Online Resource 2 includes the full-precision parameters and an executable prediction example.

\paragraph{Ridge objective and penalty scale.} The R function \texttt{glmnet::glmnet} (glmnet 5.1) fitted the 36-month administratively censored Cox outcome with Efron ties, \texttt{alpha=0} and \texttt{standardize=FALSE}. Each training split centred and scaled gene columns before fitting. Age and the clinical indicators entered in their original units. With three zero clinical penalty factors and 50 unit gene penalty factors, glmnet internally rescales each gene's factor to $53/50$. For $n$ training patients and Efron's log partial likelihood $\ell_E$, the fitted objective is
\[
-\ell_E(\beta)/n + \frac{\lambda}{2}\frac{53}{50}\sum_{j=1}^{50} b_j^2 .
\]
The selected value 3 is already on the glmnet scale. In the full TCGA sample it corresponds to $\lambda^*=3(383)(53/50)=1217.94$ in the convention $-\ell_E+(\lambda^*/2)\sum_j b_j^2$. Evaluation of the score equations at the released coefficients gave a maximum absolute gene-gradient residual of $3.3\times10^{-6}$ on the per-patient scale. See the \href{https://glmnet.stanford.edu/articles/glmnet.html}{glmnet objective and penalty factors} and \href{https://glmnet.stanford.edu/articles/Coxnet.html}{Cox model documentation}.
"""
    export("s8_parameters.tex",text)


def decision():
    u=pd.read_csv(HERE/"donor_baseline.csv")
    d=pd.read_csv(HERE/"decision_curves.csv").query("threshold == 0.20").set_index(["baseline","strategy"])
    names={"original":"TCGA","four":"Four donors","no_japan":"Without Japan"}
    rows=[]
    for key in names:
        for model in ["clinical","ridge"]:
            r=u.query("baseline == @key and model == @model").iloc[0]
            scores=d.loc[key,model]
            rows.append([names[key],model.capitalize(),f"{r.multiplier:.3f}",f"{100*r.mean_predicted:.1f}",
                         int(scores.tp),int(scores.fp),f"{scores.net_benefit_per100:.2f}"])
    for key in ["all","none"]:
        r=d.loc["original",key]
        rows.append(["Any","Refer "+key,"---","---",int(r.tp),int(r.fp),f"{r.net_benefit_per100:.2f}"])
    text=r"""\paragraph{French decision curves and donor sensitivity.}
At a 20\% threshold, a referral of a three-year survivor contributes a penalty of 0.25 relative to a referral of a patient who died. The observed French outcome counts were 25 deaths and 59 survivors. The table gives point estimates for each strategy. The pooled baseline used the US, Japan, Canada and Sweden; the sensitivity analysis omitted Japan, where three-year mortality was 8.0\%. Each model received its own Breslow baseline update. The molecular coefficients and risk ranking were fixed.
"""
    text+=table("llrrrrr",r"Baseline & Strategy & Multiplier & Mean risk (\%) & TP & FP & Net benefit/100",rows)
    text+=r"""
TP and FP count deaths and survivors among hypothetical referrals. Referring everyone yielded 12.20 per 100 and referring nobody yielded zero. Both models with the four-donor baseline fell below the refer-all strategy at this threshold. Omitting Japan increased both baseline multipliers, with ridge net benefit reaching 18.45 per 100. Mean ridge risk remained below the observed French mortality of 29.8\%.

\begin{center}\includegraphics[width=.97\linewidth]{revision_stats/decision_curves.pdf}\end{center}
\textbf{Figure S2. French net benefit across risk thresholds.} Each point uses observed binary status at 36 months and the same 84 patients. The curves show model-based referral, referral of all patients and referral of nobody, under three choices of baseline. Thresholds are spaced one percentage point apart. Variation between baselines illustrates the importance of local calibration for a threshold-based decision.
"""
    export("s12_decision.tex",text)


def late():
    h=pd.read_csv(HERE/"horizon24.csv")
    pooled=pd.read_csv(HERE/"pooled24.csv")
    support=pd.read_csv(HERE/"support24.csv").set_index("cohort")
    rows=[]
    for cohort in ["US","Japan","Canada","Pooled original","Moffitt","TRACERx"]:
        for ref in ["clinical","ordinary"]:
            if cohort=="Pooled original":
                frame=pooled[pooled.reference.eq(ref)].set_index("metric")
                cols=["estimate","mkh_low","mkh_high"]
                events=sum(support.loc[k,"death_by_24"] for k in ["US","Japan","Canada"])
            else:
                frame=h.query("cohort==@cohort and reference==@ref").set_index("metric")
                if frame.empty: continue
                cols=["estimate","low","high"]
                events=support.loc[cohort,"death_by_24"]
            rows.append([cohort,events,{"clinical":"Clinical","ordinary":"Unpenalised 50"}[ref],
                         ci(frame.loc["brier"],cols,4,True),ci(frame.loc["auc"],cols,3,True)])
    text=r"""\clearpage\stitle{S17. Two-year performance of the frozen coefficients}
The post hoc 24-month comparison used the joint ridge model. All coefficients and molecular references were held fixed. TCGA development risk sets up to 24 months determined $H_0(24)$ by Breslow estimation: 0.04900911 (clinical), 0.01730405 (unpenalised 50-gene model) and 0.04038517 (joint ridge). The time horizon changed in the IPCW Brier score, cumulative/dynamic AUC and evaluation-cohort censoring distribution. At Moffitt, 53 patients died by 24 months, 62 were censored earlier and 206 remained under follow-up beyond 24 months. The respective TRACERx counts were 19, 4 and 106.

\paragraph{Table S17. Paired ridge-minus-comparator differences at 24 months.}
"""
    text+=table("lrlrr",r"Cohort & Deaths & Comparator & $\Delta$Brier (95\% CI) & $\Delta$AUC (95\% CI)",rows)
    text+=r"""
Individual cohort intervals use 2,000 paired patient bootstrap resamples with censoring weights re-estimated per resample. The original three cohorts were pooled using DerSimonian--Laird heterogeneity and modified Knapp--Hartung intervals (two degrees of freedom), using the paired influence-function standard errors from \texttt{riskRegression::Score}. Separate implementations agreed on all point estimates to within $10^{-8}$. Positive AUC and negative Brier differences favour ridge.
"""
    export("s17_horizon.tex",text)

    w=pd.read_csv(HERE/"moffitt_weights.csv")
    sens=pd.read_csv(HERE/"moffitt_ipcw.csv")
    text=r"""\clearpage\stitle{S18. Censoring sensitivity at Moffitt}
At 36 months 70 of 321 patients had died, 190 had been censored earlier and 61 remained under observation beyond 36 months. The Kaplan--Meier probability of remaining uncensored was 0.268. The primary model used marginal censoring weights. A sensitivity model estimated censoring hazards through 36 months with age, sex, stage II and the frozen molecular linear predictor as covariates in a Cox model. Deaths left the censoring risk set before withdrawals tied at the same time. The Breslow baseline yielded a separate censoring survival curve for each patient. Cases received $1/G(T_i^-\mid X_i)$, and controls received $1/G(36\mid X_i)$; earlier censorings received weight zero. AUC weighted both cases and controls. Brier loss was divided by the full sample size.

\paragraph{Table S18. Distribution of the censoring weights and sensitivity of paired model differences.}
"""
    text+=table("lrrrrr","Censoring model & Positive & Zero & Median & 99th percentile & Maximum",[
        [r.distribution,r.n_positive,r.zero,f"{r.median_positive:.2f}",f"{r.p99_positive:.2f}",f"{r.max:.2f}"] for r in w.itertuples()])
    text+=r"""Quantiles above refer to the 131 patients contributing positive weights. Including all 321 patients gives a median of zero for both methods. In the sensitivity analysis we capped each positive weight at the 99th percentile of positive weights calculated separately in each resample.
"""
    rows=[]
    for method in ["marginal","conditional"]:
        for cap in ["full","p99"]:
            frame=sens.query("method==@method and cap==@cap").set_index("metric")
            cols=["estimate","low","high"]
            rows.append([method.capitalize(),"Full" if cap=="full" else "Capped",ci(frame.loc["brier"],cols,4,True),ci(frame.loc["auc"],cols,4,True)])
    text+=table("llrr",r"Censoring model & Weights & $\Delta$Brier (95\% CI) & $\Delta$AUC (95\% CI)",rows)
    b=int(sens.replicates.iloc[0])
    text+=rf"""Both rows in each comparison used the same frozen outcome predictions. The {b:,} paired bootstrap samples refitted the censoring distribution, recalculated its weights and retained patients' paired predictions. These post hoc pointwise percentile intervals are specific to this analysis. Conditional weighting attenuated both estimates. Weight capping had little effect."""
    export("s18_censoring.tex",text)


if __name__=="__main__":
    calibration(); parameters(); decision(); late()
    parts=["s5_calibration","s8_parameters","s12_decision","s17_horizon","s18_censoring"]
    export("stats_additions.tex","\n".join(r"\input{revision_stats/"+p+"}" for p in parts))
