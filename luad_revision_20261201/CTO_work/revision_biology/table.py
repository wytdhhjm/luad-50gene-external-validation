"""Typeset the aggregate biological findings and score comparisons."""
from pathlib import Path
import pandas as pd
from library import HERE

names={'TCGA-LUAD':'TCGA (apparent)','GSE68465':'US','GSE31210':'Japan','GSE50081':'Canada',
       'GSE37745':'Sweden','GSE30219':'France','GSE72094':'Moffitt','TRACERx':'TRACERx','GSE13213':'Aichi'}
def num(value,places):
    return '$'+f'{value:+.{places}f}'+'$'

def run(out):
    enrich=pd.read_csv(out/'enrichment.csv').set_index('hallmark')
    contrasts=pd.read_csv(out/'paired_contrasts.csv').set_index(['cohort','model','reference','metric'])
    group=pd.read_csv(out/'egfr.csv').set_index(['genotype','model'])
    cov=pd.read_csv(out/'coverage.csv')
    fragments=[r"""\clearpage
\stitle{S19. Hallmark enrichment and comparison with fixed expression programs}
\textbf{Table S19A. Hallmark gene sets in the 50-gene panel.}
We applied a one-sided hypergeometric test to all 50 human Hallmark sets using the 12,414 genes eligible for screening as the background. We mapped unique gene-symbol aliases using the frozen NCBI Gene catalogue and controlled the false discovery rate across the 50 sets using Benjamini--Hochberg adjustment. The table shows all sets with $q<0.05$ and the two proliferation sets examined in this post hoc analysis.
\begin{center}\small\begin{tabular}{@{}lrrrr>{\raggedright\arraybackslash}p{59mm}@{}}\toprule
Hallmark set & In background & Hits & Expected & $q$ & Panel members \\\midrule"""]
    for term,label in [('HYPOXIA','Hypoxia'),('GLYCOLYSIS','Glycolysis'),('MTORC1_SIGNALING','mTORC1 signalling'),
                       ('G2M_CHECKPOINT','G2/M checkpoint'),('E2F_TARGETS','E2F targets')]:
        r=enrich.loc['HALLMARK_'+term]
        fragments.append(f"{label} & {r.background_members} & {r.hits} & {r.expected:.2f} & {r.q:.3g} & "+r.genes.replace(';',', ')+r" \\")
    fragments.append(r"""\bottomrule\end{tabular}\end{center}
The hypoxia and glycolysis sets shared four panel genes (ANGPTL4, ERO1A, HK2 and LDHA). The 10 pairs of outer training folds shared a median of 15 of 50 selected genes (range 9--19). IMPG1 appeared in none of the five fold-specific lists, whereas MYOZ1 appeared in four. Fold recurrence measures feature-selection stability and does not establish a mechanism for either transcript.

\paragraph{Program definition and external scoring.}
We took all 200 members of each of the Hypoxia and G2/M Checkpoint sets from the \href{https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt}{MSigDB 2026.1.Hs Hallmark release} (\href{https://doi.org/10.1016/j.cels.2015.12.004}{Liberzon et al.}). For each patient we averaged the cohort-standardised expression values within each program, then averaged the two program means with equal weight. Three genes belong to both programs. We also evaluated each program separately. For each score we fitted one coefficient in the 383 TCGA patients, with the frozen age, sex and stage linear predictor as an offset. The Cox fit used Efron ties and 36-month administrative censoring. We estimated the 36-month Breslow baseline in TCGA and transported the slope and baseline together. The complete combined score had coefficient 1.63647 and baseline cumulative hazard 0.075741. Higher scores predicted higher mortality in TCGA.

The older US microarray lacked measurements for six Hypoxia genes, and the Moffitt platform lacked one member of each program. We therefore also compared a common version with the same gene membership across the seven ridge-evaluable external cohorts: 193 Hypoxia and 199 G2/M genes (389 distinct genes). Membership depended only on assay coverage. This score had TCGA coefficient 1.60654 and baseline cumulative hazard 0.075804. All seven external cohorts used that same fitted score. Neither combined definition could score any of the 92 Aichi patients with the deposited measurements. Online Resource 2 lists coverage, coefficients, baselines, separate program comparisons and all 50 enrichment results.
""")
    for kind,letter,title in [('full','B','Complete Hypoxia and G2/M programs'),('common','C','Common-platform Hypoxia and G2/M programs')]:
        if letter=='C':
            fragments.append(r'\clearpage')
        fragments.append(r'\textbf{Table S19'+letter+'. '+title+r'.} Paired three-year differences (program model minus comparator). Smaller Brier scores and larger AUCs favour the program model.')
        fragments.append(r'\begin{center}\small\begin{tabular}{@{}lrrrrr@{}}\toprule Cohort & $n$ & \multicolumn{2}{c}{Versus clinical} & \multicolumn{2}{c}{Versus 50-gene ridge}\\\cmidrule(lr){3-4}\cmidrule(l){5-6} & & $\Delta$Brier & $\Delta$AUC & $\Delta$Brier & $\Delta$AUC\\\midrule')
        for n,label in names.items():
            nsc=int(cov.query("cohort==@n and definition==@kind and program=='both'").scored.iloc[0])
            if nsc==0:
                continue
            model=kind+'_both'
            cells=[num(contrasts.loc[(n,model,ref,m),'estimate'],4 if m=='brier' else 3) for ref in ['clinical','ridge'] for m in ['brier','auc']]
            fragments.append(' & '.join([label,str(nsc),*cells])+r' \\')
        fragments.append(r'\bottomrule\end{tabular}\end{center}')
    fragments.append(r"""The complete combined score had a higher Brier score than ridge in TRACERx (difference $+0.0554$, 95\% CI $+0.0198$ to $+0.0910$) and lower AUC ($-0.152$, $-0.266$ to $-0.037$). Across the three original cohorts, differences between the common-platform score and ridge were $-0.0020$ ($-0.0109$ to $+0.0068$) for Brier and $+0.001$ ($-0.067$ to $+0.069$) for AUC (modified Knapp--Hartung intervals). Point estimates varied across cohorts. The UK comparison supports a contribution beyond this unweighted program score in the assayed subset. It compares two complete prediction rules with different features and weights, so it cannot isolate the effect of feature selection.

\textbf{Table S19D. Descriptive results by EGFR mutation status in GSE31210.}
The source annotations distinguished EGFR mutation-positive tumours from KRAS mutation-positive, ALK fusion-positive and EGFR/KRAS/ALK-negative tumours. The latter three groups form the other-genotype comparison. NKX2-1 hazard ratios are unadjusted estimates per one whole-cohort expression SD through 36 months; the survival model was fitted separately in each stratum.
\begin{center}\small\begin{tabular}{@{}lrrcccc@{}}\toprule
Genotype & $n$ & Deaths & Clinical AUC & Ridge AUC & Program AUC & NKX2-1 HR (95\% CI) \\\midrule""")
    for n,label in [('EGFR-mutant','EGFR mutant'),('Other recorded genotype','Other genotypes')]:
        row=group.loc[(n,'ridge')]
        auc=[f"{group.loc[(n,m),'auc']:.3f}" for m in ['clinical','ridge','full_both']]
        fragments.append(' & '.join([label,str(int(row.n)),str(int(row.deaths)),*auc,f'{row.NKX2_1_hazard_ratio:.2f} ({row.NKX2_1_low:.2f}--{row.NKX2_1_high:.2f})'])+r' \\')
    fragments.append(r"""\bottomrule\end{tabular}\end{center}
The NKX2-1 estimates pointed in the same direction in both strata, with seven and nine deaths, respectively. These data do not establish a genotype-specific reversal of prognosis. Source annotations are available from \href{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210}{GEO GSE31210}. The paired performance contrasts used cohort-specific reverse Kaplan--Meier censoring weights and influence-function intervals from \texttt{riskRegression::Score}, conditional on the fitted model and available expression batch.
""")
    (out/'biology_additions.tex').write_text('\n'.join(fragments),encoding='utf-8')
if __name__=='__main__':
    run(HERE)
