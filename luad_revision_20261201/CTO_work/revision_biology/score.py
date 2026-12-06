"""Construct complete 200-gene scores and a common-platform sensitivity, without outcome-based filtering."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from library import HERE, REV, PROGRAMS, COVARS, library

NAMES = ['TCGA-LUAD','GSE68465','GSE31210','GSE50081','GSE37745','GSE30219','GSE72094','TRACERx','GSE13213']
def scores(scratch,out):
    sets=library(scratch,out)
    coefs=pd.read_csv(REV/'ablation/results/coefficients.csv')
    baseline=pd.read_csv(REV/'ablation/results/baselines.csv').set_index('model').cumulative_baseline_hazard
    simple=coefs.query("model=='clinical'").set_index('term').coefficient
    ridge=coefs.query("model=='ranked50_ridge'").set_index('term').coefficient
    panel=set(ridge.index)-set(COVARS)
    data={}
    for cohort in NAMES:
        c=pd.read_csv(scratch/f'{cohort}.clinical.csv',index_col=0)
        x=pd.read_csv(scratch/f'{cohort}.expression.csv.gz',index_col=0)
        assert x.index.equals(c.index)
        s=x.std(ddof=1)
        x=(x-x.mean())/s.where(s.gt(0))
        data[cohort]=(c,x)
    # Eligibility for the fixed common-panel sensitivity is based only on the
    # covered, finite, nonconstant expression columns on all model-evaluable batches.
    complete={name:set(x.columns[x.notna().all()]) for name,(c,x) in data.items()}
    joint=set.intersection(*(complete[n] for n in NAMES if n!='GSE13213'))
    definitions={kind:{p:sorted(sets[p] if kind=='full' else sets[p]&joint) for p in PROGRAMS}
                 for kind in ['full','common']}
    # Export only common-panel omissions. Full membership comes from pinned MSigDB release.
    exclusions=[]
    for prog in PROGRAMS:
        for gene in sorted(sets[prog]-joint):
            exclusions.append((prog,gene,';'.join(n for n in NAMES[:-1] if gene not in complete[n])))
    pd.DataFrame(exclusions,columns=['hallmark','omitted_gene','incomplete_in']).to_csv(out/'common_omissions.csv',index=False)
    coverage=[]
    for name,(c,x) in data.items():
        eta_c=c[simple.index].to_numpy()@simple.to_numpy()
        c['clinical_lp']=eta_c
        c['clinical']=-np.expm1(-baseline['clinical']*np.exp(eta_c))
        eta_r=x.reindex(columns=sorted(panel)).to_numpy()@ridge[sorted(panel)].to_numpy()+c[COVARS].to_numpy()@ridge[COVARS].to_numpy()
        c['ridge']=-np.expm1(-baseline['ranked50_ridge']*np.exp(eta_r))
        if 'NKX2-1' in x:
            c['nkx']=x['NKX2-1']
        for kind,programs in definitions.items():
            for prog,short in zip(PROGRAMS,['hypoxia','g2m']):
                genes=programs[prog]
                measured=x.reindex(columns=genes)
                c[f'{kind}_{short}']=measured.mean(axis=1,skipna=False)
                coverage.append(dict(cohort=name,definition=kind,program=short,n=len(c),genes=len(genes),
                                     any_measurement=int(measured.notna().any().sum()),complete_measurement=int(measured.notna().all().sum()),
                                     scored=int(c[f'{kind}_{short}'].notna().sum())))
            # Equal program weighting. Genes shared by both sets
            # retain the membership in each set. No patient-level score imputation.
            c[f'{kind}_both']=(c[f'{kind}_hypoxia']+c[f'{kind}_g2m'])/2
            coverage.append(dict(cohort=name,definition=kind,program='both',n=len(c),
                                 genes=len(set.union(*(set(v) for v in programs.values()))),
                                 any_measurement=len(set.union(*(set(v) for v in programs.values()))&set(x.columns[x.notna().any()])),
                                 complete_measurement=len(set.union(*(set(v) for v in programs.values()))&complete[name]),
                                 scored=int(c[f'{kind}_both'].notna().sum())))
        c.to_csv(scratch/f'{name}.features.csv')
    pd.DataFrame(coverage).to_csv(out/'coverage.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scratch',type=Path)
    p.add_argument('--out',type=Path,default=HERE)
    a=p.parse_args()
    scores(a.scratch,a.out)
