"""Cross-check every absolute IPCW result independently of R and pool original cohorts."""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from library import HERE, REV
sys.path.insert(0,str(REV/'ablation'))
from score import pool_three, score_group

def check(scratch, out):
    p=pd.read_csv(out/'score_parameters.csv').set_index('model')
    perf=pd.read_csv(out/'performance.csv')
    contrast=pd.read_csv(out/'paired_contrasts.csv')
    saved_core=pd.read_csv(REV/'ablation/results/core_performance.csv')
    comparisons=[]
    for name, table in perf.groupby('cohort'):
        d=pd.read_csv(scratch/f'{name}.features.csv',index_col=0)
        for model, metrics in table.groupby('model'):
            pred=d[model].to_numpy()
            if model in p.index:
                theta=p.loc[model]
                pred=-np.expm1(-theta.baseline_36*np.exp(d.clinical_lp + theta.score_coefficient*pred))
            auc,brier=score_group(d,np.asarray(pred))
            expected=metrics.set_index('metric').estimate[['auc','brier']].to_numpy()
            err=np.max(np.abs(np.array([auc,brier])-expected))
            assert err<1e-10,(name,model,err)
            comparisons.append((name,model,err))
            old=saved_core[(saved_core.cohort.str.split().str[0]==name) &
                           (saved_core.model=={'ridge':'ranked50_ridge'}.get(model,model))]
            if not old.empty:
                np.testing.assert_allclose(old[['auc','brier']].iloc[0],expected,atol=1e-9)
        if name=='TRACERx':
            locked=pd.read_csv(REV/'challenge_20261202/tracerx/contrasts.csv').query("base=='frozen_clinical'")
            re=contrast.query("cohort==@name and model=='ridge' and reference=='clinical'").set_index('metric')
            np.testing.assert_allclose(locked.difference,re.loc[locked.metric].estimate,atol=1e-9)
        if name=='GSE72094':
            locked=pd.read_csv(REV/'challenge_20261202/moffitt/metrics.csv').query("target=='ridge_minus_clinical'")
            re=contrast.query("cohort==@name and model=='ridge' and reference=='clinical'").set_index('metric')
            np.testing.assert_allclose(locked.estimate,re.loc[locked.metric].estimate,atol=1e-9)
    ora=pd.read_csv(out/'enrichment.csv')
    for r in ora.itertuples():
        a=r.hits; b=50-a; c=r.background_members-a; d=12414-50-c
        np.testing.assert_allclose(fisher_exact([[a,b],[c,d]],alternative='greater').pvalue,r.p,rtol=1e-10,atol=1e-15)
    pd.DataFrame(comparisons,columns=['cohort','model','max_ipcw_abs_error_vs_R']).to_csv(out/'numerical_checks.csv',index=False)
    pooled=[]
    for (model,ref,metric),v in contrast[contrast.cohort.isin(['GSE68465','GSE31210','GSE50081'])].groupby(['model','reference','metric']):
        if len(v)==3:
            frame=v.copy()
            frame.loc[frame.cohort.eq('GSE68465'),'cohort']='GSE68465 external'
            pooled.append(dict(model=model,reference=ref,metric=metric,**pool_three(frame)))
    pd.DataFrame(pooled).to_csv(out/'pooled_original.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scratch',type=Path)
    p.add_argument('--out',type=Path,default=HERE)
    a=p.parse_args()
    check(a.scratch,a.out)
