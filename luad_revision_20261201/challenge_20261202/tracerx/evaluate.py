"""Apply the TCGA models to one linked surgical TPM profile per UK patient."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
sys.path[:0] = [str(REV),str(REV/'pathology')]
from compare import bootstrap_scores
from analysis.independent_scores import score_group


def main(source,out):
    x = pd.read_csv(source).set_index('patient',verify_integrity=True)
    assert x.region.is_unique and np.isfinite(x.age).all()
    coef = pd.read_csv(REV/'ablation/results/coefficients.csv')
    h0 = pd.read_csv(REV/'ablation/results/baselines.csv').set_index('model').cumulative_baseline_hazard
    pb = pd.read_csv(REV/'pathology/results/coefficients.csv')
    ph0 = pd.read_csv(REV/'pathology/results/baseline.csv').set_index('model').baseline_h36
    ridge = coef.query("model=='ranked50_ridge'").set_index('term').coefficient
    clinical = ['age','male','stage_ii']
    genes = ridge.drop(clinical)
    assert len(genes)==50 and x[genes.index].std(ddof=1).gt(0).all()
    z = (x[genes.index]-x[genes.index].mean()) / x[genes.index].std(ddof=1)
    x['molecular'] = z @ genes
    x['t2'] = x.pT.astype(str).str.startswith('2').astype(int)
    x['t3plus'] = x.pT.astype(str).str.match(r'^[34]').astype(int)
    x['npos'] = (x.pN>0).astype(int)
    # All included index tumours have separate T and N categories.
    assert x.pT.astype(str).str.fullmatch(r'[1-4][abc]?').all() and x.pN.isin([0,1,2,3]).all()
    for src,name in [('clinical','frozen_clinical'),('ranked50_ridge','frozen_genes')]:
        b = coef.loc[coef.model.eq(src)].set_index('term').coefficient
        lp = x[clinical] @ b[clinical]
        if src!='clinical':
            lp += x.molecular
        x[name] = -np.expm1(-h0[src]*np.exp(lp))
    for name in ['coarse','coarse_genes','tn','tn_genes']:
        b = pb[pb.model.eq(name)].set_index('term').coefficient
        x[name] = -np.expm1(-ph0[name]*np.exp(x[b.index]@b))
    n = len(x)
    rng = np.random.default_rng(4212026)
    weights = np.vstack([np.ones(n,dtype=int),rng.multinomial(n,np.full(n,1/n),size=2000)])
    scores = bootstrap_scores(x,weights)
    rows=[]
    for base,added in [('frozen_clinical','frozen_genes'),('tn','tn_genes')]:
        for name in [base,added]:
            for i in [0,1,1000,2000]:
                expanded=x.iloc[np.repeat(np.arange(n),weights[i])]
                np.testing.assert_allclose([scores[name,m][i] for m in ['auc','brier']],
                    score_group(expanded,expanded[name].to_numpy()),rtol=0,atol=1e-10)
        for m in ['brier','auc']:
            a,b=scores[added,m],scores[base,m]
            d=a-b
            lo,hi=np.quantile(d[1:],[.025,.975])
            rows.append(dict(base=base,added=added,metric=m,n=n,clinical=b[0],with_genes=a[0],
                             difference=d[0],lower=lo,upper=hi,bootstrap=len(d)-1))
    t=x.os_time_months.to_numpy()
    e=x.os_event.to_numpy()
    G=1.0
    S=1.0
    for u in np.unique(t[t<=36]):
        risk=(t>=u).sum()
        death=((t==u)&(e==1)).sum()
        cens=((t==u)&(e==0)).sum()
        S*=1-death/risk
        if cens:
            G*=1-cens/(risk-death)
    support=dict(eligible_by_clinical_fields=176,scored=n,genes=len(genes),early_deaths=int(((e==1)&(t<=36)).sum()),
                 early_censored=int(((e==0)&(t<=36)).sum()),known_beyond_36=int((t>36).sum()),
                 censor_survival_at_36=G,km_mortality_at_36=1-S,mean_predicted_clinical=x.frozen_clinical.mean(),
                 mean_predicted_ridge=x.frozen_genes.mean(),stage_ii=int(x.stage_ii.sum()))
    out.mkdir(exist_ok=True,parents=True)
    frame=pd.DataFrame(rows)
    frame.to_csv(out/'contrasts.csv',index=False)
    (out/'support.json').write_text(json.dumps(support,indent=2),encoding='utf-8')
    print(frame.to_string(index=False),support)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--out',type=Path,default=HERE)
    a=p.parse_args()
    main(a.source,a.out)
