"""Post-result diagnostic: stage-specific censoring weights for the same fixed predictions.

This diagnostic was specified after viewing the marginal IPCW comparison and the high
frequency of censoring. Conditioning the censoring distribution on broad stage addresses
one specific departure from marginal independent censoring.
"""
import numpy as np
import pandas as pd


def check(clin, predictions, repeats=2000, seed=720942026):
    t=clin.os_time_months.to_numpy()
    e=clin.os_event.to_numpy(bool)
    stages=clin.stage_ii.to_numpy()
    n=len(t)
    case=e & (t<=36)
    control=t>36
    stage_data=[]
    for stage in np.unique(stages):
        mask=stages==stage
        selected=np.flatnonzero(mask)
        times,indices=np.unique(t[mask],return_inverse=True)
        stage_data.append((int(stage),selected,times,indices))
    concordance=[(p[case,None]>p[None,control])+0.5*(p[case,None]==p[None,control]) for p in predictions]

    def evaluate(w):
        case_weights=np.zeros(n)
        control_weights=np.zeros(n)
        diagnostics=[]
        for stage,ix,times,indices in stage_data:
            observed=np.bincount(indices,weights=w[ix],minlength=len(times))
            dead=np.bincount(indices,weights=w[ix]*e[ix],minlength=len(times))
            at_risk=np.cumsum(observed[::-1])[::-1]
            hazard=np.divide(observed-dead,at_risk-dead,out=np.zeros_like(observed),where=at_risk>dead)
            g=np.r_[1.,np.cumprod(1.-hazard)]
            at36=np.searchsorted(times,36,side="right")
            failures=case[ix] & (w[ix]>0)
            if g[at36]<=0 or np.any(g[indices[failures]]<=0):
                return None,None
            case_weights[ix[failures]]=w[ix[failures]] / g[indices[failures]]
            control_weights[ix[control[ix]]]=w[ix[control[ix]]] / g[at36]
            diagnostics.append(dict(stage="II" if stage else "I",n=len(ix),deaths_by_36=int(case[ix].sum()),
                                    censored_by_36=int((~e[ix] & (t[ix]<=36)).sum()),
                                    known_beyond_36=int(control[ix].sum()),censoring_survival_36=g[at36]))
        wc,wn=case_weights[case],control_weights[control]
        if wc.sum()<=0 or wn.sum()<=0:
            return None,None
        metrics=[]
        for p,c in zip(predictions,concordance):
            b=(wc @ (1-p[case])**2 + wn @ p[control]**2) / n
            a=np.sum(c*wc[:,None]*wn[None,:]) / (wc.sum()*wn.sum())
            metrics.append((b,a))
        return np.asarray(metrics),diagnostics

    point,info=evaluate(np.ones(n))
    rng=np.random.default_rng(seed)
    deltas=[]
    for _ in range(repeats):
        rep,_=evaluate(np.bincount(rng.integers(n,size=n),minlength=n))
        if rep is not None:
            deltas.append(rep[1]-rep[0])
    assert len(deltas)>=0.99*repeats
    ci=np.quantile(deltas,[.025,.975],axis=0)
    result=pd.DataFrame([dict(metric=m,clinical=point[0,i],ridge=point[1,i],difference=point[1,i]-point[0,i],
                              low=ci[0,i],high=ci[1,i],valid_bootstraps=len(deltas))
                         for i,m in enumerate(["brier","auc"])])
    return result,pd.DataFrame(info)
