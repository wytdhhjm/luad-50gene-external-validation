"""Build manuscript tables, figures and the small-study sensitivity from aggregates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
PAPER.mkdir(exist_ok=True)
DATA = ROOT / "replay" / "aggregate_results"
EXT = ROOT / "external" / "results"
PERF = pd.read_csv(DATA / "performance_main.csv").set_index(["cohort", "model"])
POOL = pd.read_csv(DATA / "pooled_external.csv").set_index(["model", "measure"])
NEW = pd.read_csv(EXT / "performance.csv").set_index("model")
DEV = "TCGA-LUAD (apparent)"
ORIGINAL = ["GSE68465 external", "GSE31210", "GSE50081"]
MODELS = {"shedden_combined": "Shedden clusters", "enet_combined": "Elastic net",
          "top5": "Top 5", "top10": "Top 10", "top20": "Top 20", "top50": "Top 50"}


def f(x, sign=False):
    s = f"{x:+.3f}" if sign else f"{x:.3f}"
    return "$" + s + "$"


def ci(x, lo, hi, sign=True):
    return f"{f(x,sign)} ({f(lo,sign)}, {f(hi,sign)})"


def rows(name, data):
    (PAPER/name).write_text("".join(" & ".join(r) + r" \\" + "\n" for r in data), encoding="utf-8")


def cohort_table():
    all_co = [(co, PERF.loc[(co, "clinical")]) for co in [DEV] + ORIGINAL]
    all_co.append(("GSE37745", NEW.loc["clinical"]))
    labels = ["TCGA-LUAD (development)", "GSE68465 (two sites)", "GSE31210", "GSE50081", "GSE37745 (extension)"]
    result = []
    for (co, row), label in zip(all_co, labels):
        deaths = row["events" if co == "GSE37745" else "deaths_36m"]
        result.append([label, str(int(row.n)), str(int(deaths)), f"{100*row.observed_risk:.1f}",
                       f"{100*row.mean_predicted_risk:.1f}", f(row.auc), f(row.brier)])
    rows("cohort_rows.tex", result)


def tables():
    pool_table, uncertainty, small = [], [], []
    for model, label in MODELS.items():
        dev = PERF.loc[(DEV, model)]
        a, b = (POOL.loc[(model, k)] for k in ["delta_auc", "delta_brier"])
        pool_table.append([label, f(dev.delta_auc,True), ci(a.estimate, a.low, a.high),
                           ci(b.estimate, b.low, b.high)])
        row = [label]
        # Keep the DL variance and pooled point estimator used in the original
        # analysis. Modify its interval for residual heterogeneity and k=3.
        z = PERF.xs(model, level="model").loc[ORIGINAL]
        for key, pooled in [("delta_auc", a), ("delta_brier", b)]:
            w = 1 / (z[key+"_se"]**2 + pooled.tau2)
            mu = np.average(z[key], weights=w)
            assert abs(mu-pooled.estimate)<1e-10
            k = len(z)
            multiplier = max(1., (w*(z[key]-mu)**2).sum()/(k-1))
            width = t.ppf(.975, k-1)*np.sqrt(multiplier/w.sum())
            small.append(dict(model=model, measure=key, k=k, estimate=mu, low=mu-width,
                              high=mu+width, tau2=pooled.tau2, multiplier=multiplier))
            row.append(ci(mu, mu-width, mu+width))
        uncertainty.append(row)
    rows("pooled_rows.tex",pool_table)
    rows("sensitivity_rows.tex",uncertainty)
    pd.DataFrame(small).to_csv(ROOT/"analysis"/"few_cohort_intervals.csv",index=False)


def figures():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                         "axes.spines.right":False, "pdf.fonttype":42})
    names = ["GSE68465\nMSKCC / DFCI","GSE31210","GSE50081","Original three\npooled","GSE37745\nextension"]
    fig, axes = plt.subplots(1,2,figsize=(8.1,3.25),sharey=True)
    fig.subplots_adjust(left=.18,right=.98,bottom=.24,top=.83,wspace=.24)
    for ax, key, title in zip(axes, ["delta_auc","delta_brier"], ["A   Discrimination","B   Overall prediction error"]):
        ax.axvline(0,color="#666666",lw=1,ls="--")
        ax.axhline(3.5,color="#cccccc",lw=.8)
        for j,(model,label,color,marker) in enumerate([("shedden_combined","Shedden clusters","#19566C","o"),
                                                     ("enet_combined","Elastic net","#A54D24","s")]):
            series=[(PERF.loc[(co,model), key],PERF.loc[(co,model), key+"_low"],
                     PERF.loc[(co,model),key+"_high"]) for co in ORIGINAL]
            p=POOL.loc[(model,key)]
            series.extend([(p.estimate,p.low,p.high),
                           (NEW.loc[model,key],NEW.loc[model,key+"_low"],NEW.loc[model,key+"_high"])])
            mean,lo,hi = np.asarray(series).T
            ax.errorbar(mean,np.arange(5)+(.13 if j else -.13),
                        xerr=np.vstack([mean-lo,hi-mean]),fmt=marker,ms=4.4,lw=1.1,
                        capsize=2.2,color=color,label=label)
        ax.set_title(title,loc="left",fontsize=11,fontweight="bold")
        ax.set_xlabel("AUC difference (higher is better)" if key=="delta_auc" else
                      "Brier difference (lower is better)",fontsize=9)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y",length=0)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    axes[0].set(yticks=np.arange(5),yticklabels=names,ylim=(4.55,-.5))
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=2,frameon=False)
    fig.savefig(PAPER/"cohort_effects.pdf",bbox_inches="tight")
    plt.close(fig)

    fig, axes=plt.subplots(1,2,figsize=(7.8,3.1))
    fig.subplots_adjust(left=.105,right=.98,bottom=.30,top=.85,wspace=.31)
    for ax,key,title in zip(axes,["delta_auc","delta_brier"],["A   Discrimination","B   Overall prediction error"]):
        for pop,lab,color,mark in [(DEV,"TCGA (apparent)","#636363","o"),
                                ("pool","Original three (pooled)","#19566C","s"),
                                ("extra","GSE37745","#A54D24","^")]:
            ys=[]
            for n in [5,10,20,50]:
                model=f"top{n}"
                ys.append(PERF.loc[(DEV,model),key] if pop==DEV else
                          POOL.loc[(model,key),"estimate"] if pop=="pool" else NEW.loc[model,key])
            ax.plot([5,10,20,50],ys,marker=mark,color=color,label=lab,lw=1.3,ms=5)
        ax.axhline(0,color="#777777",lw=.8,ls="--")
        ax.set(xticks=[5,10,20,50],xlabel="Number of ranked genes",
               ylabel="Difference in " + ("AUC" if key=="delta_auc" else "Brier score"))
        ax.set_title(title,loc="left",fontsize=11,fontweight="bold")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False,fontsize=8.5)
    fig.savefig(PAPER/"ranked_genes.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    cohort_table()
    tables()
    figures()
