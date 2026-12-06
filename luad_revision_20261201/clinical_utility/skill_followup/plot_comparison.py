"""Show global discrimination and case yield under the same referral capacity."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE/"results"


def main():
    capacity = pd.read_csv(DATA/"capacity_summary.csv").set_index("cohort")
    earlier = pd.read_csv(HERE.parents[1]/"ablation/results/contrasts.csv")
    auc = earlier.query("model=='ranked50_ridge' and reference=='clinical' and metric=='auc'")
    auc = auc.set_index("cohort")[["estimate","low","high"]]
    french = pd.read_csv(DATA/"rank_france_paired.csv").iloc[0]
    auc.loc[french.cohort] = [french.auc_difference,french.delong_low,french.delong_high]
    fig, axes = plt.subplots(1,2,figsize=(9,3.8),sharey=True)
    mids = np.arange(len(capacity))
    settings = [(auc.loc[capacity.index], "A   Overall risk ranking", "Difference in 3-year AUC",
                 ["estimate","low","high"], "#15546d"),
                (capacity, "B   Fixed assessment capacity", "Extra deaths identified by 3 years per 100 patients",
                 ["difference_per_100","lower_95","upper_95"], "#905325")]
    for ax, (data, title, xlabel, cols, color) in zip(axes, settings):
        estimates, lower, upper = data[cols].to_numpy().T
        ax.axvline(0, color="#82909a", ls="--", lw=1)
        ax.errorbar(estimates,mids,xerr=[estimates-lower,upper-estimates],
                    fmt="o",ms=6,color=color,lw=1.65,capsize=3)
        ax.set_title(title,loc="left",fontsize=12,fontweight="bold",pad=12)
        ax.set_xlabel(xlabel,fontsize=10,labelpad=8)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="y",length=0,pad=6)
        ax.grid(axis="y",color="#edf0f2")
        ax.set_axisbelow(True)
    axes[0].set_yticks(mids,["US","Japan","Canada","Sweden","France"])
    axes[0].set_ylim(len(capacity)-.5,-.5)
    fig.subplots_adjust(left=.095,right=.98,bottom=.30,top=.84,wspace=.28)
    fig.text(.095,.095,"Both panels compare clinical plus 50 genes with clinical only. Bars show paired 95% intervals.",fontsize=9)
    fig.text(.095,.04,"In panel B both strategies refer the same number of people, the top fifth rounded up per cohort.",fontsize=9)
    out = HERE/"figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out/"rank_and_capacity.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__ == "__main__":
    main()
