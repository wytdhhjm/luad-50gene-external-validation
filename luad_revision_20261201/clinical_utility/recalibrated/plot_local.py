"""Rebuild both local cross-fit figures from the released aggregate tables."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
COHORTS = {"GSE68465 external": "United States", "GSE31210": "Japan",
           "GSE50081": "Canada", "GSE37745": "Sweden"}
FROZEN = "#7a5492"
UPDATED = "#14665f"
INK = "#142833"
MUTED = "#495866"
GRID = "#dce1e4"
plt.rcParams.update({"font.family":"DejaVu Sans", "pdf.fonttype":42,
                     "text.color":INK, "axes.labelcolor":INK,
                     "xtick.color":MUTED, "ytick.color":MUTED, "font.size":10})


def keys():
    return [Line2D([], [], marker=mark, markerfacecolor=color, markeredgecolor=color,
                   color=color, linewidth=1.5, markersize=6, label=label)
            for mark, color, label in [("o", FROZEN, "Frozen baseline"),
                                       ("s", UPDATED, "Locally updated baseline (5-fold cross-fit)")]]


def forest():
    table = pd.read_csv(RESULTS/"local_net_benefit.csv")
    effect = table.query("strategy == 'selective' and reference == 'clinical'").set_index(
        ["cohort", "evaluation"], verify_integrity=True)
    n = pd.read_csv(RESULTS/"local_decisions.csv").query("evaluation == 'crossfit'").set_index("cohort").n
    fig = plt.figure(figsize=(9.3, 5.7))
    ax = fig.add_axes([.205, .21, .49, .53])
    ax.axvline(0, color=MUTED, linewidth=1, linestyle="--", zorder=1)
    centers = np.array([3., 2., 1., 0.])
    ticklabels = []
    for y, (cohort, name) in zip(centers, COHORTS.items()):
        ticklabels.append(f"{name}\n{cohort.split()[0]} · n = {n[cohort]}")
        for evaluation, offset, color, marker in [("frozen", .17, FROZEN, "o"),
                                                  ("crossfit", -.17, UPDATED, "s")]:
            row = effect.loc[cohort, evaluation]
            est, low, high = row[["estimate_per_100", "low_per_100", "high_per_100"]]
            ax.errorbar(est, y+offset, xerr=[[est-low],[high-est]], fmt=marker,
                        color=color, capsize=3.1, linewidth=1.65, markersize=5.8)
            ax.text(1.055, y+offset, f"{est:+.2f}   ({low:+.2f}, {high:+.2f})",
                    transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.2, color=color)
    ax.set(xlim=(-5, 11), ylim=(-.49, 3.48), yticks=centers, yticklabels=ticklabels,
           xticks=[-4,-2,0,2,4,6,8,10], xlabel="Net benefit difference per 100 patients")
    ax.xaxis.set_label_coords(.50, -.16)
    ax.tick_params(axis="y", length=0, pad=10)
    ax.tick_params(axis="x", length=3)
    ax.grid(axis="x", color=GRID, linewidth=.7)
    ax.set_axisbelow(True)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    fig.text(.048, .929, "Does selective testing improve referral decisions?", fontsize=17, weight="bold")
    fig.text(.048, .866, "Selective testing minus clinical assessment alone, before and after local cross-fit calibration.",
             fontsize=10.5, color=MUTED)
    fig.legend(handles=keys(), loc="center left", bbox_to_anchor=(.043, .801),
               ncol=2, frameon=False, handlelength=1.6, columnspacing=2, fontsize=9.5)
    ax.text(1.055, 1.018, "Difference (95% interval)", transform=ax.transAxes, fontsize=9.2, weight="bold")
    fig.text(.048,.070,"Three-year mortality threshold 20%. Molecular testing was restricted to a clinical risk of 15–25%.",
             fontsize=9, color=MUTED)
    fig.text(.048,.031,"Intervals are paired patient-bootstrap percentiles (2,000 resamples); local baselines were refitted in each resample.",
             fontsize=8.7, color=MUTED)
    fig.savefig(FIGURES/"local_net_benefit.pdf", metadata={"CreationDate":None, "ModDate":None})
    plt.close(fig)


def calibration():
    tbl = pd.read_csv(RESULTS/"local_calibration.csv").set_index(["cohort", "model", "evaluation"],
                                                                 verify_integrity=True)
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 6.2))
    fig.subplots_adjust(left=.137, right=.968, top=.696, bottom=.185, wspace=.43, hspace=.76)
    fig.text(.044,.932,"Mean predicted risk after local cross-fit calibration", fontsize=17, weight="bold")
    fig.text(.044,.871,"Each patient’s updated risk uses the other four folds to estimate the local baseline.", fontsize=10.5, color=MUTED)
    observed_key = Line2D([],[], color=INK, linestyle="--", linewidth=1.3, label="Observed risk (Kaplan–Meier)")
    fig.legend(handles=keys()+[observed_key], loc="center left", bbox_to_anchor=(.042,.803), ncol=3,
               frameon=False, handlelength=1.3, columnspacing=1.35, fontsize=9)
    for ax, (cohort, name) in zip(axes.flat, COHORTS.items()):
        t = tbl.loc[cohort]
        observed = 100*t.observed_km_risk.iloc[0]
        assert t.observed_km_risk.nunique()==1
        ax.set_title(f"{name}   ·   Observed {observed:.1f}%", loc="left", fontsize=11, weight="bold", pad=8)
        ax.axvline(observed, color=INK, linestyle="--", linewidth=1.3, zorder=1)
        for y, model in [(1, "clinical"), (0,"ridge")]:
            before = 100*t.loc[(model,"frozen"),"mean_risk"]
            after = 100*t.loc[(model,"crossfit"),"mean_risk"]
            ax.plot([before,after], [y,y], color="#9faab0", linewidth=2.2, zorder=2)
            ax.plot(before, y, marker="o", color=FROZEN, markersize=6, zorder=3)
            ax.plot(after, y, marker="s", color=UPDATED, markersize=6, zorder=3)
        ax.set(xlim=(0,40), ylim=(-.64,1.64), yticks=[1,0],
               yticklabels=["Clinical", "Clinical\n+ genes"], xticks=[0,10,20,30,40])
        ax.tick_params(axis="y", length=0, pad=7, labelsize=9)
        ax.tick_params(axis="x", length=3, labelsize=9)
        ax.grid(axis="x", color=GRID, linewidth=.75)
        ax.set_axisbelow(True)
        for side in ["top","right","left"]:
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
    fig.text(.53, .104, "Three-year all-cause mortality risk (%)", ha="center", fontsize=10.5)
    fig.text(.044,.044,"Points show cohort-wide means. Agreement in the mean does not establish calibration across individual risk levels.",
             fontsize=9, color=MUTED)
    fig.savefig(FIGURES/"local_risk_calibration.pdf", metadata={"CreationDate":None, "ModDate":None})
    plt.close(fig)


if __name__ == "__main__":
    FIGURES.mkdir(parents=True, exist_ok=True)
    forest()
    calibration()
