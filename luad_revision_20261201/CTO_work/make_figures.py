"""Rebuild CTO Figures 1 and 2 and supplementary Figure S3 from the released results."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd


WORK = Path(__file__).resolve().parent
ROOT = WORK.parent
SUBMISSION = ROOT / "CTO_submission"
ABLATION = ROOT / "ablation" / "results"
CAPACITY = ROOT / "clinical_utility" / "skill_followup" / "results"
RIDGE = "ranked50_ridge"
COHORT_NAMES = {
    "GSE68465 external": "US",
    "GSE31210": "Japan",
    "GSE50081": "Canada",
    "GSE37745": "Sweden",
    "GSE30219": "France",
}
WIDTH_MM = 174
INK = "#171717"
GRAY = "#505050"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.7,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "ps.fonttype": 42,
    "ps.useafm": False,
    "savefig.facecolor": "white",
})


def read_index(path, columns):
    return pd.read_csv(path).set_index(columns, verify_integrity=True)


def forest_axis(ax):
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=6)
    ax.tick_params(axis="x", length=3, width=0.7)
    ax.axvline(0, ls=(0, (3, 3)), lw=0.7, color=GRAY, zorder=0)


def draw_intervals(ax, values, y, marker="o", color=INK, filled=True):
    values = np.asarray(values, dtype=float)
    center, lower, upper = values.T
    assert np.all(np.isfinite(values)) and np.all(lower <= center) and np.all(center <= upper)
    assert lower.min() >= ax.get_xlim()[0] and upper.max() <= ax.get_xlim()[1]
    ax.errorbar(center, y, xerr=[center - lower, upper - center], fmt=marker, color=color,
                markerfacecolor=color if filled else "white", markeredgewidth=0.9,
                markersize=4.5, elinewidth=1.0, capsize=2.6)


def save(fig, name):
    SUBMISSION.mkdir(exist_ok=True)
    fig.savefig(SUBMISSION / f"{name}.eps", format="eps")
    fig.savefig(WORK / f"{name}.png", dpi=600)
    plt.close(fig)


def clinical_increment(contrasts):
    pooled = read_index(ABLATION / "pooled_contrasts.csv", ["model", "reference", "metric"])
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, 114 / 25.4))
    cohorts = ["GSE68465 external", "GSE31210", "GSE50081", None, "GSE37745"]
    y = [0, 1, 2, 3.1, 4.4]
    panels = [
        ("a", "Brier score difference", "brier", 0.61, (-.029, .023), [-.02, -.01, 0, .01, .02]),
        ("b", "AUC difference", "auc", 0.14, (-.149, .214), [-.1, 0, .1, .2]),
    ]
    for letter, title, metric, bottom, limits, ticks in panels:
        ax = fig.add_axes([.31, bottom, .36, .285])
        forest_axis(ax)
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_ylim(4.95, -.58)
        ax.set_yticks([])
        fig.text(.027, bottom + .315, letter, weight="bold", fontsize=9, va="baseline")
        fig.text(.062, bottom + .315, title, fontsize=9, weight="bold", va="baseline")
        fig.text(.709, bottom + .315, "Difference (95% CI)", fontsize=8.5, va="baseline")
        for cohort, row_y in zip(cohorts, y):
            if cohort is None:
                row = pooled.loc[(RIDGE, "clinical", metric)]
                values = [row.estimate, row.mkh_low, row.mkh_high]
                name = "Original three, pooled"
            else:
                row = contrasts.loc[(cohort, RIDGE, "clinical", metric)]
                values = [row.estimate, row.low, row.high]
                name = f"{COHORT_NAMES[cohort]} ({cohort.split()[0]})"
            is_pooled = cohort is None
            draw_intervals(ax, [values], [row_y], marker="D" if is_pooled else "o")
            row_fig_y = fig.transFigure.inverted().transform(ax.transData.transform((0, row_y)))[1]
            weight = "bold" if is_pooled else "normal"
            fig.text(.027, row_fig_y, name, va="center", weight=weight, fontsize=8.25)
            numeric = "{:+.3f} ({:+.3f}, {:+.3f})".format(*values).replace("-", "−")
            fig.text(.709, row_fig_y, numeric, va="center", weight=weight, fontsize=8.1)
    fig.text(.49, .023, "Joint ridge model minus age, sex and stage at three years", ha="center")
    save(fig, "Fig1")


def two_panels(height, cohorts, top, bottom, letters_y):
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(WIDTH_MM / 25.4, height / 25.4))
    fig.subplots_adjust(left=.128, right=.978, bottom=bottom, top=top, wspace=.30)
    levels = np.arange(len(cohorts))
    axes[0].set_yticks(levels, [COHORT_NAMES[name] for name in cohorts])
    axes[0].set_ylim(len(levels) - .48, -.48)
    for ax, letter in zip(axes, ["a", "b"]):
        forest_axis(ax)
        fig.text(ax.get_position().x0, letters_y, letter, weight="bold", fontsize=9)
    return fig, axes, levels


def pathology():
    comparisons = read_index(ROOT / "pathology/results/contrasts.csv", ["cohort", "base", "metric"])
    cohorts = ["GSE68465 external", "GSE50081", "GSE30219"]
    fig, axes, levels = two_panels(66, cohorts, top=.73, bottom=.24, letters_y=.775)
    specifications = [
        ("coarse", "Age, sex and stage I/II", -.14, "s", GRAY, False),
        ("tn", "Age, sex and pathological T and N", .14, "o", INK, True),
    ]
    for ax, metric, label, limits, ticks in [
        (axes[0], "auc", "Change in 3-year AUC", (-.046, .397), [0, .1, .2, .3]),
        (axes[1], "brier", "Change in 3-year Brier score", (-.039, .008), [-.03, -.02, -.01, 0]),
    ]:
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.set_xlabel(label, labelpad=7)
        for base, _, offset, marker, color, filled in specifications:
            rows = comparisons.xs((base, metric), level=("base", "metric")).loc[cohorts]
            draw_intervals(ax, rows[["estimate", "low", "high"]], levels + offset, marker, color, filled)
    handles = [Line2D([], [], color=color, marker=marker, markerfacecolor=color if filled else "white",
                      linewidth=1.0, markersize=4.5, label=name)
               for _, name, _, marker, color, filled in specifications]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .994),
               ncol=2, frameon=False, fontsize=8.25, handlelength=2.0, columnspacing=2.8)
    save(fig, "Fig2")


def fixed_capacity(contrasts):
    capacity = read_index(CAPACITY / "capacity_summary.csv", "cohort")
    cohorts = list(COHORT_NAMES)
    assert set(capacity.index) == set(cohorts)
    french = read_index(CAPACITY / "rank_france_paired.csv", "cohort").loc["GSE30219"]
    auc = contrasts.xs((RIDGE, "clinical", "auc"), level=("model", "reference", "metric"))
    auc = auc.loc[cohorts[:4], ["estimate", "low", "high"]].copy()
    auc.loc["GSE30219"] = [french.auc_difference, french.delong_low, french.delong_high]
    fig, axes, levels = two_panels(72, cohorts, top=.81, bottom=.26, letters_y=.875)
    for ax, values, label, limits, ticks in [
        (axes[0], auc, "Difference in 3-year AUC", (-.105, .38), [-.1, 0, .1, .2, .3]),
        (axes[1], capacity.loc[cohorts, ["difference_per_100", "lower_95", "upper_95"]],
         "Additional 3-year deaths identified\nper 100 patients", (-4.6, 9.4), [-4, -2, 0, 2, 4, 6, 8]),
    ]:
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.set_xlabel(label, labelpad=7)
        draw_intervals(ax, values, levels)
    supplement = WORK / "revision_stats"
    supplement.mkdir(exist_ok=True)
    fig.savefig(supplement / "FigS3.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    contrasts = read_index(ABLATION / "contrasts.csv", ["cohort", "model", "reference", "metric"])
    clinical_increment(contrasts)
    pathology()
    fixed_capacity(contrasts)
