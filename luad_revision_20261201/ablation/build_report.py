"""Build the coefficient-shrinkage figure, supplement section and analysis notes."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
COHORTS = ["GSE68465 external", "GSE31210", "GSE50081", "GSE37745"]
SHORT = ["GSE68465", "GSE31210", "GSE50081", "GSE37745"]
PLAIN, RIDGE = "ranked50_ordinary", "ranked50_ridge"


def read(name):
    return pd.read_csv(RESULTS / (name + ".csv"))


def tex_number(number, signed=False):
    return "$" + format(number, "+.3f" if signed else ".3f") + "$"


def interval(row, lo="low", hi="high"):
    return (f"{tex_number(row.estimate, True)} "
            f"({tex_number(row[lo], True)}, {tex_number(row[hi], True)})")


def tabular(labels, rows):
    lines = [r"\begin{center}\small\begin{tabular}{@{}l" + "r" * (len(labels)-1) + r"@{}}\toprule",
             " & ".join(labels) + r" \\\midrule"]
    lines.extend(" & ".join(row) + r" \\" for row in rows)
    return "\n".join(lines + [r"\bottomrule\end{tabular}\end{center}"])


def figure(contrasts, pooled):
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9, "pdf.fonttype":42})
    fig = plt.figure(figsize=(9.15, 3.18))
    grid = fig.add_gridspec(1, 5, width_ratios=[1.92, 2.12, 1.96, 2.12, 1.96],
                            left=.010, right=.995, bottom=.25, top=.79, wspace=.04)
    labels, a, numbers_a, b, numbers_b = [fig.add_subplot(grid[0,i]) for i in range(5)]
    names = ["US (GSE68465)", "Japan (GSE31210)", "Canada (GSE50081)",
             "Original three, pooled", "Sweden (GSE37745)"]
    order = [*COHORTS[:3], None, COHORTS[3]]
    positions = [0, 1, 2, 3.25, 4.75]
    for ax in [labels, a, numbers_a, b, numbers_b]:
        ax.set_ylim(5.23, -.60)
        ax.set_yticks([])
        ax.axhline(4.04, color="#acb6b7", lw=.65)
        ax.spines[:].set_visible(False)
    for ax in [labels, numbers_a, numbers_b]:
        ax.set_xlim(0,1)
        ax.set_xticks([])
    for y, name, cohort in zip(positions, names, order):
        labels.text(0, y, name, va="center", fontsize=9, weight="bold" if cohort is None else "normal")
    for ax, numbers, reference, title in [
            (a,numbers_a,PLAIN,"A   Ridge minus unpenalised 50-gene model"),
            (b,numbers_b,"clinical","B   Ridge minus clinical model")]:
        ax.set_xlim(-.205, .038)
        ax.set_xticks([-.20,-.10,0])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:.2f}".replace("-", "−")))
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#6d7577")
        ax.tick_params(axis="x",length=3,color="#6d7577",labelsize=8.5)
        ax.axvline(0,ls=(0,(3,3)),lw=.8,color="#556264",zorder=0)
        fig.text(ax.get_position().x0,.943,title,ha="left",va="top",fontsize=10,weight="bold")
        numbers.set_title("Difference (95% CI)",loc="left",fontsize=8.5,color="#455154",pad=3)
        for y,cohort in zip(positions,order):
            if cohort is None:
                point = pooled.loc[(RIDGE,reference,"brier")]
                lo,hi = point.mkh_low,point.mkh_high
            else:
                point = contrasts.loc[(cohort,RIDGE,reference,"brier")]
                lo,hi = point.low,point.high
            mid = point.estimate
            assert ax.get_xlim()[0] < lo <= mid <= hi < ax.get_xlim()[1]
            ax.errorbar(mid,y,xerr=[[mid-lo],[hi-mid]],fmt="D" if cohort is None else "o",
                        ms=5.3 if cohort is None else 4.5, color="#174d5b",capsize=2.4,lw=1.35)
            literal = f"{mid:+.3f} ({lo:+.3f}, {hi:+.3f})".replace("-", "−")
            numbers.text(0,y,literal,ha="left",va="center",fontsize=8.2,
                         weight="bold" if cohort is None else "normal")
    fig.text(.52,.055,"36-month Brier score difference (negative values favour ridge)",
             ha="center",va="bottom",fontsize=9.5)
    (HERE/"figures").mkdir(exist_ok=True)
    fig.savefig(HERE/"figures/coefficient_shrinkage.pdf",bbox_inches="tight",pad_inches=.06)
    plt.close(fig)


def main():
    contrasts = read("contrasts").set_index(["cohort","model","reference","metric"])
    pooled = read("pooled_contrasts").set_index(["model","reference","metric"])
    random = read("random_summary").set_index(["cohort","fit","metric"])
    perf = read("core_performance").set_index(["cohort","model"])
    blocks = read("component_scores").set_index(["cohort","clinical_coefficients","include_top50_genes"])
    choice = read("lambda_selection")
    ranked_lambda = choice.loc[choice.winner_ranked,"lambda"].item()
    random_lambda = choice.loc[choice.winner_random,"lambda"].item()
    overlap = read("overlap").query("first != 'full' and second != 'full'").shared
    outer = read("nested_oof")
    assert outer.heldout.sum() == 383 and outer.events.sum() == 82 and len(overlap)==10
    nested = {var: np.average(outer[var], weights=outer.heldout) for var in ["clinical","ordinary","ridge"]}
    qc = read("ordinary_fit_checks")
    final_random = qc[qc.split.eq("full") & qc.panel.str.startswith("random")]
    n_flagged = ((final_random.aliased_count>0) | (final_random.warning_count>0)).sum()
    assert len(final_random)==50
    chk = read("component_checks")
    assert len(chk)==10 and chk.absolute_error.max()<1e-10
    figure(contrasts,pooled)
    parts = [r"\clearpage\stitle{S11. Why did the unpenalised 50-gene model fail?}",
             "This post hoc experiment used the original development and external populations. "
             "The unpenalised and ridge models used the same ranked genes and clinical variables. "
             "Only gene coefficients received the ridge penalty. At every training split, all 12,414 genes "
             "were re-ranked by their univariable Cox Wald statistic. Five-fold tuning used held-out "
             "36-month Brier loss with censoring weights estimated in the training fold. "
             "An additional four-fold tuning loop within each of the five outer folds gave an internal "
             "assessment in which each outer test patient was excluded from gene and penalty selection.",
             f"TCGA tuning selected $\\lambda={ranked_lambda:g}$ for the ranked panel and "
             f"$\\lambda={random_lambda:g}$ for the random-panel procedure (mean loss over 50 panels). "
             f"Across the ten pairs of outer training folds, {overlap.min()}--{overlap.max()} genes "
             f"were shared out of 50 (median {overlap.median():g}). Patient-weighted nested "
             f"Brier scores were {nested['clinical']:.3f} (clinical), {nested['ordinary']:.3f} "
             f"(unpenalised) and {nested['ridge']:.3f} (ridge).",
             r"\paragraph{Paired differences at 36 months.} Each cell gives the difference and a 95\% interval."]
    for metric in ["brier","auc"]:
        rows=[]
        for cohort,label in zip(COHORTS,SHORT):
            rows.append([label,interval(contrasts.loc[(cohort,RIDGE,PLAIN,metric)]),
                         interval(contrasts.loc[(cohort,RIDGE,"clinical",metric)])])
        rows.append(["Original three, pooled",
                     interval(pooled.loc[(RIDGE,PLAIN,metric)],"mkh_low","mkh_high"),
                     interval(pooled.loc[(RIDGE,"clinical",metric)],"mkh_low","mkh_high")])
        parts.append(tabular(["Cohort","Ridge minus unpenalised","Ridge minus clinical"],
                             [[r"\textit{"+("Brier score" if metric=="brier" else "AUC")+"}", "", ""]]+rows))
    parts.append("The original three-cohort pooled rows use modified Knapp--Hartung intervals. "
                 "The Swedish extension (GSE37745) was scored separately. Each external contrast "
                 "conditions on the TCGA fits. Differences are paired within patient.")
    parts.append(r"\clearpage\stitle{S11 (continued). Screening and coefficient checks}")
    parts.append("The 50 random panels each contained 50 genes drawn from the same 12,414 candidates, "
                 "independently of survival (seed 20261201). The table gives Brier scores and the number "
                 "of random panels with higher error than the ranked panel at the same penalty. "
                 "The median and interquartile range describe variability across panels in the same patients.")
    for method,title in [("ordinary","Unpenalised"),("rankedlambda","Matched ridge")]:
        rows=[]
        for co,label in zip(COHORTS,SHORT):
            r=random.loc[(co,method,"brier")]
            rows.append([label,f"{r.ranked:.3f}",f"{r['median']:.3f} ({r.q25:.3f}, {r.q75:.3f})",
                         f"{int(r.ranked_better)}/50"])
        parts.append(tabular([title,"Ranked","Random, median (IQR)","Ranked had lower error"],rows))
    parts.append(f"Among the 50 final random-panel unpenalised fits, {n_flagged} "
                 "had an aliased term or a fitting warning. All panels were retained. "
                 "Non-estimable coefficients were set to zero for prediction. "
                 "The release records individual warnings and results under the random panels' own tuned penalty.")
    parts.append(r"\paragraph{Which coefficients carried the excess error?} "
                 "Columns show the source of age, sex and stage coefficients and whether the original "
                 "unpenalised gene coefficients were included. Each combination received its own Breslow "
                 "baseline estimated in TCGA. The table gives 36-month Brier scores.")
    rows=[]
    for co,label in zip(COHORTS,SHORT):
        rows.append([label]+[f"{blocks.loc[(co,source,use),'brier']:.3f}" for source,use in
                             [("clinical",False),("top50",False),("clinical",True),("top50",True)]])
    parts.append(tabular(["Cohort",r"\shortstack{Clinical fit\\no genes}",
                          r"\shortstack{Top-50 fit\\no genes}",r"\shortstack{Clinical fit\\with genes}",
                          r"\shortstack{Top-50 fit\\with genes}"],rows))
    (HERE/"supplement_section.tex").write_text("\n\n".join(parts)+"\n",encoding="utf-8")
    report(contrasts,pooled,random,perf,blocks,ranked_lambda,random_lambda,nested,overlap,n_flagged)


def report(contrasts,pooled,random,perf,blocks,rank_lam,random_lam,nested,overlap,n_flagged):
    p=pooled.loc[(RIDGE,PLAIN,"brier")]
    c=pooled.loc[(RIDGE,"clinical","brier")]
    s=contrasts.loc[("GSE37745",RIDGE,PLAIN,"brier")]
    lines=["# 50 基因模型为什么在外部失准？","",
           "把同一份基因名单交给两种拟合方法，是本次对照的核心。一个方法自由估计所有系数，另一个方法只对基因系数施加岭惩罚，两者都重新估计年龄、性别和分期的系数。惩罚强度完全由 TCGA 的训练数据决定。外部队列及其原模型表现此前已知，本次属于事后分析。","",
           f"原三个队列中，收缩相对原拟合的 Brier 差为 {p.estimate:+.3f}（小样本 95% 区间 {p.mkh_low:+.3f} 至 {p.mkh_high:+.3f}）。相对临床模型的差为 {c.estimate:+.3f}（{c.mkh_low:+.3f} 至 {c.mkh_high:+.3f}）。瑞典队列单独验证，收缩相对原拟合的差为 {s.estimate:+.3f}（{s.low:+.3f} 至 {s.high:+.3f}）。Brier 越低，估计个人三年死亡概率的误差越小。","",
           "| 验证队列 | 临床模型 | 原 50 基因 | 同 50 基因加收缩 | 收缩后胜过几套同惩罚随机面板 |",
           "| --- | ---: | ---: | ---: | ---: |"]
    for co,label in zip(COHORTS,SHORT):
        row=[perf.loc[(co,m),"brier"] for m in ["clinical",PLAIN,RIDGE]]
        count=random.loc[(co,"rankedlambda","brier"),"ranked_better"]
        lines.append(f"| {label} | {row[0]:.3f} | {row[1]:.3f} | {row[2]:.3f} | {int(count)}/50 |")
    extra = [blocks.loc[(co,"top50",True),"brier"]-blocks.loc[(co,"top50",False),"brier"] for co in COHORTS]
    lines += ["",f"单独保留原 50 基因模型的临床系数，加入原基因系数使四队列 Brier 增加 {min(extra):.3f} 至 {max(extra):.3f}。训练折两两比较，50 个入选基因只重合 {overlap.min()} 至 {overlap.max()} 个。"
              "系数收缩消除了原模型的大部分额外误差，筛出的基因能提供多少额外信息仍取决于人群。","",""
              "[全部配对比较](results/contrasts.csv) · [汇总区间](results/pooled_contrasts.csv) · [系数互换](results/component_scores.csv) · [分析计划](plan.md)"]
    (HERE/"analysis-report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    stats=f"""# 统计说明

开发集 383 人、82 例三年内死亡。按三年死亡分层做五折验证，训练折内重新排序所有候选基因，只用训练折均值和样本标准差转换留出患者。训练折反向 Kaplan–Meier 估计删失分布。岭回归仅惩罚基因系数。最终选择的 λ 为 {rank_lam:g}（排名面板）和 {random_lam:g}（随机面板共用）。在每个外层训练折再做四折调参，外层留出患者按人数加权的 Brier 为 {nested['clinical']:.4f}（临床）、{nested['ordinary']:.4f}（无惩罚），及 {nested['ridge']:.4f}（岭回归）。

主要估计为同一批患者上岭模型减无惩罚模型的 36 个月 Brier 差。逐队列区间使用配对影响函数标准误；预设的汇总仅包含原三队列，点估计用 DerSimonian–Laird 随机效应，另给修正 Knapp–Hartung 95% 区间（2 个自由度）。AUC、相对临床模型的差值和校准斜率属于次要终点。外部区间以已拟合模型为条件，均为逐项区间。随机面板计数与四分位距仅描述同一批患者上面板间的变化。

50 个随机面板中，有 {n_flagged} 个在 TCGA 全数据的无惩罚拟合出现警告或不可估系数。沿用 Cox 预测惯例，别名系数置零，保留全部面板。排名面板在嵌套验证的 20 个内层拟合中有 2 个普通 Cox 拟合达到默认迭代上限。另将上限由 20 提至 80，这两次拟合均收敛，5 个外折选出的惩罚和全部嵌套验证结果相同。训练与验证队列的临床基准和原 Top-50 分数均与原修正稿对照。原外部人群和基准表现已经公开，缺乏对全新人群的前瞻检验。

[嵌套验证](results/nested_oof.csv) · [拟合警告](results/ordinary_fit_checks.csv) · [外部复核](results/reference_checks.csv)
"""
    (HERE/"stats-appendix.md").write_text(stats,encoding="utf-8")
    (HERE/"figure-catalog.md").write_text(
        "# 系数收缩对照图\n\n[矢量图](figures/coefficient_shrinkage.pdf)\n\n"
        "图 1 比较岭模型与两个参照模型的三年死亡风险预测误差。A 图固定 50 个基因，参照模型自由估计基因系数；"
        "B 图的参照模型只使用年龄、性别和分期。横轴采用相同尺度，负值表示岭模型的 Brier 评分更低。\n\n"
        "圆点与横线为同一队列患者的配对差值和 95% 置信区间。菱形汇总美国、日本和加拿大三个队列，"
        "点估计用 DerSimonian–Laird 随机效应模型，区间用修正 Knapp–Hartung 方法（2 个自由度）。"
        "分隔线下的瑞典队列为单独验证。\n\n"
        "[逐队列配对差值](results/contrasts.csv) · [原三队列汇总](results/pooled_contrasts.csv)\n",encoding="utf-8")


if __name__=="__main__":
    main()
