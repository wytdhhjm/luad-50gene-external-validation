"""Render the paired pathology comparison from aggregate results."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE / "results"
COHORTS = {"GSE68465 external": ("US", "美国两中心"),
           "GSE50081": ("Canada", "加拿大"), "GSE30219": ("France", "法国")}


def draw_figure(contrasts):
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(8.3, 3.45))
    levels = np.arange(len(COHORTS))
    for ax, metric, title, xlabel in zip(
        axes, ["auc", "brier"],
        ["A   Risk ranking", "B   Absolute risk error"],
        ["Change in 3-year AUC (higher is better)", "Change in 3-year Brier score (lower is better)"]
    ):
        ax.axvline(0, color="#66717b", linestyle="--", lw=1)
        for base, name, offset, color, marker in [
            ("coarse", "Age, sex, stage I/II", -0.12, "#925736", "s"),
            ("tn", "Age, sex, pathological T and N", 0.12, "#14546c", "o")
        ]:
            rows = contrasts.xs((base, metric), level=("base", "metric")).loc[list(COHORTS)]
            pt = rows.estimate.to_numpy()
            ax.errorbar(pt, levels + offset, xerr=[pt - rows.low, rows.high - pt],
                        fmt=marker, markersize=4.7, color=color, capsize=2.5, lw=1.5, label=name)
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        ax.set_xlabel(xlabel, fontsize=9)
        ax.tick_params(axis="both", labelsize=9)
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].set_yticks(levels, [names[0] for names in COHORTS.values()])
    axes[0].set_ylim(2.5, -0.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.53, 1.0),
               frameon=False, ncol=2, fontsize=9)
    fig.subplots_adjust(left=.1, right=.98, bottom=.25, top=.77, wspace=.24)
    fig.text(.1, .035, "Points show the change on adding the fixed 50-gene score. Bars show paired 95% intervals.",
             fontsize=8.5)
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "pathology_comparison.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def signed(value, digits):
    return f"{value:+.{digits}f}".replace("-", "−")


def interval(row, digits=3):
    return f"{signed(row.estimate, digits)}（{signed(row.low, digits)} 至 {signed(row.high, digits)}）"


def write_report(contrasts):
    performance = pd.read_csv(DATA / "performance.csv").set_index(["cohort", "model", "metric"])
    flow = pd.read_csv(DATA / "flow.csv").set_index("cohort")
    interaction = pd.read_csv(DATA / "interaction.csv").set_index(["cohort", "metric"])
    capacity = pd.read_csv(DATA / "capacity.csv").set_index("cohort")
    rows = [
        "# 已知病理 T 和 N 后，50 个基因还能多告诉我们什么？",
        "",
        "在法国，基因评分在年龄、性别、原发肿瘤 T 分类和淋巴结 N 分类之外，仍提高了三年死亡风险排序，也降低了概率预测误差。美国和加拿大的两个指标方向相同，区间都跨过零。法国 84 人中有 71 人为 T1、82 人为 N0，这个增量描述的是以淋巴结阴性患者为主的整个队列。",
        "",
        "## 对同一批患者做比较",
        "",
        "原研究的 383 名 TCGA 患者有 377 人同时记录了病理 T 和 N，其中 81 人三年内死亡。在这 377 人中，分别用年龄、性别和 I/II 期，或用年龄、性别、T1/T2/T3–4 和 N0/淋巴结阳性训练临床模型。每种临床模型都再拟合一次，加入原 50 基因评分，固定基因系数，仅重新估计临床系数和基线风险。表达标准化沿用原批次。外部患者仅用于评价。",
        "",
        "| 外部队列 | 人数 / 三年死亡 | 病理临床 AUC → 加基因 | AUC 配对差（95% 区间） | 病理临床 Brier → 加基因 | Brier 配对差（95% 区间） |",
        "|---|---:|---:|---:|---:|---:|"
    ]
    for cohort, (_, name) in COHORTS.items():
        values = []
        for metric in ("auc", "brier"):
            before = performance.loc[(cohort, "tn", metric), "estimate"]
            after = performance.loc[(cohort, "tn_genes", metric), "estimate"]
            values.extend([f"{before:.3f} → {after:.3f}", interval(contrasts.loc[(cohort, "tn", metric)])])
        people = flow.loc[cohort]
        rows.append("| " + " | ".join([name, f"{people.paired_TN} / {people.paired_TN_events_36m}", *values]) + " |")

    rows.extend([
        "",
        "AUC 升高代表排序改善，Brier 降低代表三年死亡概率估得更准。表内使用配对患者自助抽样 2,000 次的百分位区间，每次重新估计删失权重。区间反映固定模型在目标队列的抽样误差。日本和瑞典的 GEO 系列矩阵记录了综合分期，此次逐例 T/N 比较覆盖美、加、法三队列。此处的 T 分类沿用各队列的记录，未用它换算连续肿瘤直径。[分期字段及人数](results/pathology_fields.csv) · [模型与区间计算方案](plan.md)",
        "",
        "## 临床分期的写法会改变基因增量吗？",
        "",
        "同样用 377 人训练、保持外部患者和分子评分相同，比较两种临床模型中加基因带来的 AUC 变化。这样可以直接检验用病理 T 和 N 替换粗分期会使增量改变多少。",
        "",
        "| 队列 | 用 I/II 期时的 AUC 增量 | 用 T/N 时的 AUC 增量 | 后者减前者（95% 区间） |",
        "|---|---:|---:|---:|"
    ])
    for cohort, (_, name) in COHORTS.items():
        coarse = contrasts.loc[(cohort, "coarse", "auc"), "estimate"]
        detail = contrasts.loc[(cohort, "tn", "auc"), "estimate"]
        rows.append(f"| {name} | {signed(coarse, 3)} | {signed(detail, 3)} | "
                    f"{interval(interaction.loc[(cohort, 'auc')], 4)} |")

    rows.extend([
        "",
        "三个队列中，改变分期写法所产生的增量差值都接近零，区间均含零。法国的排序改善在两种分期写法下都存在。[比较图](figures/pathology_comparison.pdf) · [全部配对差](results/contrasts.csv) · [两种增量之差](results/interaction.csv)",
        "",
        "## 名额相同，能多识别几人？",
        "",
        "每个模型分别选出预测风险最高的五分之一，人数向上取整。法国三年结局完整，可直接清点死亡人数。美国和加拿大有人提前结束随访，按入选患者的 Kaplan–Meier 三年死亡率估算人数。每次配对重抽均重排并选满名额。",
        "",
        "| 队列 | 每种模型的名额 | 病理临床模型识别的死亡人数 | 加基因后识别的死亡人数 | 每百名患者识别数之差（95% 区间） |",
        "|---|---:|---:|---:|---:|"
    ])
    for cohort, (_, name) in COHORTS.items():
        c = capacity.loc[cohort]
        diff = f"{signed(c.difference_per_100, 2)}（{signed(c.lower_95, 2)} 至 {signed(c.upper_95, 2)}）"
        rows.append(f"| {name} | {int(c.k)} | {c.tn_estimated_selected_deaths:.2f} | "
                    f"{c.tn_genes_estimated_selected_deaths:.2f} | {diff} |")
    rows.extend([
        "",
        "法国只有 17 个名额。两份名单有 6 人重合，加入基因多识别了 2 名三年内死亡者。三个队列的等名额差值区间都包含零。本研究能估计模拟转评选中了谁，转评后的治疗效果需要有实际干预与随访的数据。[名额与删失明细](results/capacity.csv)",
        "",
        "主稿另报告了法国一项不同的比较。在原 I/II 期全员基因模型上，用四个外部队列的基线替换 TCGA 基线，风险排序完全相同。20% 风险线以上的人数从 50 减到 20，少选的 30 人中有 12 人三年内死亡、18 人活到三年。该阈值下的净获益每百人减少 8.93（95% 区间减少 0.60 至 18.46）。[原始转评人数](../clinical_utility/recalibrated/fresh/results/classified.csv) · [基线转移的配对差](../clinical_utility/recalibrated/fresh/results/update_effects.csv)"
    ])
    (HERE / "analysis-report.md").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    contrasts = pd.read_csv(DATA / "contrasts.csv").set_index(["cohort", "base", "metric"])
    if not contrasts.index.is_unique or set(contrasts.index.get_level_values("cohort")) != set(COHORTS):
        raise ValueError("Expected unique comparisons from all three external cohorts.")
    draw_figure(contrasts)
    write_report(contrasts)
