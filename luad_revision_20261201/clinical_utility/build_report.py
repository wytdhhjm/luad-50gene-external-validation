"""Build decision-curve plots and a Chinese readout from aggregate estimates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
COHORTS = ["GSE68465 external", "GSE31210", "GSE50081", "GSE37745"]
LABELS = ["US", "Japan", "Canada", "Sweden"]
ZH = ["美国", "日本", "加拿大", "瑞典"]


def interval(row, scale=100):
    return f"{scale*row.estimate:+.2f}（{scale*row.low:+.2f} 至 {scale*row.high:+.2f}）"


def main():
    curves = pd.read_csv(RESULTS/"decision_curves.csv")
    fixed = pd.read_csv(RESULTS/"decision_20.csv").set_index(["cohort","strategy","reference"])
    targeted = pd.read_csv(RESULTS/"targeted_net_benefit.csv").set_index(["cohort","strategy","reference"])
    operations = pd.read_csv(RESULTS/"targeted_classification.csv").set_index("cohort").loc[COHORTS]
    assert operations.n.sum() == 585
    assert np.allclose(fixed.xs(("ridge","absolute"),level=["strategy","reference"]).loc[COHORTS,"estimate"],
                       targeted.xs(("universal","absolute"),level=["strategy","reference"]).loc[COHORTS,"estimate"])
    plt.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42,"font.size":9,
                         "axes.spines.right":False,"axes.spines.top":False})
    fig,(a,b)=plt.subplots(1,2,figsize=(10,3.8),layout="constrained",gridspec_kw={"width_ratios":[1.28,1]})
    a.axhline(0,color="#777777",ls="--",lw=.9)
    a.axvline(20,color="#777777",ls=":",lw=1)
    for co,label,col,ls in zip(COHORTS,LABELS,["#146078","#BD572D","#497244","#614C84"],["-","--","-.",":"]):
        x=curves[curves.cohort.eq(co)].pivot(index="threshold",columns="strategy",values="net_benefit")
        assert len(x)==46
        a.plot(100*x.index,100*(x.ridge-x.clinical),color=col,ls=ls,lw=1.65,label=label)
        a.scatter(20,100*fixed.loc[(co,"ridge","clinical"),"estimate"],color=col,s=16,zorder=4)
    a.set(xlabel="Decision threshold for 3-year mortality (%)",ylabel="Net benefit gain per 100 patients",
          xticks=[5,10,20,30,40,50],xlim=(4.5,50.5))
    a.set_title("A   Universal testing versus clinical only",loc="left",fontsize=10.5,fontweight="bold")
    a.legend(frameon=False,ncol=2,fontsize=8)
    b.axvline(0,color="#777777",ls="--",lw=.9)
    b.axhline(2.5,color="#cccccc",lw=.8)
    for i,(data,name,label,col,marker) in enumerate([
        (fixed,"ridge","Universal testing","#146078","o"),
        (targeted,"selective","Selective testing","#A64F2E","s")]):
        rows=data.loc[[(co,name,"clinical") for co in COHORTS]]
        mid,low,high=100*rows.estimate.to_numpy(),100*rows.low.to_numpy(),100*rows.high.to_numpy()
        b.errorbar(mid,np.arange(4)+(-.13 if i==0 else .13),xerr=[mid-low,high-mid],label=label,
                   fmt=marker,ms=4.5,capsize=2.7,lw=1.3,color=col)
    b.set(yticks=range(4),yticklabels=LABELS,ylim=(3.85,-.65),xlabel="Net benefit gain per 100 versus clinical only")
    b.set_title("B   At the 20% threshold",loc="left",fontsize=10.5,fontweight="bold")
    b.legend(frameon=False,fontsize=8,loc="lower right")
    (HERE/"figures").mkdir(exist_ok=True)
    fig.savefig(HERE/"figures/net_benefit.pdf",bbox_inches="tight")
    plt.close(fig)

    n=int(operations.n.sum()); tested=int(operations.tested.sum())
    changed=int(operations.different_from_universal.sum())
    text=["# 基因检测在哪些患者身上可能值得做？","",
          "本文给出直接使用原模型的结果。后续已完成两模型同等校准的比较，并在法国患者中验证了固定的转评规则。[校准后的增益与检测代价](recalibrated/analysis-report.md)","",
          "以是否追加一次多学科风险评估为假设决策。演示阈值为三年死亡风险 20%。第一种策略按年龄、性别和分期判断；第二种用每个人的临床和 50 基因信息判断；第三种只在临床风险 15% 至 25% 时参考基因结果。阈值沿用原稿，窗口在本项探索开始前固定。模型及其原有表现此前已知。","",
          "每 100 人净获益由正确识别和误报的取舍换算而来。20% 阈值下，一个额外正确识别的三年死亡者可抵消四个被误列为高风险的存活者。区间来自每队列 2,000 次患者配对重抽。该指标没有估计延长的生存时间、避免的死亡或节约的金额。","",
          "| 人群 | 只测临界风险人群的人数 | 普测相对仅临床，净获益差/100（95% 区间） | 只测临界人群相对仅临床 | 普测相对无人追加评估 |",
          "| --- | ---: | ---: | ---: | ---: |"]
    for co,label in zip(COHORTS,ZH):
        row=operations.loc[co]
        text.append(f"| {label} | {int(row.tested)}/{int(row.n)} | {interval(fixed.loc[(co,'ridge','clinical')])} | "
                    f"{interval(targeted.loc[(co,'selective','clinical')])} | {interval(fixed.loc[(co,'ridge','none')])} |")
    text += ["",f"临界窗口内需检测 {tested}/{n} 人；比普测少 {n-tested} 次检测。两种策略在 {n-changed}/{n} 人身上给出相同的转评决定。以此推断的是检测量与分类变化。窗口抽样规则还需在独立患者上评价，尤其要计入检测费用及漏转评的代价。","",
          "日本队列提醒我们校准的重要性。其实际三年死亡率约 8%，临床及基因模型给出的队列平均风险均约 26%。按照 20% 阈值，加入基因改善了与临床模型的比较，但这两种做法的净获益均低于无人追加这项评估。加拿大的配对区间较宽。美国和瑞典的点估计支持在接近阈值时进一步研究分子检测。","",
          "## 如何取得更强的证据","",
          "先明确追加评估会改变什么，以及可以接受多少误报和检测负担。锁定一个临床基准、一个分子检测、一个阈值和一个适用人群。在单独的历史数据上校准风险并固定单患者表达参考后，再到全新队列比较选择性检测、普测、仅临床、全部转评和无人转评。需要直接记录复查负担、成本和后续处理，检验漏转评是否超过事先认可的界值。","",
          "若最终目的是延长生存，可用含随机治疗分配的试验探索不同分子分数下的绝对治疗效应。要评估采用该规则能否改善患者结局，需要比较采用检测规则与常规管理的临床结局。三年全因死亡风险本身不能估计化疗获益。","",
          "[决策曲线图](figures/net_benefit.pdf) · [20% 配对区间与默认策略](results/decision_20.csv) · [临界窗口的完整结果](results/targeted_net_benefit.csv) · [转评变化与删失人数](results/decision_reclassification.csv) · [分析计划](plan.md) · [统计说明和复现命令](stats-appendix.md) · [公开随机试验数据核查](trial_feasibility.md)"]
    (HERE/"analysis-report.md").write_text("\n".join(text)+"\n",encoding="utf-8")
    (HERE/"figure-catalog.md").write_text(
        "# 决策曲线与阈值比较\n\n[净获益图](figures/net_benefit.pdf)\n\n"
        "A 图展示普测减仅临床的净获益覆盖原稿 5%–50% 阈值的变化。20% 用竖线标记。B 图比较在 20% 阈值下两种检测策略相对仅临床的配对净获益差与 95% 区间。"
        "瑞典是单列的扩展队列。每 100 人净获益是错误分类权衡后的单位。为判断是否值得实施，还要比较固定阈值下全部转评和无人转评两种默认策略。\n\n"
        "[A 图数据](results/decision_curves.csv) · [B 图普测数据](results/decision_20.csv) · [B 图选择性检测数据](results/targeted_net_benefit.csv)\n",encoding="utf-8")


if __name__=="__main__":
    main()
