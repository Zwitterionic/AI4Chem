"""Plot the achieved yield and the paired feedback difference from a replay archive."""

import argparse
import csv
import io
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "reports/amide-closed-loop/validation.zip")
    parser.add_argument("--output", type=Path, default=ROOT / "figures/amide-closed-loop-validation.png")
    args = parser.parse_args()
    with ZipFile(args.archive) as bundle:
        rows = list(csv.DictReader(io.StringIO(bundle.read("curve.csv").decode())))
        seed_count = len(json.loads(bundle.read("run.json"))["random_seeds"])
    series = {method: {int(r["budget"]): float(r["mean_best_yield_pct"]) for r in rows
                       if r["strategy"] == method and r["mean_best_yield_pct"]}
              for method in ("fixed", "feedback", "random")}
    budgets = sorted(series["fixed"])
    pairs = int(next(r["eligible_pairs"] for r in rows if r["strategy"] == "fixed" and r["budget"] == "1"))
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Noto Sans CJK SC", "Noto Sans CJK JP", "Microsoft YaHei", "SimHei")
                 if f in available), None)
    if font:
        plt.rcParams["font.family"] = font
    plt.rcParams.update({"font.size": 10, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False})
    title = "有限实验预算下的酰胺偶联条件选择" if font else "Amide condition selection under an experiment budget"
    names = (["冻结排名", "反馈重排", "随机选择"] if font else
             ["Frozen ranking", "Feedback reranking", "Random selection"])
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 5.8), sharex=True,
                                      gridspec_kw={"height_ratios": [2.4, 1]})
    fig.subplots_adjust(left=0.15, right=0.95, top=0.82, bottom=0.16, hspace=0.25)
    fig.text(0.15, 0.94, title, fontsize=16, fontweight="bold", color="#173348")
    for method, name, color, marker, style in zip(series, names, ("#255778", "#ab4e22", "#63716f"),
                                                  ("o", "D", "s"), ("-", "--", ":")):
        top.plot(budgets, [series[method][k] for k in budgets], label=name, color=color,
                 linestyle=style, marker=marker, markersize=5 if method == "feedback" else 7,
                 markerfacecolor="white" if method == "fixed" else color, linewidth=2)
    top.set_ylabel("平均最高实测产率（%）" if font else "Mean best yield (%)")
    top.legend(loc="lower left", bbox_to_anchor=(-0.015, 1.01), ncol=3, frameon=False, borderaxespad=0)
    delta = [series["feedback"][k] - series["fixed"][k] for k in budgets]
    bottom.axhline(0, color="#424b52", linewidth=0.9)
    bottom.plot(budgets, delta, marker="D", color="#ab4e22")
    bottom.margins(y=0.28)
    bottom.yaxis.set_major_locator(MaxNLocator(nbins=4))
    bottom.set_ylabel("反馈减冻结\n（百分点）" if font else "Feedback minus fixed\n(percentage points)", labelpad=13)
    bottom.set_xlabel("每对底物已试的条件数" if font else "Conditions tried per substrate pair")
    bottom.set_xticks(budgets)
    for ax in (top, bottom):
        ax.grid(axis="y", color="#dce3e4", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, color="#99a7ab")
        ax.spines["left"].set_color("#acb8bc")
        ax.spines["bottom"].set_color("#acb8bc")
    caption = (f"验证集按底物对等权汇总。首步覆盖 {pairs} 对，随机策略为 {seed_count} 个种子的均值。"
               if font else f"Pairs weighted equally. {pairs} pairs at step 1. Random averaged over {seed_count} seeds.")
    fig.text(0.15, 0.035, caption, fontsize=9, color="#53646c")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
