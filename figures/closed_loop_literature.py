"""Plot paired yield gains and two-way cluster intervals at the registered budget."""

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


ROOT = Path(__file__).resolve().parents[1]
COHORTS = ("validation", "test", "cross")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "reports/amide-closed-loop/literature/results.zip")
    parser.add_argument("--output", type=Path, default=ROOT / "figures/amide-closed-loop-literature.png")
    args = parser.parse_args()
    with ZipFile(args.archive) as bundle:
        budget = json.loads(bundle.read("protocol.json"))["primary_budget"]
        rows = {}
        for cohort in COHORTS:
            table = csv.DictReader(io.StringIO(bundle.read(f"{cohort}/comparisons.csv").decode()))
            rows[cohort] = {(r["strategy"], r["comparator"]): r for r in table if int(r["budget"]) == budget}

    available = {f.name for f in font_manager.fontManager.ttflist}
    family = next((f for f in ("Noto Sans CJK SC", "Noto Sans CJK JP", "Microsoft YaHei", "SimHei")
                   if f in available), None)
    if family:
        plt.rcParams["font.family"] = family
    plt.rcParams.update({"font.size": 11, "axes.unicode_minus": False})
    fig, ax = plt.subplots(figsize=(9.4, 4.9))
    fig.subplots_adjust(left=0.205, right=0.97, top=0.73, bottom=0.25)
    title = (f"每对底物试 {budget} 个条件，哪种选法找到的产率更高？" if family else
             f"Yield gains after {budget} condition choices per substrate pair")
    fig.text(0.045, 0.91, title, fontsize=20, fontweight="bold", color="#163640")
    cohorts = ("验证组", "原测试组", "交叉配对组") if family else ("Validation", "Original test", "Cross-pairs")
    labels = ("冻结排名 相对 随机选择", "期望改进 相对 冻结排名") if family else (
        "Frozen ranking vs random", "Expected improvement vs frozen ranking")
    for (method, ref), label, color, marker, offset in zip(
            (("fixed", "random"), ("gp_ei", "fixed")), labels, ("#216470", "#a24322"), ("o", "D"), (0.16, -0.16)):
        for i, cohort in enumerate(COHORTS):
            row = rows[cohort][method, ref]
            center, low, high = (float(row[k]) for k in ("delta_pp", "low95_pp", "high95_pp"))
            y = 2 - i + offset
            ax.errorbar(center, y, xerr=[[center-low], [high-center]], fmt=marker, ms=6, capsize=4,
                        color=color, lw=1.8, label=label if i == 0 else None)
            ax.annotate(f"{center:+.2f}", (high, y), (6, 0), textcoords="offset points", va="center",
                        color=color, fontsize=10, fontweight="bold")
    ax.set_yticks([2, 1, 0], [f"{label}  (n={rows[c]['gp_ei','fixed']['pairs']})"
                               for c, label in zip(COHORTS, cohorts)])
    ax.set_ylim(-0.55, 2.55)
    ax.set_xlim(-10, 34)
    ax.set_xticks(range(-10, 31, 5))
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#e2e7e8", linewidth=0.8)
    ax.axvline(0, color="#465c63", lw=1.2)
    ax.tick_params(axis="both", length=0, pad=8, colors="#34474e")
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#aab8bc")
    ax.set_xlabel("每对底物最高实测产率的平均差（百分点）" if family else
                  "Mean paired difference in best observed yield (percentage points)", labelpad=12)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.02), ncol=2, frameon=False, borderaxespad=0)
    note = ("横线为按胺与羧酸分别重抽样的 95% 配对区间。右侧数字为平均差，超过零表示前一种策略取得更高产率。"
            if family else "Bars show paired 95% intervals from resampling amines and acids. Positive values favor the first policy.")
    fig.text(0.045, 0.06, note, color="#4c6168", fontsize=9)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
