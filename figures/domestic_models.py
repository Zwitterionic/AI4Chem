"""Plot paired test-set results for the December 8 partner-model report."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "reports/amide-domestic-models"
MODELS = (("glm-5.4", "GLM-5.4"), ("deepseek-flash", "DeepSeek V4.1 Flash"),
          ("doubao-seed-2.1-pro", "Doubao Seed 2.1 Pro"), ("gpt-6.2-astra", "GPT-6.2 Astra"))


def plot(source, output):
    with (source / "scores.csv").open() as f:
        scores = {(r["run"], r["mode"]): float(r["score"]) for r in csv.DictReader(f)}
    with (source / "comparisons.csv").open() as f:
        contrasts = {(r["run"], r["reference_mode"]): r for r in csv.DictReader(f)
                     if r["split"] == "test" and r["mode"] == "site_fusion" and r["run"] == r["reference_run"]}
    families = {f.name for f in font_manager.fontManager.ttflist}
    font = next((n for n in ("Noto Sans CJK SC", "Noto Sans CJK JP", "Microsoft YaHei", "SimHei") if n in families), None)

    def label(zh, en):
        return zh if font else en
    plt.rcParams.update({"font.family": font or "DejaVu Sans",
                         "font.size": 10, "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#b9c8c8", "xtick.color": "#38505a", "ytick.color": "#213b45"})
    fig, (ax, dx) = plt.subplots(1, 2, figsize=(10.2, 4.05), gridspec_kw={"width_ratios": [1.8, 1]})
    fig.subplots_adjust(left=.16, right=.965, bottom=.23, top=.76, wspace=.3)
    color, gray = "#087b78", "#546876"
    fig.suptitle(label("接入酰胺偶联 Skill 后的测试集成绩", "Test results with the amide-coupling skill"),
                 x=.035, ha="left", y=.98, fontsize=17, fontweight="bold")
    ax.set_title(label("直接推理与位点融合", "Direct vs site fusion"), loc="left", fontweight="bold")
    dx.set_title(label("融合减去仅用位点的分差", "Fusion minus site-only score"),
                 loc="left", fontweight="bold")
    for index, (slug, name) in enumerate(MODELS):
        y = 3 - index
        rid = f"test/{slug}/" + ("dec07" if slug.startswith("gpt-") else "site")
        fusion = scores[rid, "site_fusion"]
        # Cached DeepSeek base predictions appear once in the score table. Use the within-run contrast.
        direct = (fusion - float(contrasts[rid, "direct"]["score_delta"])
                  if (rid, "direct") in contrasts else scores[rid, "direct"])
        ax.plot((direct, fusion), (y, y), color="#a4c7c4", lw=2.4, solid_capstyle="round", zorder=1)
        ax.scatter(direct, y, s=40, color=gray, zorder=2)
        ax.scatter(fusion, y, s=45, color=color, zorder=2)
        ax.annotate(f"{direct:.2f}", (direct, y), xytext=(-6, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=9, color=gray)
        ax.annotate(f"{fusion:.2f}", (fusion, y), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=9, color=color)
        if (rid, "site_profile") in contrasts:
            r = contrasts[rid, "site_profile"]
            lo, val, hi = (float(r[k]) for k in ("delta_ci_low", "score_delta", "delta_ci_high"))
            dx.errorbar(val, y, xerr=[[val-lo], [hi-val]], fmt="o", capsize=4, color=color,
                        ecolor="#74a8a4", elinewidth=2.2)
            dx.annotate(f"{val:+.2f}", (val, y), xytext=(0, 8), textcoords="offset points",
                        ha="center", va="bottom", color="#255855", fontsize=9)
    ax.axvline(50, ls="--", lw=.9, color="#8d9699", zorder=0)
    ax.set(yticks=[3, 2, 1, 0], yticklabels=[name for _, name in MODELS], ylim=(-.48, 3.65),
           xlim=(9, 73), xticks=[10, 20, 30, 40, 50, 60, 70],
           xlabel=label("正式总分（满分 100）", "Benchmark score, out of 100"))
    dx.axvline(0, ls="--", color="#788c94", lw=1)
    dx.set(yticks=[], ylim=ax.get_ylim(), xlabel=label("配对分差与 95% 区间", "Paired difference and 95% interval"))
    dx.spines["left"].set_visible(False)
    for axis in (ax, dx):
        axis.tick_params(axis="y", length=0)
        axis.grid(axis="x", color="#e7edef", linestyle=":", alpha=.8)
        axis.set_axisbelow(True)
    ax.legend(handles=[Line2D([], [], marker="o", color=gray, linestyle="", label=label("直接推理", "Direct")),
                       Line2D([], [], marker="o", color=color, linestyle="", label=label("位点融合", "Site fusion"))],
              loc="lower left", bbox_to_anchor=(-.04, -.47), ncol=2, frameon=False)
    fig.text(.59, .023, label("39 对底物，3,033 个候选条件", "39 substrate pairs, 3,033 candidate conditions"),
             fontsize=9, color=gray)
    output.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(output, dpi=190, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=REPORT)
    parser.add_argument("--output", type=Path, default=ROOT / "figures/amide-domestic-models.png")
    args = parser.parse_args()
    plot(args.source, args.output)
