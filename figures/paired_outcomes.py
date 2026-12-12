"""Compare the archived direct and skill predictions for every test substrate pair."""

import sys
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmark.dataset import load_dataset
from benchmark.scoring import PAIR_SCORE_FIELDS, evaluate, parse_predictions
from data.download import DESTINATION

MODELS = {
    "GPT-6.2 Astra": "gpt-6.2-astra",
    "GPT-6.3 Astra": "gpt-6.3-astra",
    "GLM-5.4": "glm-5.4",
    "DeepSeek V4.1 Flash": "deepseek-flash",
    "豆包 Seed 2.1 Pro": "doubao-seed-2.1-pro",
}
METRICS = {
    "mae_pp": "（a）各配方产率预测的平均绝对误差",
    "top3_regret_pp": "（b）三项推荐中最佳产率与最优产率的差距",
}
COLORS = {"减小": "#087875", "持平": "#d3dade", "增大": "#b86731"}


def pair_scores(archive, path, cases):
    predictions, invalid, _ = parse_predictions(archive.read(path), cases)
    if invalid or len(predictions) != len(cases):
        raise ValueError(f"Incomplete archived predictions in {path}")
    rows = evaluate(cases, predictions).pair_rows
    return {row[0]: dict(zip(PAIR_SCORE_FIELDS, row, strict=True)) for row in rows}


def paired_results(cases):
    reports = ROOT / "reports"
    results = {}
    for label, model in MODELS.items():
        if model == "gpt-6.2-astra":
            path, folder, method = "amide-process-stereo/standard/predictions.zip", "test", "role"
        elif model == "gpt-6.3-astra":
            path, folder, method = "astra-63/predictions.zip", "test", "role"
        else:
            path, folder, method = "amide-domestic-models/submissions.zip", f"test/{model}/site", "site_fusion"
        with ZipFile(reports / path) as archive:
            direct = pair_scores(archive, f"{folder}/direct.csv", cases)
            skill = pair_scores(archive, f"{folder}/{method}.csv", cases)
            results[label] = (direct, skill)
    return results


def change(before, after):
    if after == before:
        return "持平"
    return "减小" if after < before else "增大"


def main():
    cases = load_dataset(DESTINATION).splits["test"]
    pairs = sorted({c.pair_id for c in cases})
    results = paired_results(cases)
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    families = ("Noto Sans CJK SC", "Noto Sans CJK JP", "Microsoft YaHei", "SimHei")
    font = next((f for f in families if f in fonts), None)
    if font is None:
        raise RuntimeError("绘制中文图例需要 Noto Sans CJK、微软雅黑或黑体。")
    plt.rcParams.update({"font.family": font, "font.size": 10, "text.color": "#19262f"})
    fig, axes = plt.subplots(2, 1, figsize=(8.1, 3.43))
    fig.subplots_adjust(left=.215, right=.998, bottom=.02, top=.99, hspace=.13)
    for ax, (metric, heading) in zip(axes, METRICS.items(), strict=True):
        ax.set_axis_off()
        ax.set_xlim(0, len(pairs) + 13)
        ax.set_ylim(-.55, len(results) + .85)
        header = len(results) + .23
        ax.text(-12.7, header, heading, weight="bold", va="center", fontsize=11)
        for i, (category, color) in enumerate(COLORS.items()):
            x = len(pairs) + 2.7 + 4 * i
            ax.scatter(x - 1.5, header, marker="s", s=36, c=color)
            ax.text(x + .35, header, category, ha="center", va="center", fontsize=9)
        for y, (model, (direct, skill)) in enumerate(reversed(results.items())):
            changes = [change(direct[p][metric], skill[p][metric]) for p in pairs]
            ax.text(-.9, y, model, ha="right", va="center")
            for x, category in enumerate(changes):
                ax.add_patch(Rectangle((x + .05, y - .38), .90, .76,
                                       facecolor=COLORS[category], linewidth=0))
            for i, category in enumerate(COLORS):
                ax.text(len(pairs) + 2.7 + 4 * i, y, str(changes.count(category)),
                        ha="center", va="center")
        # Mark the worked example in both panels without changing the test-set order.
        ax.add_patch(Rectangle((pairs.index("p0039") - .08, -.46), 1.16, len(results) - .08,
                               fill=False, linewidth=1, edgecolor="#162026"))
    fig.savefig(ROOT / "figures/amide-paired-outcomes.png", dpi=320, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
