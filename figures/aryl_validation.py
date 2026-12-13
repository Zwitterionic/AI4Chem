"""Plot the final aryl-amine best-of-three comparison from the sealed study."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from reports.final.typography import WIDTH_CM, plot_style


def main():
    data = json.loads((ROOT / 'reports/amide-aryl-validation/scores.json').read_text())['results']
    rows = [('fresh/astra', 'aryl', '新核验组'), ('validation/astra', 'aryl', '原验证集'),
            ('test/astra', 'aryl', '原测试集'), ('test/astra', 'aryl_without_discovery', '原测试集剔除该芳胺后'),
            ('cross/astra-start', 'aryl', '补充跨组配对')]
    labels = [f"{zh}（{data[tag][subset]['pairs']} 对）" for tag, subset, zh in rows]
    xlabel = '三项推荐中最佳产率相对原排序的变化（百分点，配对 95% 区间）'
    with TemporaryDirectory() as folder:
        plot_style(Path(folder), ''.join(labels) + xlabel)
        plot(data, rows, labels, xlabel)


def plot(data, rows, labels, xlabel):
    fig, ax = plt.subplots(figsize=(WIDTH_CM / 2.54, 2.46), layout='constrained')
    ax.axvline(0, color='#7b8990', linestyle='--', linewidth=1)
    positions = [4.35, 3, 2, 1, 0]
    for (tag, subset, _), pos in zip(rows, positions):
        r = data[tag][subset]
        m = r['methods']['aryl_history']
        lo, hi = m['ci95_pp']
        gain = m['gain_pp']
        color = '#096c70' if tag == 'fresh/astra' else '#526574'
        ax.errorbar(gain, pos, xerr=[[gain - lo], [hi - gain]], fmt='o', color=color, capsize=3, markersize=6, linewidth=1.7)
        ax.text(5.9, pos, f'{gain:+.2f}', color=color, ha='right', va='center')
    ax.axhline(3.72, color='#d9dfe1', linewidth=0.75)
    ax.set_yticks(positions, labels)
    ax.set_ylim(-0.45, 5.0)
    ax.set_xlim(-4.6, 6.1)
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.tick_params(axis='y', length=0, pad=7)
    ax.spines[['right', 'top', 'left']].set_visible(False)
    ax.spines['bottom'].set_color('#aeb9bc')
    fig.supxlabel(xlabel, fontsize=plt.rcParams["font.size"])
    fig.savefig(ROOT / 'figures/amide-aryl-validation.png', dpi=480, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
