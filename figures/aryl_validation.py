"""Plot the final aryl-amine best-of-three comparison from the sealed study."""

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager


ROOT = Path(__file__).resolve().parents[1]


def main():
    data = json.loads((ROOT / 'reports/amide-aryl-validation/scores.json').read_text())['results']
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ('Noto Sans CJK SC', 'Noto Sans CJK JP', 'Microsoft YaHei', 'SimHei') if f in fonts), None)
    plt.rcParams.update({'font.family': font or 'DejaVu Sans', 'font.size': 10, 'axes.unicode_minus': False})
    rows = [('fresh/astra', 'aryl', '新核验组', 'New evaluation'), ('validation/astra', 'aryl', '原验证集', 'Validation'),
            ('test/astra', 'aryl', '原测试集', 'Original test'), ('test/astra', 'aryl_without_discovery', '原测试集剔除该芳胺后', 'Test without discovery amine'),
            ('cross/astra-start', 'aryl', '补充跨组配对', 'Crossed pairs')]
    fig, ax = plt.subplots(figsize=(7.3, 2.85), layout='constrained')
    ax.axvline(0, color='#7b8990', linestyle='--', linewidth=1)
    positions = [4.35, 3, 2, 1, 0]
    labels = []
    for (tag, subset, zh, en), pos in zip(rows, positions):
        r = data[tag][subset]
        m = r['methods']['aryl_history']
        lo, hi = m['ci95_pp']
        gain = m['gain_pp']
        color = '#096c70' if tag == 'fresh/astra' else '#526574'
        ax.errorbar(gain, pos, xerr=[[gain - lo], [hi - gain]], fmt='o', color=color, capsize=3, markersize=6, linewidth=1.7)
        labels.append(f"{zh}（{r['pairs']} 对）" if font else f"{en} (n={r['pairs']})")
        ax.text(5.0, pos, f'{gain:+.2f}', color=color, va='center', fontweight='bold')
    ax.axhline(3.72, color='#d9dfe1', linewidth=0.75)
    ax.set_yticks(positions, labels)
    ax.set_ylim(-0.45, 5.0)
    ax.set_xlim(-4.6, 6)
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.tick_params(axis='y', length=0, pad=7)
    ax.spines[['right', 'top', 'left']].set_visible(False)
    ax.spines['bottom'].set_color('#aeb9bc')
    ax.set_xlabel('三项推荐中最佳产率相对原排序的变化（百分点，配对 95% 区间）' if font else 'Change in best-of-three yield vs. ranking (pp), paired 95% interval')
    fig.savefig(ROOT / 'figures/amide-aryl-validation.png', dpi=175, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
