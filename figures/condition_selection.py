"""Plot best-of-three yield gains and their paired 95% intervals."""

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager


ROOT = Path(__file__).resolve().parents[1]


def main():
    results = json.loads((ROOT / 'reports/amide-condition-selection/scores.json').read_text())['results']
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ('Noto Sans CJK SC', 'Noto Sans CJK JP', 'Microsoft YaHei', 'SimHei') if f in available), None)

    def label(chinese, english):
        return chinese if font else english

    plt.rcParams.update({'font.family': font or 'DejaVu Sans', 'font.size': 10, 'axes.unicode_minus': False})
    fig, ax = plt.subplots(figsize=(8.0, 4.5), layout='constrained')
    rows = [('validation/astra', label('Astra　验证 · 17 对', 'Astra  validation · 17')),
            ('test/astra', label('Astra　测试 · 39 对', 'Astra  test · 39')),
            ('cross/astra-start', label('Astra　交叉配对 · 52 对', 'Astra  crossed pairs · 52')),
            ('test/glm-5.4', label('GLM-5.4　测试 · 39 对', 'GLM-5.4  test · 39')),
            ('test/deepseek-flash', label('DeepSeek Flash　测试 · 39 对', 'DeepSeek Flash  test · 39')),
            ('test/doubao-seed-2.1-pro', label('豆包 Seed 2.1 Pro　测试 · 39 对', 'Doubao Seed 2.1 Pro  test · 39'))]
    positions = [6.1, 5.1, 4.1, 2.7, 1.7, 0.7]
    for method, text, color, marker, offset in (
        ('complementary', label('按历史产率互补', 'Joint historical responses'), '#006d71', 'o', 0.13),
        ('paired_third', label('仅替换第三名', 'Paired third-slot replacement'), '#994b20', 'D', -0.13),
    ):
        for i, (tag, _) in enumerate(rows):
            row = results[tag][method]
            gain = row['gain_pp']
            lo, hi = row['ci95_pp']
            ax.errorbar(gain, positions[i] + offset, xerr=[[gain - lo], [hi - gain]], fmt=marker, color=color,
                        capsize=2.7, markersize=5.5, linewidth=1.4, label=text if i == 0 else None, zorder=3)
    ax.axvline(0, color='#66757c', linewidth=1, linestyle='--')
    ax.axhline(3.4, color='#d9dfe1', linewidth=0.75)
    ax.set_yticks(positions, [name for _, name in rows])
    ax.set_ylim(0.1, 7.2)
    ax.tick_params(axis='y', length=0, pad=8)
    ax.spines[['left', 'right', 'top']].set_visible(False)
    ax.spines['bottom'].set_color('#aeb9bc')
    ax.set_xlabel(label('相对原排序的平均最佳产率变化（百分点），配对 95% 区间',
                        'Change in mean best yield vs. ranking (percentage points), paired 95% interval'))
    ax.set_title(label('一次选三个酰胺偶联条件，最佳实测产率改变了多少？', 'Change in best yield with three amide formulations'),
                 loc='left', fontsize=14, fontweight='bold', pad=12)
    ax.legend(loc='upper left', ncols=2, frameon=False, fontsize=9, borderaxespad=0.15)
    fig.savefig(ROOT / 'figures/amide-condition-selection.png', dpi=170, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
