"""Plot measured validation scores against the registered promotion threshold."""

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'reports'/'astra-mechanism-series'


def main():
    protocol=json.loads((REPORT/'protocol.json').read_text())
    series=json.loads((REPORT/'trajectory.json').read_text())
    families={f.name for f in font_manager.fontManager.ttflist}
    font=next((x for x in ('Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','SimHei') if x in families),None)
    if font:
        plt.rcParams['font.family']=font
    plt.rcParams.update({'font.size':10, 'axes.unicode_minus':False, 'axes.spines.top':False,'axes.spines.right':False})
    labels=['起点\n位点与检索','第 1 轮\n配方活化机理','第 2 轮\n位点电子结构','第 3 轮\n底物与机理适配'] if font else ['Start\nSite + retrieval','Round 1\nRecipe activation','Round 2\nSite electronics','Round 3\nPair compatibility']
    cstart=protocol['starting_score']
    rounds=series['rounds']
    raw=[cstart]+[r['validation']['score'] for r in rounds]
    incumbent=[cstart]
    for r in rounds:
        incumbent.append(r['validation']['score'] if r['promoted'] else incumbent[-1])
    x=range(len(raw))
    fig,ax=plt.subplots(figsize=(8.1,4.2))
    fig.subplots_adjust(left=.12,right=.96,top=.79,bottom=.23)
    fig.text(.12,.94,'酰胺偶联 Skill 的三轮验证结果' if font else 'Three rounds of amide-coupling skill validation',fontsize=16,weight='bold',color='#152d33')
    ax.grid(axis='y',color='#e3e8ea',linewidth=.8)
    threshold=[v+protocol['promotion_gain_points'] for v in incumbent]
    ax.step(x,threshold,where='post',color='#8e6641',linestyle=(0,(2,3)),linewidth=1.5,zorder=2)
    ax.step(x,incumbent,where='post',color='#426672',linestyle='--',linewidth=1.3,zorder=2)
    ax.plot(x,raw,color='#126d70',linewidth=2.3,marker='o',markersize=7,markeredgecolor='white',zorder=3)
    for i,value in enumerate(raw):
        offset=(-3,-19) if i in (0,2) else (0,10 if i==1 else -19)
        ax.annotate(f'{value:.2f}',(i,value),xytext=offset,textcoords='offset points',ha='center',fontsize=11,weight='bold')
    ax.set(xlim=(-.18,len(raw)-.82),ylim=(56.5,62.45),xticks=list(x),xticklabels=labels[:len(raw)],yticks=[57,58,59,60,61,62],
           ylabel='验证集总分（满分 100）' if font else 'Validation score (out of 100)')
    ax.tick_params(length=0,pad=7)
    for s in ('left','bottom'): ax.spines[s].set_color('#bbc7ca')
    names=['本轮候选','保留版本','晋级线（+0.50 分）'] if font else ['Candidate','Retained','Promotion (+0.50)']
    handles=[Line2D([],[],color='#126d70',lw=2,marker='o'),Line2D([],[],color='#426672',ls='--'),Line2D([],[],color='#8e6641',ls=':')]
    fig.legend(handles,names,loc='lower left',bbox_to_anchor=(.105,.785),ncol=3,frameon=False,columnspacing=2)
    fig.text(.12,.035,'固定验证集涵盖 17 对底物和 1,278 个条件记录。' if font else 'Fixed validation set: 17 substrate pairs and 1,278 condition records.',fontsize=9,color='#475c62')
    fig.savefig(ROOT/'figures'/'astra-mechanism-trajectory.png',dpi=180,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
