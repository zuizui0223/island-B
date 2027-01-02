"""Make figure proofs from the aggregate, exact archived estimates (no raw data needed)."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
rows=list(csv.DictReader((P/'figure_data.csv').open()))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.labelsize':11,'savefig.facecolor':'white'})
def color(r):
    label=r['label'].lower()
    if 'minus' in label: return '#4B5563'
    if 'climate' in label:return '#277A9C'
    if 'guild' in label and 'trait' not in label:return '#BB6B35'
    if 'trait' in label or 'flower' in label:return '#8D5488'
    return '#257D65'
def panel(ax, data, title,lim,dual=False):
    ys=list(range(len(data)-1,-1,-1))
    ax.axvline(0,color='#A6ADB3',lw=1)
    for y,r in zip(ys,data):
        v,l,h,gl,gh=map(float,[r['beta'],r['arch_lo'],r['arch_hi'],r['genus_lo'],r['genus_hi']])
        c=color(r)
        if dual:ax.plot([gl,gh],[y-.15,y-.15],color=c,alpha=.48,lw=1.3)
        ax.errorbar(v,y+.04 if dual else y,xerr=[[v-l],[h-v]],fmt='D' if 'minus' in r['label'].lower() else 'o',ms=6.5,color=c,lw=2.1,capsize=3)
    ax.set_yticks(ys,[r['label'] for r in data])
    ax.tick_params(axis='y',length=0,pad=7);ax.set_ylim(-.65,len(data)-.35);ax.set_xlim(*lim)
    a=data[0];ax.set_title(title+f"\n{a['units']} units · {a['archipelagos']} archipelagos",loc='left',fontsize=11.5,fontweight='semibold',pad=11)
    ax.grid(axis='x',color='#E4E8EA',lw=.65);ax.set_axisbelow(True)
    ax.set_xlabel('Standardized coefficient (95% interval)')
def make(fnum,title,sub,lim,dual=False):
    rr=[r for r in rows if int(r['figure'])==fnum]; panels=list(dict.fromkeys(r['panel'] for r in rr))
    fig,axs=plt.subplots((len(panels)+1)//2,2,figsize=(13.6,7.4 if len(panels)>2 else 5.8),squeeze=False)
    for ax,p in zip(axs.flat,panels):
        panel(ax,[r for r in rr if r['panel']==p],p,lim,dual)
    for ax in list(axs.flat)[len(panels):]:ax.set_visible(False)
    fig.suptitle(title,x=.06,y=.985,ha='left',fontsize=17,fontweight='bold')
    fig.text(.06,.925 if len(panels)>2 else .875,sub,ha='left',fontsize=10.5,color='#525D64')
    fig.subplots_adjust(left=.205,right=.985,top=.81 if len(panels)>2 else .70,bottom=.13 if len(panels)>2 else .19,wspace=.85,hspace=.75)
    fig.savefig(P/f'figure{fnum}.png',dpi=145);plt.close(fig)
make(1,'Geographic endemism and climatic separation','Oceanic-classified islands · identical measured native species within each genus–island unit',(-.8,1.1))
make(2,'Landscape subdivision and interaction opportunity','a–c All documented island origins  |  d Oceanic-only dated plant-pair carrier',(-1.5,1.65))
make(3,'Geographic restriction and measured visitor traits','All documented origins · body + wing · ≤20 Myr, ≥2 visitors/plant  |  thick: archipelago; thin: genus',(-.7,.55),True)
