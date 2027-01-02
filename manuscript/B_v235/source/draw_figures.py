from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
root=Path(__file__).resolve().parents[1]
data=list(csv.DictReader(open(root/'figure_data.csv')))
out=root/'figures'; out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8.4,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#969da2','xtick.color':'#49545b','ytick.color':'#27343b','text.color':'#26343a','axes.titlecolor':'#26343a','axes.labelcolor':'#26343a'})
TEAL='#087e87'; ORANGE='#c56a2a'; PURPLE='#675995'; GRAY='#828a91'; BLUE='#396e9c'; LIGHT='#dce9ec'; DARK='#26343a'
def rows(fig,panel,kind=None):
    return [x for x in data if int(x['figure'])==fig and x['panel']==panel and (kind is None or x['kind']==kind)]
def forest(ax, d, title, colors, xlim=None, xlabel='Standardized coefficient', labels=None, genus=False):
    yy=np.arange(len(d))[::-1];ax.axvline(0,color='#59676f',lw=.9,ls='--',zorder=1)
    for i,(r,y) in enumerate(zip(d,yy)):
        v,lo,hi=(float(r[k]) for k in ('estimate','lower','upper'))
        c=colors[i%len(colors)]
        if genus:
            gl,gh=float(r['genus_lower']),float(r['genus_upper'])
            ax.errorbar(v,y-.15,xerr=[[v-gl],[gh-v]],fmt='|',color=c,alpha=.65,capsize=2,markersize=4,lw=.8,zorder=2)
        ax.errorbar(v,y+(.10 if genus else 0),xerr=[[v-lo],[hi-v]],fmt='o',color=c,capsize=3,markersize=5,lw=1.6,zorder=3)
    ax.set_yticks(yy, labels or [r['label'] for r in d]);ax.tick_params(axis='y',length=0)
    ax.set_ylim(-.57,len(d)-.43)
    if xlim: ax.set_xlim(xlim)
    ax.xaxis.set_major_locator(MaxNLocator(5)); ax.grid(axis='x',alpha=.12,color=GRAY);ax.set_axisbelow(True);ax.set_title(title,loc='left',fontweight='bold',pad=10); ax.set_xlabel(xlabel,labelpad=5)
def save(fig,no):
    fig.savefig(out/f'Fig{no}.pdf',bbox_inches='tight',pad_inches=.10)
    fig.savefig(out/f'Fig{no}.svg',bbox_inches='tight',pad_inches=.10)
    fig.savefig(out/f'Fig{no}.png',dpi=360,bbox_inches='tight',pad_inches=.10)
    plt.close(fig)
def subnote(fig,txt): fig.text(.02,.018,txt,ha='left',va='bottom',fontsize=7.3,color='#49545b')
def panel(ax,title):
    ax.set_title(title,loc='left',fontweight='bold',pad=10)
# Fig 1: four dimensions of landscape geography from the same fit
f,axs=plt.subplots(2,2,figsize=(7.5,5.6))
f.subplots_adjust(left=.24,right=.98,bottom=.14,top=.93,wspace=.65,hspace=.82)
for ax,p,t in zip(axs.flat,'ABCD',['a  Topographic fragmentation','b  Climatic heterogeneity','c  External isolation','d  Nearest-island separation']):
    forest(ax,rows(1,p),t,[TEAL,ORANGE,PURPLE],(-.65,1.03),labels=['Strict endemic count','Climate disparity','Endemic − climate'])
subnote(f,'Same measured species and model: 388 genus–island groups, 22 oceanic islands, 8 archipelagos (v211).\nPoints and horizontal lines show estimates and 95% archipelago-clustered intervals.')
save(f,1)
# Fig 2 opportunity and insurance, and direct matched outcomes
f,axs=plt.subplots(3,2,figsize=(8.4,7.6))
f.subplots_adjust(left=.23,right=.98,bottom=.12,top=.94,wspace=.74,hspace=.83)
forest(axs[0,0],rows(2,'A'),'a  Guild diversity and insurance',[TEAL,ORANGE,GRAY],(-1.02,1.02),labels=['Same-guild backup','Worst-guild retention','Half-identity retention'])
forest(axs[0,1],rows(2,'B'),'b  Guild concentration',[TEAL,ORANGE,PURPLE],(-.22,.50),labels=['Endemic count','Climate disparity','Endemic − climate'])
forest(axs[1,0],rows(2,'C'),'c  Bee size and endemic richness',[ORANGE,TEAL],(-.13,.18),labels=['Size diversity (ITD)','Size backup'])
forest(axs[1,1],rows(2,'D'),'d  Origin-specific composition',[TEAL,GRAY,PURPLE],(-.7,1.08),labels=['Endemic count','Nonendemic count','Endemic − nonendemic'])
forest(axs[2,0],rows(2,'E'),'e  FD: within island',[TEAL,ORANGE,GRAY,PURPLE],(-1.45,.9),labels=['Both strict endemic','Guild separation','Color / symmetry','Geography − guild'])
forest(axs[2,1],rows(2,'F'),'f  FD: between islands',[TEAL,ORANGE,GRAY,PURPLE],(-1.45,.9),labels=['Disjoint ranges','Guild separation','Color / symmetry','Geography − guild'])
subnote(f,'a: 33 islands (v185); b: 29 strict-support islands (v191); c: 23 islands (v195); d: 29 all-origin islands (v207).\ne,f: v216 all-origins; 150 within and 127 between units. Geographic indicators differ; not a scale interaction.')
save(f,2)
# Fig 3 observed vs expected and turnover; explicit panels
f=plt.figure(figsize=(7.5,5.5));gs=f.add_gridspec(2,2,left=.14,right=.98,bottom=.15,top=.92,wspace=.50,hspace=.60)
a=f.add_subplot(gs[0,0]);d=rows(3,'A','raw excess');forest(a,d,'a  Guild disparity vs opportunity',[TEAL,TEAL,GRAY],(-.2,.065),'Observed − expected (Hellinger²)',labels=['Pooled','Same study','Shared identities fixed'])
b=f.add_subplot(gs[0,1]); panel(b,'b  Named vs guild turnover');groups=[('Within island',.676,.282,.394,'29 pairs; 7 arch.'),('Between islands',.884,.366,.518,'78 pairs; 4 arch.')]
y=np.arange(2)[::-1]
for (lab,named,guild,repl,s),yy in zip(groups,y):
    b.barh(yy,guild,color=ORANGE,height=.36)
    b.barh(yy,repl,left=guild,color=TEAL,height=.36)
    b.text(guild/2,yy,f'{guild:.3f}',ha='center',va='center',color='white',fontsize=8)
    b.text(guild+repl/2,yy,f'{repl:.3f}',ha='center',va='center',color='white',fontsize=8)
    b.text(named+.015,yy,f'{named:.3f}',va='center',fontsize=8)
b.set_yticks(y,[x[0] for x in groups]);b.tick_params(axis='y',length=0);b.set_ylim(-.55,1.5);b.set_xlim(0,1.08);b.set_xlabel('Mean total variation');b.legend(['Guild turnover','Within-guild mass'],loc='upper center',bbox_to_anchor=(.5,-.29),fontsize=7.2,frameon=False,ncol=2,columnspacing=1,handlelength=1.2)
c=f.add_subplot(gs[1,:]); f.subplots_adjust();forest(c,rows(3,'C'),'c  Same-guild backup above degree-fixed expectation',[TEAL,BLUE,BLUE],(-.02,.11),'Observed − expected backup (probability)',labels=['Oceanic, within island','All origins, within island','All origins, between islands'])
subnote(f,'a: v224, within-island equal-archipelago means; b: v226, oceanic pair sets differ (descriptive, not a scale test);\nc: v226, 95% archipelago intervals. Backup and replacement-compatible mass are distinct quantities.')
save(f,3)
# Fig 4 trait hierarchy
f=plt.figure(figsize=(7.35,5.7));gs=f.add_gridspec(2,2,left=.25,right=.98,bottom=.15,top=.93,hspace=.67,wspace=.50,height_ratios=[1.2,1])
a=f.add_subplot(gs[0,:]);forest(a,rows(4,'A'),'a  Geographic exclusivity and directly measured visitor morphology',[GRAY,TEAL,PURPLE,BLUE],(-.65,.43),'Standardized association with separate single-island endemism',labels=['Guild turnover','Within-guild size disparity','Identity-fixed trait null excess','Guild − trait disparity'],genus=True)
b=f.add_subplot(gs[1,0]);panel(b,'b  Brood-pollination module');vs=[.462,.060];ys=[1,0];b.barh(ys,vs,color=[TEAL,GRAY],height=.42)
for y,v in zip(ys,vs):b.text(v+.013,y,f'{v:.3f}',va='center',fontsize=9)
b.set_yticks(ys,['Observed','Null mean']);b.set_xlim(0,.56);b.set_xlabel('Host × moth mutual information');b.tick_params(axis='y',length=0);b.set_ylim(-.65,1.65);b.text(.025,-.49,'p = 0.0001',fontsize=8,ha='left')
c=f.add_subplot(gs[1,1]);panel(c,'c  Floral difference, shared visitors')
for y,v,txt in [(1,57/66,'57/66'),(0,40/60,'40/60')]:
    c.barh(y,v,color=BLUE,height=.42);c.text(v+.025,y,txt,va='center',fontsize=8)
c.set_yticks([1,0],['Within island','Between islands']);c.tick_params(axis='y',length=0);c.set_xlim(0,1.12);c.set_ylim(-.65,1.65);c.set_xlabel('Fraction sharing ≥1 named visitor')
subnote(f,'a: v230, all origins, 105 units / 8 archipelagos, 95% intervals: archipelago (thick), genus (thin). b: v228.1, Society Islands (3 islands),\n9,999 fixed-marginal random tables; one coarse moth guild. c: v225, descriptive pairs differing in color/symmetry.')
save(f,4)
# Fig 5 assurance and spatial scale, separate estimands
f=plt.figure(figsize=(7.3,5.3));gs=f.add_gridspec(2,1,left=.35,right=.98,bottom=.16,top=.92,hspace=.66)
a=f.add_subplot(gs[0]);forest(a,rows(5,'A'),'a  Autonomous fertility × terrain fragmentation',[TEAL,TEAL,BLUE,BLUE],(-.27,1.02),'Paired interaction: endemic count − climate disparity',labels=['Moderate coverage (31 islands)','Strict coverage (24 islands)','Moderate common FD (23)','Strict common FD (18)'])
b=f.add_subplot(gs[1]);forest(b,rows(5,'B'),'b  Autonomous fertility × backup × between-island status',[PURPLE,PURPLE,BLUE,BLUE,GRAY],(-.27,1.02),'Three-way coefficient for replacement-compatible mass',labels=['Common archipelagos','Common archipelago × genus','Single AF source','Seed endpoint','Fruit endpoint'])
subnote(f,'a: v205, standardized paired response difference; trimmed common-FD models are reduced. b: v227,\nall origins, main 107 units / 8 archipelagos. Contextual AF and backup exclude focal genera; intervals 95%.')
save(f,5)
# supplementary paired contrast for climate and guild share
f,axs=plt.subplots(1,2,figsize=(7.2,2.8));f.subplots_adjust(left=.21,right=.98,top=.86,bottom=.28,wspace=.6)
forest(axs[0],rows(6,'A'),'a  Climate vs visitor-guild disparity',[ORANGE,ORANGE],(-.1,.75),'Climate − guild slope',labels=['Within island','Between islands'])
axs[1].axis('off');axs[1].text(.02,.85,'Scale and resolution',transform=axs[1].transAxes,fontweight='bold',fontsize=11);axs[1].text(.02,.68,'Pooled oceanic pairs, centered by\narchipelago (v228). Within island:\n34 units, 6 archipelagos; between\nislands of the same archipelago:\n58 units, 4 archipelagos.\n\nNot a direct within-vs-between\narchipelago interaction test.',va='top',transform=axs[1].transAxes,fontsize=8.5)
f.savefig(out/'FigS1.pdf',bbox_inches='tight',pad_inches=.1);f.savefig(out/'FigS1.png',dpi=360,bbox_inches='tight',pad_inches=.1);f.savefig(out/'FigS1.svg',bbox_inches='tight',pad_inches=.1);plt.close(f)
