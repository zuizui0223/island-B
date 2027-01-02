from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
root=Path(__file__).resolve().parents[1]
data=list(csv.DictReader(open(root/'figure_data.csv')))
out=root/'figures';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8.2,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#9ba3aa','xtick.color':'#49545b','ytick.color':'#26343a','text.color':'#26343a','axes.titlecolor':'#26343a','axes.labelcolor':'#26343a'})
TEAL='#087e87';ORANGE='#c56a2a';PURPLE='#675995';GRAY='#828a91';BLUE='#396e9c'
def rows(f,p):return [r for r in data if int(r['figure'])==f and r['panel']==p]
def forest(ax,d,title,colors,xlim,xlabel='Standardized coefficient',labels=None,genus=False):
 y=np.arange(len(d))[::-1];ax.axvline(0,color='#59676f',lw=.8,ls='--',zorder=1)
 for i,(r,yy) in enumerate(zip(d,y)):
  v,lo,hi=(float(r[k]) for k in ('estimate','lower','upper'));c=colors[i%len(colors)]
  if genus and r['genus_lower'] and r['genus_upper']:
   gl,gh=float(r['genus_lower']),float(r['genus_upper'])
   ax.errorbar(v,yy-.18,xerr=[[v-gl],[gh-v]],fmt='|',color=c,alpha=.65,capsize=2,markersize=4,lw=.8,zorder=2)
  ax.errorbar(v,yy+(.07 if genus else 0),xerr=[[v-lo],[hi-v]],fmt='o',color=c,capsize=2.5,markersize=4.8,lw=1.4,zorder=3)
 ax.set_yticks(y,labels or [r['label'] for r in d]);ax.tick_params(axis='y',length=0);ax.set_ylim(-.6,len(d)-.4);ax.set_xlim(xlim);ax.xaxis.set_major_locator(MaxNLocator(4));ax.grid(axis='x',alpha=.13);ax.set_axisbelow(True);ax.set_title(title,loc='left',fontweight='bold',pad=8);ax.set_xlabel(xlabel,labelpad=4)
def note(f,t):f.text(.025,.016,t,ha='left',va='bottom',fontsize=7.2,color='#49545b')
def save(f,id):
 for ext,opts in [('pdf',{}),('svg',{}),('png',{'dpi':300})]:
  f.savefig(out/f'Fig{id}.{ext}',bbox_inches='tight',pad_inches=.12,**opts)
 plt.close(f)
def bar(ax,d,title,colors,limits,ylabel,labels=None,pct=False):
 x=np.arange(len(d));v=[float(r['estimate']) for r in d];ax.bar(x,v,color=colors,width=.56)
 ax.set_xticks(x,labels or [r['label'] for r in d]);ax.set_ylim(limits);ax.set_ylabel(ylabel);ax.set_title(title,loc='left',fontweight='bold',pad=8);ax.grid(axis='y',alpha=.16);ax.set_axisbelow(True)
 for xx,vv in zip(x,v):ax.text(xx,vv+(limits[1]-limits[0])*.028,f'{vv*100:.2f}%' if title.startswith('c  Potential') else f'{vv*100:.1f}%' if pct else f'{vv:.3f}',ha='center',va='bottom',fontsize=8.5)
# 1: consistent axes for all geography
f,axs=plt.subplots(2,2,figsize=(7.25,5.2));f.subplots_adjust(left=.23,right=.99,bottom=.15,top=.92,wspace=.70,hspace=.82)
for ax,p,title in zip(axs.flat,'ABCD',['a  Internal subdivision','b  Climatic opportunity','c  Mainland isolation','d  Nearest-island separation']):
 forest(ax,rows(1,p),title,[TEAL,ORANGE,PURPLE],(-.68,1.05),labels=['Endemic count','Climate disparity','Endemic − climate'])
note(f,'Same 388 genus–island groups; 22 oceanic islands, eight archipelagos. Points: estimates; lines: 95% intervals.')
save(f,1)
# 2: concentration vs diversity and pair differentiation
f,axs=plt.subplots(2,2,figsize=(7.45,5.35));f.subplots_adjust(left=.25,right=.99,bottom=.16,top=.92,wspace=.73,hspace=.89)
forest(axs[0,0],rows(2,'A'),'a  Guild concentration',[TEAL,ORANGE,PURPLE],(-.85,.62),labels=['Endemic count','Climate disparity','Endemic − climate'])
forest(axs[0,1],rows(2,'B'),'b  Guild diversity',[TEAL,ORANGE,PURPLE],(-.85,.62),labels=['Endemic count','Climate disparity','Endemic − climate'])
forest(axs[1,0],rows(2,'C'),'c  Diversity: within islands',[TEAL,ORANGE,GRAY,PURPLE],(-1.45,.9),labels=['Both strict endemic','Guild disparity','Flower traits','Geography − guild'])
forest(axs[1,1],rows(2,'D'),'d  Diversity: between islands',[TEAL,ORANGE,GRAY,PURPLE],(-1.45,.9),labels=['Disjoint ranges','Guild disparity','Flower traits','Geography − guild'])
note(f,'a, b: 29 and 24 high-coverage islands, respectively; different carriers. c, d: all origins, 150 and 127 matched congener units.\nGeographic endpoints differ across scales; each direct contrast is fitted within the respective common carrier.')
save(f,2)
# 3: the dual role, breadth vs partition, raw vs conditional insurance, effectiveness
f=plt.figure(figsize=(7.3,6.25));g=f.add_gridspec(2,2,left=.26,right=.99,top=.94,bottom=.13,wspace=.79,hspace=.83,height_ratios=[1,1])
a=f.add_subplot(g[0,0]);forest(a,rows(4,'A'),'a  Expansion vs partition',[TEAL,ORANGE,ORANGE,PURPLE,PURPLE],(-.06,1.11),labels=['Within-plant α','Between-plant β','Excess β','Direct α − β','Congener α − β'])
b=f.add_subplot(g[0,1]);forest(b,rows(4,'B'),'b  Structural insurance',[TEAL,ORANGE,GRAY,TEAL,ORANGE],(-1.05,1.05),labels=['Same-guild backup','Retain: dominant guild loss','Retain: half-identity loss','Backup excess','Retention excess'])
b.axhline(1.5,color=GRAY,lw=.8,ls=':');b.text(.98,.97,'Raw / degree-conditioned',transform=b.transAxes,ha='right',va='top',fontsize=7,color=GRAY)
c=f.add_subplot(g[1,:]);bar(c,rows(4,'C'),'c  Potential retention after losing the most contributing guild',[GRAY,TEAL,ORANGE],(0,.29),'Retained contribution',['Equal categories','Visit rates','Visit rates × measured\neffectiveness'],pct=True)
note(f,'a, b: observed island networks, 33 islands. c: independent global calibration (93 profiles, 81 plants),\nnot a removal experiment. Each weighting defines the removed guild; no compensation assumed.')
save(f,4)
# 4: functional conservation and fine specialization
f=plt.figure(figsize=(7.5,7.15));g=f.add_gridspec(3,2,left=.23,right=.99,top=.94,bottom=.13,wspace=.75,hspace=.87,height_ratios=[1.0,1.05,.85])
a=f.add_subplot(g[0,0]);d=rows(3,'A');forest(a,d,'a  Turnover vs recipient pool',[ORANGE,TEAL],(-.13,.11),'Observed − expected probability',labels=['Between guilds','Within guilds'])
b=f.add_subplot(g[0,1]);bar(b,rows(3,'B'),'b  Plant × geography crossing',[GRAY,TEAL,BLUE],(0,.84),'Different guild probability',labels=['Plant\nonly','Island\nonly','Plant +\nisland'],pct=True)
c=f.add_subplot(g[1,:]);forest(c,rows(3,'C'),'c  Geographically exclusive endemic relatives',[ORANGE,TEAL,TEAL,PURPLE],(-.67,.49),labels=['Broad guild turnover','Within-guild measured trait disparity','Disparity above trait-rank null','Guild − measured trait disparity'],genus=True)
dax=f.add_subplot(g[2,0]);bar(dax,rows(3,'D'),'d  One moth guild: host partition',[TEAL,GRAY],(0,.55),'Mutual information',['Observed','Fixed-marginal\nnull'])
e=f.add_subplot(g[2,1]);bar(e,rows(3,'E'),'e  Different flowers, shared visitors',[TEAL,BLUE],(0,1.02),'Share ≥1 named visitor',['Within\n57 / 66','Between\n40 / 60'],pct=True)
note(f,'a, b: v202 cross-island congener and fully crossed comparisons (distinct supports). c: 105 all-origin units,\neight archipelagos; secondary ticks denote genus intervals. d: three Society islands, fixed margins.\ne: distinct congener incidences differing in flower colour or symmetry; descriptive proportions.')
save(f,3)
# 5: reproductive assurance and axis-dependent response
f,axs=plt.subplots(2,2,figsize=(7.5,5.95));f.subplots_adjust(left=.27,right=.99,top=.92,bottom=.17,wspace=.88,hspace=.87)
forest(axs[0,0],rows(5,'A'),'a  AF × fragmentation',[TEAL,TEAL,BLUE,BLUE],(-.1,1.01),'Endemic − climate',labels=['Moderate','Strict','Moderate, common FD','Strict, common FD'])
forest(axs[0,1],rows(5,'B'),'b  AF × backup × geography',[TEAL,BLUE,BLUE],(-.15,.83),'Within-guild replacement mass',labels=['Common archipelagos','Common arch. × genus','Seed endpoint'])
forest(axs[1,0],rows(5,'C'),'c  AF × backup: flowers',[TEAL,ORANGE,ORANGE],(-.15,.86),'Endemic − floral disparity',labels=['All origins, arch.','Oceanic, island (full)','Oceanic, island (reduced)'],genus=True)
forest(axs[1,1],rows(5,'D'),'d  AF × backup: niche axes',[ORANGE,TEAL,PURPLE,PURPLE],(-1.45,2.55),'Coefficient / direct contrast',labels=['Climate disparity','Guild disparity','Climate − guild','Within arch.: contrast'],genus=True)
note(f,'AF: contextual autonomous fertility. a: matched climatic response. b: common-archipelago all-origin congener comparisons.\nc: 3,386 all-origin archipelago–genus and 421 oceanic island–genus groups; five oceanic blocks. d: 77 common groups,\n18 islands (all origins), 12 blocks. Secondary ticks: genus-cluster intervals when available; points: geographic intervals.')
save(f,5)
f,ax=plt.subplots(figsize=(5.9,2.65));f.subplots_adjust(left=.27,right=.98,bottom=.26,top=.85)
forest(ax,rows(6,'A'),'Climate vs guild: climatic heterogeneity',[ORANGE,ORANGE],(-.09,.75),'Climate − guild slope',labels=['Within island','Between islands'])
note(f,'Oceanic, archipelago-centered; within 34 and between 58 units. Not a direct scale interaction.')
save(f,'S1')
