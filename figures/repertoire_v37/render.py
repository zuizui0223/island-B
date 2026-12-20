"""Recreate v37 figures 3–4 from regional aggregates; no biological refit."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
base=Path(__file__).parent
matplotlib.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'Bv37'})
rows=list(csv.DictReader(open(base/'THINNING_AGGREGATES_V37.csv')))
origin=list(csv.DictReader(open(base/'ORIGIN_AGGREGATES_V37.csv')))
deletion=list(csv.DictReader(open(base/'ORIGIN_DELETION_V37.csv')))
regions=['northern_midlatitude','tropical']
colors=['#2B6F9D','#C65D29']
labels=['Northern midlatitudes','Tropics']
def get(r,m):
 a=[x for x in rows if x['model']=='main' and x['term']=='mean' and x['region']==r and x['metric']==m]
 assert len(a)==1
 return [float(a[0][k]) for k in ['estimate','lower','upper']]
def dots(ax,metrics,names,xlabel):
 y=np.arange(len(metrics))
 for i,(r,col,lbl) in enumerate(zip(regions,colors,labels)):
  data=np.array([get(r,m) for m in metrics])
  e,lo,hi=data.T
  ax.errorbar(e,y+(-.12 if i==0 else .12),xerr=[e-lo,hi-e],fmt='o',color=col,markersize=5,capsize=2,label=lbl)
 ax.set_yticks(y,names);ax.invert_yaxis();ax.axvline(0,color='#777777',lw=.7);ax.set_xlabel(xlabel);ax.grid(axis='x',alpha=.15)
 for spine in ['right','top']:ax.spines[spine].set_visible(False)
def write(fig,name):
 fig.savefig(base/name,format='svg',metadata={'Date':None})
 fig.savefig(base/name.replace('.svg','.png'),dpi=160)
fig,axs=plt.subplots(2,1,figsize=(7.1,5.0),layout='constrained')
dots(axs[0],['random_diff','observed_diff'],['Random subset','Shared species'],'Rare − common empty neighbourhoods (percentage points)')
axs[0].set_title('A   Shared-species gap against its random benchmark',loc='left',weight='bold')
axs[0].legend(loc='upper left',frameon=False,ncol=1)
dots(axs[1],['extra_diff','sites_diff','genus_diff'],['Species count','Regional frequency','Genus counts'],'Observed − expected gap (percentage points)')
axs[1].set_title('B   Residual after conditioning on the sampling frame',loc='left',weight='bold')
write(fig,'figure_3_v37.svg')
fig,axs=plt.subplots(2,1,figsize=(7.1,5.4),layout='constrained',gridspec_kw={'height_ratios':[1.2,1]})
dots(axs[0],['observed_diff','whole_diff','rescue_diff'],['Shared species','All island records','Gap reduction'],'Rare − common gap or reduction (percentage points)')
axs[0].set_title('A   Completion by species outside candidate mainland pools',loc='left',weight='bold')
axs[0].legend(loc='upper left',frameon=False,ncol=1)
s=[x for x in origin if x['set']=='all' and x['match']=='strict']
val=lambda k:float(next(x['total_pt'] for x in s if x['subset']==k))
inc=float(next(x['matched_pt'] for x in s if x['subset']=='unknown'))
total=val('all');intro=val('introduced');native=val('native');unresolved=val('unknown')-inc
assert abs(total-intro-native-inc-unresolved)<1e-6
# Additive allocation; separate deletion on same axis.
ax=axs[1]
left=0
for v,c,l in [(intro,'#C65D29','Documented introduced'),(native,'#2B6F9D','Documented native'),(inc,'#D9AB63','Unresolved, GloNAF match'),(unresolved,'#B6BEC5','Other unresolved')]:
 ax.barh(0,v,left=left,color=c,label=l,height=.37);left+=v
d=next(x for x in deletion if x['set']=='all' and x['rule']=='strict')
ax.barh(1,float(d['tagged_loss']),color='#C65D29',height=.37)
ax.barh(1,float(d['expanded_loss'])-float(d['tagged_loss']),left=float(d['tagged_loss']),color='#D9AB63',height=.37)
ax.set_yticks([0,1],['Allocated completion','Removed completion'])
ax.invert_yaxis();ax.set_xlim(0,18);ax.set_xlabel('Absolute rare-only completion (percentage points)')
ax.set_title('B   Tropical origin accounting: allocation versus deletion',loc='left',weight='bold')
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.70),ncol=2,frameon=False,fontsize=8)
for spine in ['right','top']:ax.spines[spine].set_visible(False)
write(fig,'figure_4_v37.svg')
