"""Main figure draft: archipelago shares by step, and the two effects. Aggregates by archipelago only."""
import sys,io,contextlib
src=open(sys.argv[1]).read();fo=sys.argv[-1];sys.argv=['x']+sys.argv[2:-1]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(src)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','axes.linewidth':.8,'xtick.color':'#52514e','ytick.color':'#52514e','xtick.major.size':0,'ytick.major.size':0})
INK,SEC,GR='#0b0b0b','#52514e','#e1e0d9';COL=dict(poll='#257de0',am='#f47230',nfix='#00b894');NAME=dict(poll='Animal pollination',am='AM fungi',nfix='Nitrogen fixation')
res={r[0]:r for r in O};HP=dict(zip([r[0] for r in O[:6]],multipletests([r[6] for r in O[:6]],method='holm')[1]));fig,ax=plt.subplots(2,3,figsize=(7.2,5.9),gridspec_kw=dict(height_ratios=[2.1,1],hspace=.5,wspace=.34,left=.135,right=.985,top=.885,bottom=.115))
for j,k in enumerate(('poll','am','nfix')):
    a=ax[0,j];q=TB[k];q=q[(q.nk>=20)&(q['ne']>=10)];Y=100*q[['ps','pk','pe']].to_numpy();a.set_ylim((-2.4,14) if k=='nfix' else (38,101.5));a.grid(axis='y',color=GR,lw=.6);a.set_axisbelow(True)
    for y in Y:a.plot([0,1,2],y,color='#898781',lw=.7,alpha=.45,zorder=2)
    m=Y.mean(0);a.plot([0,1,2],m,color=COL[k],lw=2.6,marker='o',ms=8,mec='white',mew=1.6,zorder=4)
    lo,hi=a.get_ylim();a.set_yticks([0,4,8,12] if k=='nfix' else [50,60,70,80,90,100])
    for x,v in enumerate(m):a.text(x,lo+.05*(hi-lo),f'{v:.0f}%',ha='center',va='center',fontsize=10,color=INK,fontweight='bold')
    a.set_xlim(-.3,2.3);a.set_xticks([0,1,2],['Nearest\ncontinent','Arrived\nspecies','Island\nendemics']);a.set_title(f'{NAME[k]}',loc='left',fontsize=10.5,color=INK,fontweight='bold',pad=17);a.text(0,1.035,f'{len(q)} archipelagos',transform=a.transAxes,fontsize=8,color=SEC)
    if Y.max()>a.get_ylim()[1] or Y.min()<a.get_ylim()[0]:print('outside axis',k,Y.min(),Y.max())
    b=ax[1,j];b.text(1,1.02,f"n = {res['A '+k][1]}, {res['S '+k][1]}",transform=b.transAxes,ha='right',fontsize=8,color=SEC);b.axvline(0,color='#898781',lw=.9);b.set_xlim(-2.7,2.7);b.set_ylim(-.6,1.6);b.grid(axis='x',color=GR,lw=.6);b.set_axisbelow(True)
    for y,s_ in((1,'A'),(0,'S')):
        r=res[f'{s_} {k}'];sig=HP[f'{s_} {k}']<.05;b.plot([r[4],r[5]],[y,y],color=COL[k],lw=2);b.plot(r[3],y,'o',ms=8,mfc=COL[k] if sig else 'white',mec=COL[k],mew=1.8)
    b.set_yticks([1,0],['Arrival','Endemics\nv arrivals*'] if j==0 else ['','']);b.spines['left'].set_visible(False);b.set_xticks([-2,-1,0,1,2]);b.tick_params(axis='y',labelsize=9)
    if j==1:b.set_xlabel('Effect on partner-dependent plants (log odds, 95% CI)',color=SEC,fontsize=8.5)
ax[0,0].set_ylabel('Share of plant species (%)',color=SEC)
fig.text(.012,.965,'a',fontsize=12,fontweight='bold');fig.text(.012,.375,'b',fontsize=12,fontweight='bold')
fig.text(.135,.36,'fewer  ←  0  →  more',fontsize=8,color=SEC);fig.text(.135,.012,'* beyond the same contrast between narrow and wide-ranging species on the continent. Bold values: means across archipelagos.',fontsize=7.5,color=SEC);fig.text(.985,.36,'Filled: P < 0.05 after Holm correction',fontsize=8,color=SEC,ha='right')
for e in('png','svg','pdf'):fig.savefig(f'{fo}.{e}',dpi=300,facecolor='white')
