"""Main figure: partners at arrival, wood among endemics. Aggregates by archipelago only."""
import sys,io,contextlib
s_=open(sys.argv[1]).read();fo=sys.argv[-1];import tempfile;tmp=tempfile.mkdtemp();sys.argv=['x']+sys.argv[2:-1]+[tmp]
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','axes.linewidth':.8,'xtick.color':'#52514e','ytick.color':'#52514e','xtick.major.size':0,'ytick.major.size':0})
INK,SEC,GRD='#0b0b0b','#52514e','#e1e0d9';COL=dict(poll='#257de0',am='#f47230',wd='#00b894');NAME=dict(poll='Animal pollination',am='AM fungi',wd='Woody growth')
fig=plt.figure(figsize=(7.2,6.9));g1=fig.add_gridspec(1,3,left=.125,right=.985,top=.9,bottom=.545,wspace=.34);g2=fig.add_gridspec(1,2,left=.295,right=.985,top=.4,bottom=.115,wspace=.09)
for j,k in enumerate(('poll','am','wd')):
    a=fig.add_subplot(g1[j]);q=tab(k,K);q=q[(q.nk>=20)&(q['ne']>=10)];Y=100*q[['ps','pk','pe']].to_numpy();a.set_ylim(-14,103);lo,hi=a.get_ylim();a.set_yticks([0,25,50,75,100]);a.grid(axis='y',color=GRD,lw=.6);a.set_axisbelow(True)
    for y in Y:a.plot([0,1,2],y,color='#898781',lw=.7,alpha=.45,zorder=2)
    m=Y.mean(0);a.plot([0,1,2],m,color=COL[k],lw=2.6,marker='o',ms=8,mec='white',mew=1.6,zorder=4)
    for x,v in enumerate(m):a.text(x,lo+.055*(hi-lo),f'{v:.0f}%',ha='center',va='center',fontsize=10,color=INK,fontweight='bold')
    a.set_xlim(-.35,2.35);a.set_xticks([0,1,2],['Nearest\ncontinent','Arrived\nspecies','Island\nendemics']);a.set_title(NAME[k],loc='left',fontsize=10.5,color=INK,fontweight='bold',pad=17);a.text(0,1.035,f'{len(q)} archipelagos',transform=a.transAxes,fontsize=8,color=SEC)
    if j==0:a.set_ylabel('Share of plant species (%)',color=SEC)
rows=[(k,c_) for k in('poll','am','wd') for c_ in(0,1,2)];yy={r:-(i+ (i//3)*.9) for i,r in enumerate(rows)}
lab={0:'all species',1:'no shore, water plants'}
for j,(y_,t) in enumerate((('A','Arrival'),('S','Among endemics*'))):
    b=fig.add_subplot(g2[j]);b.axvline(0,color='#898781',lw=.9,zorder=1);b.set_xlim(-2.6,2.6);b.set_ylim(min(yy.values())-.7,.7);b.grid(axis='x',color=GRD,lw=.6);b.set_axisbelow(True);b.set_xticks([-2,-1,0,1,2]);b.spines['left'].set_visible(False)
    b.set_title(t,loc='left',fontsize=10.5,fontweight='bold',color=INK,pad=6)
    for r,y in yy.items():
        n_,_,e,l,h,p=FIG[(r[0],y_,r[1])];b.plot([l,h],[y,y],color=COL[r[0]],lw=2,zorder=3);b.plot(e,y,'o',ms=6.5,mfc=COL[r[0]] if (l>0 or h<0) else 'white',mec=COL[r[0]],mew=1.6,zorder=4)
    b.set_yticks(list(yy.values()),[(lab.get(r[1]) or ('+ fungi held' if r[0]=='wd' else '+ growth form held')) if j==0 else '' for r in yy]);b.tick_params(axis='y',labelsize=8)
    if j==0:
        for k in COL:b.text(-1.0+.33,yy[(k,1)],'',transform=b.get_yaxis_transform());fig.text(.012,b.get_position().y0+b.get_position().height*(yy[(k,0)]+.62-b.get_ylim()[0])/(b.get_ylim()[1]-b.get_ylim()[0])-.011,NAME[k].replace(' ','\n',1),fontsize=8.8,fontweight='bold',color=INK,va='top')
fig.text(.64,.062,'Change in share (log odds, 95% CI)    fewer  ←  0  →  more',ha='center',fontsize=8.5,color=SEC)
fig.text(.012,.012,'* Endemics v arrived species, beyond the same contrast between narrow and wide-ranging species on the continent.\n   Filled: interval excludes zero (uncorrected). Panel a: means, without shore or water plants.',fontsize=7.4,color=SEC,va='bottom')
fig.text(.012,.965,'a',fontsize=12,fontweight='bold');fig.text(.012,.435,'b',fontsize=12,fontweight='bold')
for e in('png','svg','pdf'):fig.savefig(f'{fo}.{e}',dpi=300,facecolor='white')
