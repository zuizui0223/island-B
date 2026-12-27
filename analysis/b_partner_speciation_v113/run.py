import sys,re,numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
pre,wang,an,out=sys.argv[1:];d=pd.read_pickle(pre+'_wd.pkl');A=pd.read_pickle(pre+'_arch.pkl')
W=set('Poaceae Cyperaceae Juncaceae Restionaceae Typhaceae Fagaceae Betulaceae Casuarinaceae Juglandaceae Myricaceae Nothofagaceae Urticaceae Plantaginaceae Amaranthaceae Pandanaceae Haloragaceae Gunneraceae Potamogetonaceae Zosteraceae Hydrocharitaceae Cymodoceaceae Ruppiaceae Salicaceae Ulmaceae Cannabaceae Moraceae Coriariaceae Polygonaceae Centrolepidaceae Xyridaceae Ecdeiocoleaceae Joinvilleaceae Flagellariaceae Platanaceae'.split())
t9=open(an+'/b_legume_nodulation_v59/run.py').read();t2=open(an+'/b_legume_native_introduced_v62/run.py').read();NON=set(re.search(r'NON=set\("""(.*?)"""',t9,re.S).group(1).split())|set(re.search(r"NEW=OLD\|set\('(.*?)'",t2).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',t9).group(1).split())|{'Pickeringia'}
J={**{k:'NZ' for k in('NZN','NZS','CTM','ATP','KER')},**{k:'MASC' for k in('MAU','REU','ROD')},**{k:'OGASA' for k in('OGA','KZN','MCS')}}
A=A[A.km>50].copy();A['u']=[J.get(k,k) for k in A.index];A['far']=A.km>1000;d['u']=d.area_code_l3.map(A.u);d['k']=d.u.fillna(d.area_code_l3);nu=d.groupby('plant_name_id').k.nunique()
I=d[d.u.notna()].drop_duplicates(['plant_name_id','u']).copy();I['end']=(I.plant_name_id.map(nu)==1)*1.;n=I.groupby('u').size();I=I[I.u.isin(n.index[n>=30])];I['far']=I.u.map(A.groupby('u').far.max())
L=d.lifeform_description.fillna('').str.lower();d['w']=np.where(L.eq(''),np.nan,L.str.contains('tree|shrub')*1.);co=d[d.cont].drop_duplicates('plant_name_id');G=pd.DataFrame({'size':np.log(d.drop_duplicates('plant_name_id').groupby('genus').size()),'narrow':co.assign(o=co.plant_name_id.map(nu).eq(1)*1.).groupby('genus').o.mean(),'woody':co.groupby('genus').w.mean()})
w=pd.read_csv(wang);m=w.assign(z=w.raw_symmetry.eq('BiSymmetry')*1.).groupby('genus').z.mean();G['bil']=m.where((m>=.9)|(m<=.1)).round()
c=I.groupby(['genus','u']).agg(e=('end','sum'),n=('end','size'),fam=('family','first'),mode=('mode','first'),far=('far','first')).reset_index().join(G,on='genus');c['bil']=c.bil.where(~c.fam.isin(W|{'Asteraceae'}));c['sea']=c['mode'].eq('Hydrochory')*1.;c['zoo']=c['mode'].eq('Zoochory')*1.;c['unk']=c['mode'].isna()*1.;c['animal']=np.where(c.fam.isin(W),0,1.);c['nod']=np.where(c.fam.ne('Fabaceae')|c.genus.isin(UN),np.nan,(~c.genus.isin(NON))*1.)
O=[];CV=['size','narrow','woody','sea','zoo','unk']
def go(lab,q,x,by='fam',inter=None,nob=False,fe=False,cv=CV):
    q=q.dropna(subset=[x]).copy()
    if nob:q['nob']=q.narrow.isna()*1.;q['narrow']=q.narrow.fillna(q.narrow.mean());cv=cv+['nob']
    else:q=q.dropna(subset=['narrow'])
    q['woody']=q.woody.fillna(q.woody.mean());s=q.groupby('u').e.sum();q=q[q.u.isin(s.index[s>0])];cv=[v for v in cv if v!=x and q[v].std()>0];Z=(q[cv]-q[cv].mean())/q[cv].std();P=[np.ones(len(q)),q[x]]
    if inter:P=[np.ones(len(q)),q[x]*q[inter],q[x]]
    X=np.column_stack(P+[Z,pd.get_dummies(q.u,drop_first=True).to_numpy(float)]+([pd.get_dummies(q.fam,drop_first=True).to_numpy(float)] if fe else []));a,b=q[q[x]>0],q[q[x]==0];rt=lambda z:100*z.e.sum()/z.n.sum();rec=[lab,a.genus.nunique(),b.genus.nunique(),a.fam.nunique(),q.u.nunique(),int(q.n.sum())]
    if min(rec[1],rec[2],rec[4])<10:O.append(rec+[np.nan]*4+['support fails']);return
    f=sm.GLM(np.column_stack([q.e,q.n-q.e]),X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q[by])[0]});e,se=f.params[1],f.bse[1];O.append(rec+[e,e-1.96*se,e+1.96*se,f.pvalues[1],f'{rt(a):.0f}% v {rt(b):.0f}% endemic'])
F,N=c[c.far],c[~c.far];c['fr']=c.far*1.
go('P1 bilateral, far',F,'bil');go('P2 nodulating legumes, all islands',c,'nod','genus');go('P3 bilateral, far minus near',c,'bil',inter='fr');go('P4 sea-dispersed, near',N[N.unk.eq(0)],'sea','genus')
P=[r[9] for r in O];ok=[i for i,p in enumerate(P) if p==p];h=multipletests([P[i] for i in ok],method='holm')[1];print('PRIMARY Holm',{O[i][0]:round(q,4) for i,q in zip(ok,h)})
X_=lambda q:q[~q.u.isin(['HAW','NZ'])]
go('bilateral, near',N,'bil');go('bilateral far, no orchids',F[F.fam.ne('Orchidaceae')],'bil');go('bilateral far, no HI NZ',X_(F),'bil');go('bilateral far, family effects',F,'bil','genus',fe=True);go('bilateral far, genera without baseline kept',F,'bil',nob=True);go('bilateral near, no orchids',N[N.fam.ne('Orchidaceae')],'bil')
go('animal v wind pollinated, far',F,'animal');go('animal v wind pollinated, near',N,'animal')
go('nodulating, far',F,'nod','genus');go('nodulating, near',N,'nod','genus');go('sea near, errors by family',N[N.unk.eq(0)],'sea');go('sea near, no Pritchardia',N[N.unk.eq(0)&N.genus.ne('Pritchardia')],'sea','genus');go('sea far, same model',F[F.unk.eq(0)],'sea','genus');go('sea near, against zoochorous only',N[N['mode'].isin(['Hydrochory','Zoochory'])],'sea','genus',cv=['size','narrow','woody']);go('sea near, legumes',N[N.unk.eq(0)&N.fam.eq('Fabaceae')],'sea','genus');go('sea x bilateral, all islands',c[c.unk.eq(0)],'bil',inter='sea')
R=pd.DataFrame(O,columns='test genera_with genera_without families units species estimate lower upper p raw'.split());R.round(4).to_csv(out,index=False);pd.set_option('display.width',230);print(R.round(3).to_string(index=False))
q=c[c.bil.notna()&c.unk.eq(0)];t=q.groupby(['far','sea','bil'])[['e','n']].sum();t['pct']=(100*t.e/t.n).round(1);print(t.to_string())
