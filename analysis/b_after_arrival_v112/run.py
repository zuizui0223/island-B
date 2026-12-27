import sys,numpy as np,pandas as pd,statsmodels.api as sm
from scipy.stats import t as td
from statsmodels.stats.multitest import multipletests
pre,out=sys.argv[1:];d=pd.read_pickle(pre+'_wd.pkl');A=pd.read_pickle(pre+'_arch.pkl');rng=np.random.default_rng(112)
J={**{k:'NZ' for k in('NZN','NZS','CTM','ATP','KER')},**{k:'MASC' for k in('MAU','REU','ROD')},**{k:'OGASA' for k in('OGA','KZN','MCS')}};far=A[A.km>1000].copy();far['u']=[J.get(k,k) for k in far.index];d['u']=d.area_code_l3.map(far.u)
nu=d.assign(k=d.u.fillna(d.area_code_l3)).groupby('plant_name_id').k.nunique();L=d.lifeform_description.fillna('').str.lower()
d['form']=np.select([L.eq(''),L.str.contains('climb|liana|scrambl'),L.str.contains('epiphyt'),L.str.contains('tree')&~L.str.contains('subshrub'),L.str.contains('shrub'),L.str.contains('annual|biennial')],['','climber','epiphyte','tree','shrub','annual'],'herb');d['woody']=np.where(d.form.eq(''),np.nan,L.str.contains('tree|shrub')*1.)
I=d[d.u.notna()].drop_duplicates(['plant_name_id','u']).copy();I['end']=(I.plant_name_id.map(nu)==1)*1.;ns=I.groupby('u').size();keep=ns.index[ns>=30];I=I[I.u.isin(keep)]
gs=np.log(d.drop_duplicates('plant_name_id').groupby('genus').size());I['gs']=I.genus.map(gs);a=far.groupby('u').agg(km=('km','min'),area=('area','sum'),l2=('src','first'),name=('name','first'));reg=d[d.u.notna()].groupby('u').l2.first();print('units',len(keep),'species',len(I),'endemic share',I.end.mean().round(3),'growth form known',I.form.ne('').mean().round(3))
O=[]
def glm(lab,q,v,extra=()):
    q=q.dropna(subset=['mode']).copy();c=q.groupby(['genus','u']).agg(e=('end','sum'),n=('end','size'),gs=('gs','first'),mode=('mode','first')).reset_index();c['x']=c['mode'].isin(v)*1.
    use=c.groupby('u').e.agg(['sum'])['sum'];c=c[c.u.isin(use.index[use>0])];g1=c[c.x>0]
    if g1.genus.nunique()<15 or g1.u.nunique()<10:O.append([lab,g1.genus.nunique(),g1.u.nunique(),int(g1.n.sum())]+[np.nan]*4+['support fails']);return
    X=np.column_stack([np.ones(len(c)),c.x,(c.gs-c.gs.mean())/c.gs.std(),pd.get_dummies(c.u,drop_first=True).to_numpy(float)]);f=sm.GLM(np.column_stack([c.e,c.n-c.e]),X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(c.genus)[0]});b,s=f.params[1],f.bse[1]
    r=lambda z:100*z.e.sum()/z.n.sum();O.append([lab,g1.genus.nunique(),g1.u.nunique(),int(g1.n.sum()),b,b-1.96*s,b+1.96*s,f.pvalues[1],f'{r(g1):.0f}% v {r(c[c.x==0]):.0f}% endemic'])
glm('P1 sea v others',I,['Hydrochory'])
FM=['tree','shrub','climber','epiphyte','annual','herb'];sp=d[d.cont&d.form.ne('')]
def tv(k,p):n=k.sum(-1,keepdims=True);return 50*np.abs(k/n-p).sum(-1)
W=[]
for u,q in I[I.form.ne('')].groupby('u'):
    src=set('|'.join(far[far.u.eq(u)].src).split('|')) if far.u.eq(u).sum()==1 else set(far[far.u.eq(u)].src.iloc[0].split('|'));P=sp[sp.l2.isin(src)].drop_duplicates('plant_name_id').form.value_counts().reindex(FM).fillna(0).astype(int).to_numpy();p=P/P.sum();cnt=lambda z:z.form.value_counts().reindex(FM).fillna(0).to_numpy()
    ar,al=cnt(q[q.end.eq(0)]),cnt(q)
    if ar.sum()<20 or q.end.sum()<5:continue
    ex=lambda k:tv(k,p)-tv(rng.multivariate_hypergeometric(P,int(k.sum()),size=199),p).mean();W.append([u,int(ar.sum()),int(q.end.sum()),ex(ar),ex(al),(al>0).sum()-(ar>0).sum()]+list(100*(ar/ar.sum()-p))+list(100*(cnt(q[q.end.eq(1)])/q.end.sum()-p)))
W=pd.DataFrame(W,columns=['u','n_arr','n_end','dep_arr','dep_all','forms_gained']+['arr_'+x for x in FM]+['end_'+x for x in FM]).set_index('u');W['diff']=W.dep_all-W.dep_arr
def mean(lab,x,g,note=''):
    f=sm.OLS(x.to_numpy(float),np.ones(len(x))).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(g)[0]});b,s=f.params[0],f.bse[0];df=g.nunique()-1;q=td.ppf(.975,df);O.append([lab,np.nan,len(x),np.nan,b,b-q*s,b+q*s,2*td.sf(abs(b/s),df),note])
mean('P2 departure, with endemics minus arrivals only',W['diff'],W.index.to_series().map(reg),f'{W.dep_arr.mean():.1f} to {W.dep_all.mean():.1f} points')
mw=d[d.cont].drop_duplicates('plant_name_id').groupby('genus').woody.agg(['mean','count']);mw=mw[mw['count']>=3]['mean'];E=I[I.end.eq(1)&I.woody.notna()].groupby(['genus','u']).woody.agg(['mean','size']).reset_index();E['m']=E.genus.map(mw);E=E.dropna(subset=['m']);E['d']=100*(E['mean']-E.m)
def two(lab,E,note):
    y=E.d.to_numpy();b=y.mean();r=(y-b)/len(y);V=lambda k:sum(v**2 for v in pd.Series(r).groupby(np.asarray(k)).sum());s=np.sqrt(max(V(E.genus)+V(E.u)-(r**2).sum(),V(E.genus),V(E.u)));df=min(E.genus.nunique(),E.u.nunique())-1;q=td.ppf(.975,df);O.append([lab,E.genus.nunique(),E.u.nunique(),int(E['size'].sum()),b,b-q*s,b+q*s,2*td.sf(abs(b/s),df),note])
two('P3 woody share, island-born minus continental congeners',E,f'{100*E.m.mean():.0f}% to {100*E["mean"].mean():.0f}% woody')
h=multipletests([r[7] for r in O[:3]],method='holm')[1];print('PRIMARY Holm',[(r[0],round(q,4)) for r,q in zip(O,h)])
for m_ in('Anemochory','Zoochory','Autochory'):glm(m_+' v others',I,[m_])
glm('P1 legumes',I[I.family.eq('Fabaceae')],['Hydrochory']);glm('P1 without HI and NZ',I[~I.u.isin(['HAW','NZ'])],['Hydrochory']);H=W[~W.index.isin(['HAW','NZ'])];mean('P2 without HI and NZ',H['diff'],H.index.to_series().map(reg));E['her']=E.m<.5;two('P3 in mostly herbaceous genera',E[E.her],f'{100*E[E.her].m.mean():.0f}% to {100*E[E.her]["mean"].mean():.0f}% woody')
R=pd.DataFrame(O,columns='test genera units species estimate lower upper p note'.split());R.round(4).to_csv(out,index=False);pd.set_option('display.width',230);pd.set_option('display.max_colwidth',60);print(R.round(3).to_string(index=False))
print('mean difference from the mainland mix, points');print(pd.DataFrame({'arrivals':[W['arr_'+x].mean() for x in FM],'endemics':[W['end_'+x].mean() for x in FM]},index=FM).round(1).T.to_string());print('units',len(W),'refilled in',int((W['diff']<0).sum()));print(W[['n_arr','n_end','dep_arr','dep_all']].sort_values('n_end').tail(12).round(1).to_string())
r=I.dropna(subset=['mode']).groupby(['u','genus','mode']).end.sum().reset_index();print('endemic species per genus present',r.groupby('mode').end.mean().round(2).to_dict())
s=I[I['mode'].eq('Hydrochory')&I.end.eq(1)].groupby(['genus','u']).size().sort_values(ascending=False);print('sea genera with endemics',s.head(14).to_dict())
