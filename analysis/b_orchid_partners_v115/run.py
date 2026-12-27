import sys,io,contextlib,numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
v113,pre,wang,an,seed,trait,out=sys.argv[1:];src=open(v113).read();sys.argv=['x',pre,wang,an,'/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(src.split("F,N=c[c.far]")[0])
FE=set('Polypodiaceae Aspleniaceae Pteridaceae Hymenophyllaceae Cyatheaceae Lindsaeaceae Dennstaedtiaceae Gleicheniaceae Marattiaceae Ophioglossaceae Psilotaceae Schizaeaceae Osmundaceae Marsileaceae Salviniaceae Equisetaceae Saccolomataceae Dipteridaceae Matoniaceae Hypodematiaceae Lycopodiaceae Selaginellaceae Isoetaceae'.split())
sg=pd.read_pickle(seed)['median'];U=A.groupby('u').agg(km=('km','min'),area=('area','sum'),lat=('lat','mean'));c['lk']=np.log10(c.u.map(U.km));c['la']=np.log10(c.u.map(U.area));c['trop']=c.u.map(U.lat).abs()<23.5;c['fr']=c.far*1.;m=c.genus.map(sg)
c['grp']=np.select([c.fam.eq('Orchidaceae'),c.fam.isin(FE)],['orchid','fern'],'');c['g2']=np.where(c.grp.ne(''),c.grp,np.where((m<.02)&~c.fam.isin(W),'light',''));c['grp']=np.where(c.grp.ne(''),c.grp,np.where((m<.05)&~c.fam.isin(W),'light',''))
R=[]
def go(lab,a,b,q=c,by='fr',area=True,col='grp'):
    q=q[q[col].isin([a,b])].dropna(subset=['narrow']).copy();s=q.groupby(['u',col]).n.sum().unstack();q=q[q.u.isin(s.dropna().index)];s=q.groupby('u').agg(e=('e','sum'),n=('n','sum'));q=q[q.u.isin(s.index[(s.e>0)&(s.e<s.n)])];x=q[col].eq(a)*1.;z=lambda v:(q[v]-q[v].mean())/q[v].std();cn=lambda v:q[v]-q[v].mean()
    nu_=q.groupby('u').far.first();ga,gb=q[x>0].genus.nunique(),q[x==0].genus.nunique()
    if min(ga,gb)<10 or min(nu_.sum(),(~nu_.astype(bool)).sum())<10:R.append([lab,ga,gb,int(nu_.sum()),int((~nu_.astype(bool)).sum())]+[np.nan]*4+['support fails']);return
    X=np.column_stack([np.ones(len(q)),x*cn(by),x]+([x*cn('la')] if area else [])+[z('size'),z('narrow'),z('size')*cn(by),z('narrow')*cn(by),pd.get_dummies(q.u,drop_first=True).to_numpy(float)]);md=sm.GLM(np.column_stack([q.e,q.n-q.e]),X,family=sm.families.Binomial());f=[md.fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q[k])[0]}) for k in('u','genus')];se=max(i.bse[1] for i in f);e=f[0].params[1];p=2*__import__('scipy.stats',fromlist=['norm']).norm.sf(abs(e/se));rt=lambda g,fa:(lambda y:f'{100*y.e.sum()/max(y.n.sum(),1):.0f}')(q[q[col].eq(g)&q.far.eq(fa)])
    R.append([lab,ga,gb,int(nu_.sum()),int((~nu_.astype(bool)).sum()),e,e-1.96*se,e+1.96*se,p,f'{a} {rt(a,False)}>{rt(a,True)}%, {b} {rt(b,False)}>{rt(b,True)}%'])
PR=[('P1','orchid','fern'),('P2','orchid','light'),('P3','light','fern')]
for l,a,b in PR:go(f'{l} {a} v {b}',a,b)
ok=[i for i in range(3) if R[i][8]==R[i][8]];print('PRIMARY Holm',dict(zip([R[i][0] for i in ok],multipletests([R[i][8] for i in ok],method='holm')[1].round(4))))
for l,a,b in PR:
    go(f'{l} without area',a,b,area=False);go(f'{l} log distance',a,b,by='lk');go(f'{l} tropics',a,b,c[c.trop]);go(f'{l} no HI NZ',a,b,c[~c.u.isin(['HAW','NZ'])])
for l,a,b in PR[1:]:go(f'{l} seed <0.02',a,b,col='g2')
ep=d[d.family.eq('Orchidaceae')].drop_duplicates('plant_name_id');ep=ep.assign(k=ep.lifeform_description.fillna('').str.lower());ep=ep[ep.k.ne('')].groupby('genus').k.apply(lambda s:s.str.contains('epiph').mean());c['hab']=np.where(c.fam.ne('Orchidaceae'),'',np.where(c.genus.map(ep)>=.7,'epiphyte',np.where(c.genus.map(ep)<=.3,'ground','')));go('orchids: epiphyte v ground',"epiphyte","ground",col='hab')
T=pd.DataFrame(R,columns='test genera_a genera_b far near est lower upper p raw_near_to_far'.split());T.round(4).to_csv(out,index=False);pd.set_option('display.width',230);pd.set_option('display.max_colwidth',60);print(T.round(3).to_string(index=False))
x=pd.read_csv(trait,low_memory=False,usecols=['accepted_species','trait_name','normalized_value']);x=x[x.trait_name.eq('autonomous_selfing_capacity')&x.normalized_value.isin(['autonomous','absent'])].drop_duplicates('accepted_species').set_index('accepted_species').normalized_value.eq('autonomous')*1.
o=d[d.family.eq('Orchidaceae')&d.taxon_name.isin(x.index)];q=o.groupby('taxon_name').agg(rng=('area_code_l3','nunique'),isl=('u',lambda v:v.notna().any()),far=('area_code_l3',lambda v:v.map(A.far).eq(True).any()));q['self']=x;q['lr']=np.log(q.rng);i=q[q.isl];print('orchid species with selfing known',len(q),'on islands',q.groupby('self').isl.agg(['sum','size']).to_dict());print('on far units, among island species',i.groupby('self').far.agg(['sum','size']).to_dict())
for lab,z,y in[('on any island',q,'isl'),('on a far island | island',i,'far')]:
    f=sm.Logit(z[y].astype(float),sm.add_constant(z[['self','lr']])).fit(disp=0,cov_type='HC1');print(lab,'selfing log odds',round(f.params['self'],2),f.conf_int().loc['self'].round(2).tolist(),'p',round(f.pvalues['self'],3))
