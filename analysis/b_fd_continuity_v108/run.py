import sys
from pathlib import Path
AN=Path(__file__).resolve().parents[1];av=sys.argv[1:];sys.argv=['x']+av[:7]
exec((AN/'b_legume_distance_break_v87/run.py').read_text().split("RES=[]")[0]);RES=[]
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
rng=np.random.default_rng(108);pk,wangf,trf=av[7:10];OUT=av[6]
M=pd.read_pickle(pk)['m'].copy();O=pd.read_pickle(av[0]);O=O[O.origin_status.eq('native')&O.acc.notna()&O.island_id.isin(M.index)].drop_duplicates(['island_id','acc'])[['island_id','acc','wfam']];O['g']=O.acc.str.split().str[0]
R0=av[4].rstrip('/')+'/data/';nm=pyreadr.read_r(R0+'wcvp_names.rda');nm=nm[list(nm)[0]];nm=nm[nm.taxon_rank.eq('Species')&nm.taxon_status.eq('Accepted')][['plant_name_id','genus','family']].dropna();dd=pyreadr.read_r(R0+'wcvp_distributions.rda');dd=dd[list(dd)[0]]
for c_ in['introduced','extinct','location_doubtful']:dd=dd[dd[c_].astype(float).eq(0)]
nm['plant_name_id']=nm.plant_name_id.astype(float);dd=dd.assign(plant_name_id=dd.plant_name_id.astype(float)).merge(nm,on='plant_name_id').dropna(subset=['area_code_l3']);dd['l2']=dd.area_code_l3.map(l2).astype(str);dd=dd.drop_duplicates(['l2','plant_name_id'])
DZ=pd.read_excel(av[3]);k_='Species name standardized against TPL';DZ=DZ.drop_duplicates(k_).set_index(k_);gm=lambda s:s.groupby(s.index.str.split().str[0].values).mean();lgx=lambda c_:np.log10(pd.to_numeric(DZ[c_],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna()
G=pd.DataFrame({'seed':gm(lgx('Diaspore mass (mg)')),'height':gm(lgx('Plant height (m)')),'w':gm(DZ.Woodiness.map({'woody':1.,'non-woody':0.}).dropna())});G['w']=G.w.where((G.w>=.8)|(G.w<=.2)).round()
w=pd.read_csv(wangf,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species').raw_symmetry.map({'BiSymmetry':1.,'RadSymmetry':0.}).dropna();b=gm(w);G=G.join(b[(b>=.9)|(b<=.1)].round().rename('sym'),how='outer')
t=pd.read_csv(trf,low_memory=False);t=t[t.trait_name.eq('flower_primary_color')&~t.normalized_value.astype(str).str.contains(r'\||multi|other')].drop_duplicates('accepted_species');cg=t.groupby(t.accepted_species.str.split().str[0]).normalized_value.agg(lambda x:x.value_counts().index[0] if x.value_counts(normalize=True).iloc[0]>=.6 else None).dropna();G=G.join(cg.rename('col'),how='outer')
sp=O.drop_duplicates('acc').g.map(G.seed).dropna();q1=sp.quantile([1/3,2/3]).to_numpy();hp=O.drop_duplicates('acc').g.map(G.height).dropna();q2=hp.quantile([1/3,2/3]).to_numpy();print('seed thirds mg',(10**q1).round(2),'height thirds m',(10**q2).round(2))
ok=G[['seed','height','w']].notna().all(axis=1);G.loc[ok,'plant']=G.w[ok].map({1.:'woody',0.:'herb'})+'|seed'+np.digitize(G.seed[ok],q1).astype(str).astype(object)+'|h'+np.digitize(G.height[ok],q2).astype(str).astype(object)
ok=G.sym.notna()&G.col.notna();G.loc[ok,'flower']=G.col[ok].astype(str)+'|'+G.sym[ok].map({1.:'bil',0.:'rad'})
def outcomes(kind,noleg=False):
    T=G[kind].dropna();ty=sorted(T.unique());ix={a:i for i,a in enumerate(ty)};p=dd if not noleg else dd[dd.family.ne('Fabaceae')];z=O if not noleg else O[O.wfam.ne('Fabaceae')]
    p=p.assign(t=p.genus.map(T)).dropna(subset=['t']);pc={}
    for k in M.P3.unique():
        s=p[p.l2.isin(k.split('|'))].drop_duplicates('plant_name_id').t.value_counts();pc[k]=np.array([int(s.get(a,0)) for a in ty])
    n0=z.groupby('island_id').size();y=z.assign(t=z.g.map(T)).dropna(subset=['t']);C=y.groupby(['island_id','t']).size().unstack(fill_value=0).reindex(columns=ty,fill_value=0);R_=[];prof={}
    for i,r in C.iterrows():
        c=r.to_numpy();n=c.sum();po=pc[M.P3[i]]
        if n<20 or n/n0[i]<.5 or n>.9*po.sum():continue
        s=rng.multivariate_hypergeometric(po,n,size=199);pp=po/po.sum();tv=lambda a:50*np.abs(a/n-pp).sum(-1);k0=(s>0).sum(1);R_.append([i,n,((c>0).sum()-k0.mean())/max(k0.std(),.25),(c>0).sum(),tv(c)-tv(s).mean(),tv(c)]);prof[i]=100*(c/n-pp)
    d=M.join(pd.DataFrame(R_,columns=['island_id','typed','amount','ntypes','link','tv']).set_index('island_id'),how='inner');return d,pd.DataFrame(prof,index=ty).T
def slope_p(d,y,fe):
    d,X,yy,cl=setup(d,y,fe,['la','ln']+PC);f=sm.OLS(yy,X).fit(cov_type='cluster',cov_kwds={'groups':cl});return f.pvalues[1]
RGM='analysis_regime';PS=[]
def both(lab,d,fe=RGM,loc=False,B=1999):
    for y in('amount','link'):
        n=len(RES);test(lab+' '+y,d,y,fe,B=B,loc=loc)
        if len(RES)>n:RES[-1]['slope_P']=slope_p(d,y,fe);RES[-1]['kind']=lab
def band(d,y):
    bn=[-1,10,100,300,1000,2000,1e5];c=['la','ln']+PC;bi=pd.cut(d.distance_to_continent_km,bn);DD=pd.get_dummies(bi).to_numpy(float);X=np.column_stack([(d[c]-d[c].mean())/d[c].std(),pd.get_dummies(d[RGM],drop_first=True).to_numpy(float)]);X=X-X.mean(0);return pd.Series(np.linalg.lstsq(np.column_stack([DD,X]),d[y].to_numpy(float),rcond=None)[0][:6],index=[str(a) for a in bi.cat.categories]),bi
S={}
for kd in('plant','flower'):
    d,p=outcomes(kd);S[kd]=(d,p);print(kd,'islands',len(d),'types',p.shape[1],'median typed share',round((d.typed/d.N).median(),2),d[RGM].value_counts().to_dict());both(kd,d,loc=True)
P_=[(r['test'],v,r[v]) for r in RES for v in('slope_P','P')];h=multipletests([a[2] for a in P_],method='holm')[1];print('PRIMARY Holm');[print('  ',a[0],'slope' if a[1]=='slope_P' else 'break',round(a[2],4),'Holm',round(q,4)) for a,q in zip(P_,h)]
for kd in S:
    d,p=S[kd];T_=pd.DataFrame({y:band(d,y)[0] for y in('amount','ntypes','link','tv')});bi=band(d,'link')[1];T_['islands']=bi.value_counts(sort=False).values;print(kd);print(T_.round(2).to_string())
    for z in('tropical','northern_midlatitude'):both(kd+' '+z,d[d[RGM].eq(z)],None,B=999)
    both(kd+' no Pacific',d[d.L1.astype(str)!='6'],B=999);both(kd+' no legumes',outcomes(kd,True)[0],B=999)
    far=d.index[d.distance_to_continent_km>1000];nea=d.index[d.distance_to_continent_km<=100];g_=pd.DataFrame({'near':p.loc[nea].mean(),'far':p.loc[far].mean()});g_['change']=g_.far-g_.near;print('departure from the mainland share, points, raw');print(g_.sort_values('change').round(1).iloc[list(range(4))+list(range(-4,0))].to_string())
R_=pd.DataFrame(RES).drop(columns='kind');R_.round(4).to_csv(OUT,index=False);pd.set_option('display.width',230);print(R_.round(3).to_string(index=False))
