"""argv: v108 argv (10) + native pickle used for the islands + jin csv + label"""
import sys
from pathlib import Path
AN=Path(__file__).resolve().parents[1];AV=sys.argv[1:];NAT_,JIN,LAB=AV[10:13];sys.argv=['x']+AV[:10]
s8=(AN/'b_fd_continuity_v108/run.py').read_text().split("\nS={}")[0].replace("O=pd.read_pickle(av[0])","O=pd.read_pickle(NAT_)").replace("[['plant_name_id','genus','family']]","[['plant_name_id','genus','family','taxon_name']]");exec(s8)
from scipy.stats import t as td
j=pd.read_csv(JIN,low_memory=False);sm_=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna();gm_=sm_.groupby(sm_.index.str.split().str[0]).agg(lambda x:x.value_counts().index[0] if x.value_counts(normalize=True).iloc[0]>=.7 else None).dropna()
MO=['Anemochory','Zoochory','Hydrochory','Autochory'];mode=lambda n,g:n.map(sm_).fillna(g.map(gm_))
def step(lab,d,y,cut=1000,fe=RGM,out=True):
    d=d.dropna(subset=[y]);d,X,yy,cl=setup(d,y,fe,['la','ln']+PC);f_=(d.distance_to_continent_km>cut).to_numpy()*1.;k=len(set(cl[f_>0]))
    if f_.sum()<15 or k<8:print(lab,y,'support fails',int(f_.sum()),k);return None
    f=sm.OLS(yy,np.column_stack([X,f_])).fit(cov_type='cluster',cov_kwds={'groups':cl});b,s=f.params[-1],f.bse[-1];q=td.ppf(.975,cl.max());r=[LAB,lab,y,len(d),int(f_.sum()),k,b,b-q*s,b+q*s,2*td.sf(abs(b/s),cl.max())]
    if out:ST.append(r)
    return r
ST=[];d,_=outcomes('plant');print(LAB,'islands',len(d),d[RGM].value_counts().to_dict(),'far',int((d.distance_to_continent_km>1000).sum()))
step('A step at 1,000 km',d,'link');step('A step at 1,000 km',d,'amount')
for c_ in(500,750,1500,2000):step(f'cut {c_}',d,'link',c_)
step('no Pacific',d[d.L1.astype(str)!='6'],'link');step('tropics',d[d[RGM].eq('tropical')],'link',fe=None);step('outside the tropics',d[d[RGM].ne('tropical')],'link')
if 'twin' in d:step('no twin in first data',d[~d.twin.astype(bool)],'link')
test('searched break',d,'link',RGM,B=1999);r=RES[-1] if RES else {};print('SEARCHED',{k:round(float(r[k]),4) for k in('km','effect','P') if k in r},r.get('best'))

def band(d,y):
    bn=[-1,10,100,300,1000,2000,1e5];c=['la','ln']+PC;bi=pd.cut(d.distance_to_continent_km,bn);DD=pd.get_dummies(bi).to_numpy(float);ok=DD.sum(0)>0;X=np.column_stack([(d[c]-d[c].mean())/d[c].std(),pd.get_dummies(d[RGM],drop_first=True).to_numpy(float)]);X=X-X.mean(0);v=np.full(6,np.nan);v[ok]=np.linalg.lstsq(np.column_stack([DD[:,ok],X]),d[y].to_numpy(float),rcond=None)[0][:ok.sum()];return pd.Series(v,index=[str(a) for a in bi.cat.categories]),bi
T_=pd.DataFrame({y:band(d,y)[0] for y in('amount','ntypes','link')});T_['n']=band(d,'link')[1].value_counts(sort=False).values;print(T_.round(2).to_string())
# dispersal
T=G.plant.dropna();ty=sorted(T.unique());ix={a:i for i,a in enumerate(ty)};mi={a:i for i,a in enumerate(MO)}
p=dd.assign(t=dd.genus.map(T),q=mode(dd.taxon_name,dd.genus)).dropna(subset=['t','q']);z=O.assign(t=O.g.map(T),q=mode(O.acc,O.g)).dropna(subset=['t','q']);n0=O.groupby('island_id').size()
def tab(s):
    a=np.zeros((len(ty),4),int);np.add.at(a,(s.t.map(ix).to_numpy(),s.q.map(mi).to_numpy()),1);return a
pc={k:tab(p[p.l2.isin(k.split('|'))].drop_duplicates('plant_name_id')) for k in M.P3.unique()};W=[]
for i,s in z.groupby('island_id'):
    a=tab(s);n=a.sum();P0=pc[M.P3[i]]
    if n<20 or n/n0[i]<.5 or n>.9*P0.sum():continue
    c=a.sum(1);pp=P0.sum(1)/P0.sum();tv=lambda v:50*np.abs(v/n-pp).sum(-1);u=rng.multivariate_hypergeometric(P0.sum(1),n,size=199);k=np.minimum(a.sum(0),P0.sum(0));st=np.zeros((199,len(ty)),int)
    for h in range(4):
        if k[h]>0:st+=rng.multivariate_hypergeometric(P0[:,h],k[h],size=199)
    # departure left once the island's own mode mix is given: distance to the expectation of the matched draws, minus chance
    e=st.mean(0)/st.sum(1).mean();tm=lambda v:50*np.abs(v/v.sum(-1,keepdims=True)-e).sum(-1);w=[i,tv(c)-tv(u).mean(),tm(c)-tm(st).mean()];W.append(w+list(100*(a.sum(0)/n-P0.sum(0)/P0.sum())))
E=M.join(pd.DataFrame(W,columns=['island_id','plain','matched']+MO).set_index('island_id'),how='inner');E['shrink']=E.plain-E.matched;print('dispersal islands',len(E),'far',int((E.distance_to_continent_km>1000).sum()))
for y in MO:step('B1 share minus mainland',E,y)
a,b,c=[step('B2',E,y) for y in('plain','matched','shrink')]
if a:print('EXPLAINED share',round(1-b[6]/a[6],3));pv=[r[9] for r in ST if r[1].startswith('B1')];print('B1 Holm',dict(zip(MO,multipletests(pv,method='holm')[1].round(4))))
F=pd.DataFrame({y:band(E,y)[0] for y in MO+['plain','matched']});print(F.round(1).to_string())
R_=pd.DataFrame(ST,columns='data test outcome islands far far_blocks step lower upper p'.split());R_.round(4).to_csv(OUT,index=False);pd.set_option('display.width',200);print(R_.round(3).to_string(index=False))
