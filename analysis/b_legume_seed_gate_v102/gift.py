"""Part B. argv: build.py arguments (11), cache dir, output csv. Only aggregates are printed or saved."""
import sys,json,time,numpy as np,pandas as pd,requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
A=Path(__file__).resolve().parents[1];av=sys.argv[1:];cache=Path(av[11]);cache.mkdir(exist_ok=True,parents=True);OUT=av[12]
sys.argv=['x']+av[:11];src=(A/'b_legume_arrival_traits_v101/build.py').read_text();exec(src)
gb=m.copy();T_=T;GS=gs
API='https://gift.uni-goettingen.de/api/extended/index2.0.php'
def get(name,**p):
    f=cache/(name+'.json')
    if not f.exists():
        for k in range(5):
            try:
                r=requests.get(API,params=p,timeout=90);r.raise_for_status();r.json();f.write_bytes(r.content);break
            except Exception:
                if k==4:raise
                time.sleep(3*(k+1))
    return pd.DataFrame(json.loads(f.read_text()))
num=lambda d,c:pd.to_numeric(d[c],errors='coerce')
l=get('lists',query='lists');print('list columns',list(l.columns))
for c in('suit_geo','restricted','taxon_ID','native_indicated','natural_indicated','entity_ID','list_ID'):
    if c in l:l[c]=num(l,c)
l=l[l.entity_class.eq('Island')&l.suit_geo.eq(1)&l.restricted.eq(0)&l.taxon_ID.eq(2)&(l.native_indicated.eq(1)|l.subset.eq('native'))]
e=l[['entity_ID']].drop_duplicates()
for q in('area','longitude','latitude'):
    z_=get('env_'+q,query='geoentities_env_misc',envvar=q);z_['entity_ID']=num(z_,'entity_ID');z_[q]=num(z_,q);e=e.merge(z_[['entity_ID',q]].drop_duplicates('entity_ID'),on='entity_ID')
e=e.dropna();e=e[e.latitude.abs().le(23.5)&e.area.gt(0)];l=l[l.entity_ID.isin(e.entity_ID)].drop_duplicates('list_ID');print('tropical GIFT islands',len(e),'lists',len(l))
def take(i):
    try:return get(f'c{int(i)}',query='checklists',listid=int(i),taxonid=2,namesmatched=0)
    except Exception as x:return str(type(x).__name__)
with ThreadPoolExecutor(5) as ex:r_=list(ex.map(take,l.list_ID))
bad=[x for x in r_ if isinstance(x,str)];print('failed',len(bad),'empty',sum((not isinstance(x,str)) and x.empty for x in r_));c=pd.concat([x for x in r_ if not isinstance(x,str) and not x.empty],ignore_index=True);print('checklist columns',list(c.columns))
if 'entity_ID' not in c or c.entity_ID.isna().all():
    c['list_ID']=num(c,'list_ID');c=c.drop(columns=['entity_ID'],errors='ignore').merge(l[['list_ID','entity_ID']],on='list_ID')
c['entity_ID']=num(c,'entity_ID');c['native']=num(c,'native');c['naturalized']=num(c,'naturalized') if 'naturalized' in c else np.nan
sp=c.work_species.fillna('').astype(str);c=c[sp.str.contains(' ')].copy();c['g']=c.work_species.astype(str).str.split().str[0]
nat=c[c.native.eq(1)].drop_duplicates(['entity_ID','work_species']);print('species rows native',len(nat));NN=nat.groupby('entity_ID').size()
M=e.set_index('entity_ID').join(NN.rename('N'),how='inner');M=M[M.N>=50].copy()
nr=[near(a_,b_) for a_,b_ in zip(M.latitude,M.longitude)];M['P1']=[z_[0] for z_ in nr];M['P3']=['|'.join(z_) for z_ in nr]
def km_(la,lo):
    b_=1e9
    for dx in(-360,0,360):
        p_=Point(lo+dx,la)
        for _,i in sorted((q.distance(p_),i) for i,q in enumerate(CG))[:8]:
            z_=nearest_points(CG[i],p_)[0];b_=min(b_,hav(la,lo,z_.y,z_.x))
    return b_
M['distance_to_continent_km']=[km_(a_,b_) for a_,b_ in zip(M.latitude,M.longitude)]
M['analysis_regime']='tropical';M['area_km2']=M.area;M['x']=np.log10(M.distance_to_continent_km+1);M['la']=np.log10(M.area);M['ln']=np.log10(M.N);M['climate_pc1']=M.latitude.abs()
M['spatial_block']=(np.floor(M.latitude/10)*100+np.floor(M.longitude/10)).astype(int).astype(str);M['L1']=np.where((M.longitude>130)|(M.longitude<-80),'6','0')
M['twin']=[bool(((hav(a_,b_,gb.island_latitude.to_numpy(),gb.island_longitude.to_numpy())<=30)&(gb.area_km2/s_).between(.8,1.25).to_numpy()).any()) for a_,b_,s_ in zip(M.latitude,M.longitude,M.area)]
ck=[(hav(a_,b_,gb.island_latitude.to_numpy(),gb.island_longitude.to_numpy()).argmin()) for a_,b_ in zip(M.latitude,M.longitude)];print('distance agreement with v101 for twins',np.corrcoef(np.log10(M.distance_to_continent_km[M.twin]+1),np.log10(gb.distance_to_continent_km.to_numpy()[np.array(ck)[M.twin.to_numpy()]]+1))[0,1].round(3))
leg=set(T_.index);M.index=M.index.astype(int).astype(str);f_=lambda q:q[q.g.isin(leg)].assign(island_id=lambda z_:z_.entity_ID.astype(int).astype(str))[['island_id','g']].drop_duplicates()
nz=c[c.naturalized.eq(1)&~c.native.eq(1)];pd.to_pickle(dict(m=M,gs=GS,T=T_,nat=f_(nat),intr=f_(nz)),str(cache/'q.pkl'))
sys.argv=['x',str(cache/'q.pkl'),OUT];code=(A/'b_legume_arrival_traits_v101/posthoc.py').read_text().split('# POST HOC')[0].replace("PC=[f'climate_pc{i}' for i in range(1,5)]","PC=['climate_pc1']");exec(code)
km=m.distance_to_continent_km
def F_(d,c_,lo=None):
    d=d.copy();d['far']=(d.i.map(km)>c_)*1.;return d
print('islands by distance',pd.cut(km,[-1,300,1000,2000,1e5]).value_counts(sort=False).to_dict(),'far cells',m[km>1000].spatial_block.nunique(),'twins',int(m.twin.sum()),'far without twin',int((~m.twin&(km>1000)).sum()))
d=table('tropical');print('genera',d.g.nunique(),'rows',len(d));B=F_(d,1000)
rec('GIFT PRIMARY >1000 km',B,['seed'],'single')
for t in('sea','height','nod','uniq'):rec('GIFT >1000 km',B,[t],'single')
rec('GIFT >1000 km',B,TR,'joint')
for z_ in(500,750,1500,2000):rec(f'GIFT >{z_} km',F_(d,z_),['seed'],'single')
k0=m;s0=Q
def sub(lab,mask):
    global m
    m=k0[mask]
    if (m.distance_to_continent_km>1000).sum()>=8 and m[m.distance_to_continent_km>1000].spatial_block.nunique()>=4:
        rec(lab+f' ({int((m.distance_to_continent_km>1000).sum())} far)',F_(table('tropical'),1000),['seed'],'single')
    else:print(lab,'too few far islands',int((m.distance_to_continent_km>1000).sum()))
    m=k0
sub('GIFT, no v101 twin',~k0.twin);sub('GIFT, no Pacific',k0.L1.ne('6'));sub('GIFT, Pacific only',k0.L1.eq('6'))
if len(Q['intr'])>50:
    try:
        w=F_(table('tropical','intr'),1000);print('naturalized genera',w.g.nunique());rec('GIFT naturalized >1000 km',w,['seed'],'single');rec('GIFT naturalized >1000 km',w,TR,'joint')
    except Exception as x:print('naturalized model failed',x)
R=pd.DataFrame(O,columns='panel model trait islands genera estimate lower upper p mde80'.split());R.round(4).to_csv(OUT,index=False);pd.set_option('display.width',200);print(R.round(3).to_string(index=False))
# best-fitting cut
def dev(dd):
    G=pd.get_dummies(dd.g,dtype=float);C=dd[['x','la','ln','climate_pc1','size']].copy();C['sx']=dd['size']*dd.x;C['far']=dd.far;C['sf']=dd['size']*dd.far;C['k']=dd.seed*dd.far;C['kl']=dd.seed*dd.la;C['kc']=dd.seed*dd.climate_pc1;X=np.column_stack([C,G]);y=dd.y.to_numpy();b=np.zeros(X.shape[1]);L=np.r_[np.full(C.shape[1],1e-6),np.full(G.shape[1],1e-3)]
    for _ in range(50):
        p=1/(1+np.exp(-np.clip(X@b,-30,30)));s=np.linalg.solve((X*(p*(1-p))[:,None]).T@X+np.diag(L),X.T@(y-p)-L*b);b+=s
        if abs(s).max()<1e-7:break
    p=np.clip(1/(1+np.exp(-X@b)),1e-12,1-1e-12);return -2*(y*np.log(p)+(1-y)*np.log(1-p)).sum()
cu=[c_ for c_ in(100,200,300,400,500,650,800,1000,1250,1500,1750,2000,2500,3000) if 8<=(km>c_).sum()<=len(km)-8];dv=pd.Series({c_:dev(F_(d,c_)) for c_ in cu});print('deviance above best, by cut',(dv-dv.min()).round(1).to_dict())
B['heavy']=np.where(B.seed>B.drop_duplicates('g').seed.median(),'heavy','light');B['s']=np.where(((T0.reindex(B.g).sea.to_numpy()<.2)&(T0.reindex(B.g).drift.to_numpy()==0)),'not sea','sea');B['band']=pd.cut(B.i.map(km),[-1,300,1000,2000,1e5],labels=['<300','300-1000','1000-2000','>2000'])
print((100*B.groupby(['s','heavy','band'],observed=True).y.mean().unstack()).round(1).assign(genera=B.groupby(['s','heavy']).g.nunique()).to_string())
