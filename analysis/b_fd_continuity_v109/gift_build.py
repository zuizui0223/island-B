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
e=e.dropna();e=e[e.area.gt(0)];l=l[l.entity_ID.isin(e.entity_ID)].drop_duplicates('list_ID');print('GIFT islands, all latitudes',len(e),'lists',len(l))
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
M['analysis_regime']=np.select([M.latitude.abs()<=23.5,M.latitude>60,M.latitude>23.5],['tropical','northern_high_latitude','northern_midlatitude'],'southern_extratropical');M['area_km2']=M.area;M['x']=np.log10(M.distance_to_continent_km+1);M['la']=np.log10(M.area);M['ln']=np.log10(M.N);M['climate_pc1']=M.latitude.abs()
M['spatial_block']=(np.floor(M.latitude/10)*100+np.floor(M.longitude/10)).astype(int).astype(str);M['L1']=np.where((M.longitude>130)|(M.longitude<-80),'6','0')
M['twin']=[bool(((hav(a_,b_,gb.island_latitude.to_numpy(),gb.island_longitude.to_numpy())<=30)&(gb.area_km2/s_).between(.8,1.25).to_numpy()).any()) for a_,b_,s_ in zip(M.latitude,M.longitude,M.area)]
ck=[(hav(a_,b_,gb.island_latitude.to_numpy(),gb.island_longitude.to_numpy()).argmin()) for a_,b_ in zip(M.latitude,M.longitude)];print('distance agreement with v101 for twins',np.corrcoef(np.log10(M.distance_to_continent_km[M.twin]+1),np.log10(gb.distance_to_continent_km.to_numpy()[np.array(ck)[M.twin.to_numpy()]]+1))[0,1].round(3))

# files in the layout v105 reads
M.index=M.index.astype(int).astype(str);M.index.name='island_id';lo_=np.radians(M.longitude);M['climate_pc2']=M.latitude**2;M['climate_pc3']=np.sin(lo_);M['climate_pc4']=np.cos(lo_)
nn=pyreadr.read_r(R+'wcvp_names.rda');nn=nn[list(nn)[0]];gf=nn[nn.taxon_status.eq('Accepted')].drop_duplicates('genus').set_index('genus').family
q=nat.assign(island_id=nat.entity_ID.astype(int).astype(str),acc=nat.work_species,origin_status='native');q['wfam']=q.g.map(gf);q=q[q.island_id.isin(M.index)]
q[['island_id','acc','origin_status','wfam']].to_pickle(OUT+'_nat.pkl');pd.to_pickle(dict(m=M,T=T_,gs=GS),OUT+'_m.pkl');print('islands',len(M),'genera',q.g.nunique())
w_=pd.read_csv(av[6],low_memory=False);pd.DataFrame({'accepted_species':w_.accepted_species,'trait_name':'flower_primary_color','normalized_value':'x'}).to_csv(OUT+'_tr.csv',index=False)
