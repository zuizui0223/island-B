"""argv: build.py arguments (11), bee folder, output csv. Aggregates only."""
import sys,importlib.util,numpy as np,pandas as pd,geopandas as gpd,scipy.sparse as sp
from pathlib import Path
from scipy.stats import t as td
from shapely import make_valid
AN=Path(__file__).resolve().parents[1];av=sys.argv[1:];sys.argv=['x']+av[:11];exec((AN/'b_legume_arrival_traits_v101/build.py').read_text().split("na=Q['nat']")[0])
M=m.copy();T_=T;BF=Path(av[11]);OUT=av[12]
s_=importlib.util.spec_from_file_location('v66',AN/'b_legume_bees_v66/run.py');v=importlib.util.module_from_spec(s_);s_.loader.exec_module(v)
fp=lambda n:next(p for p in BF.rglob(n) if '__MACOSX' not in str(p))
g=gpd.read_file(fp('islands.shp'));g=g[g.geometry.notna()].copy();g.geometry=g.geometry.map(make_valid);g['sid']=v.sid(g.OBJECTID_1);g=g[~g.sid.duplicated(keep=False)];g['ba']=g.to_crs(6933).area/1e6;g=g.to_crs(4326)
pt=gpd.GeoDataFrame(M[['area_km2']],geometry=gpd.points_from_xy(M.island_longitude,M.island_latitude),crs=4326);j_=gpd.sjoin(pt,g[['sid','ba','geometry']],predicate='within').reset_index();j_=j_[(j_.area_km2/j_.ba).between(.8,1.25)];j_=j_[~j_.island_id.duplicated(keep=False)&~j_.sid.duplicated(keep=False)].set_index('island_id').sid
M=M.join(j_,how='inner');s=v.read(fp('islandspecieslist.csv'));t=v.read(fp('model_table.csv'));t['sid']=v.sid(t.OBJECTID_1);t=t.drop_duplicates('sid').set_index('sid')[['n_records']].apply(pd.to_numeric,errors='coerce')
M=M.join(v.bees(s),on='sid').join(v.bees(s,False).add_suffix('_strict'),on='sid').join(t,on='sid');bc=['all','large','bombus','xylocopa'];bc+=[x+'_strict' for x in bc];M[bc]=M[bc].fillna(0);M=M[M.n_records.ge(10)];M['lr']=np.log10(M.n_records)
for s1 in('','_strict'):
    for k_ in('large','bombus','xylocopa'):M['B_'+k_+s1]=np.log2(M[k_+s1]+1)
    M['O'+s1]=np.log2(M['all'+s1]-M['large'+s1]+1)
M['B_any']=(M.large>0)*1.
# plant genera of all families
w=pd.read_csv(wang,low_memory=False).drop_duplicates('accepted_species');w['g']=w.accepted_species.str.split().str[0];w['b']=w.raw_symmetry.map({'BiSymmetry':1.,'RadSymmetry':0.});y=w.dropna(subset=['b']).groupby('g').agg(b=('b','mean'),fam=('family','first'))
WF=set('Poaceae Cyperaceae Juncaceae Typhaceae Restionaceae Fagaceae Betulaceae Juglandaceae Casuarinaceae Myricaceae Urticaceae Moraceae Cannabaceae Ulmaceae Amaranthaceae Chenopodiaceae Pandanaceae Potamogetonaceae Ruppiaceae Zosteraceae Juncaginaceae Haloragaceae Euphorbiaceae Plantaginaceae Polygonaceae Ceratophyllaceae Hydrocharitaceae Cymodoceaceae Salicaceae Platanaceae Buxaceae Coriariaceae Datiscaceae Eriocaulaceae'.split())
CON=set('Aconitum Delphinium Pedicularis Rhinanthus Melampyrum Digitalis Impatiens Galeopsis Gentiana'.split())
nm=pyreadr.read_r(R+'wcvp_names.rda');nm=nm[list(nm)[0]];dd=pyreadr.read_r(R+'wcvp_distributions.rda');dd=dd[list(dd)[0]];nm=nm[nm.taxon_rank.eq('Species')&nm.taxon_status.eq('Accepted')][['plant_name_id','genus']].dropna()
for c_ in['introduced','extinct','location_doubtful']:dd=dd[dd[c_].astype(float).eq(0)]
nm['plant_name_id']=nm.plant_name_id.astype(float);dd=dd.assign(plant_name_id=dd.plant_name_id.astype(float)).merge(nm,on='plant_name_id').dropna(subset=['area_code_l3']);dd['l2']=dd.area_code_l3.map(l2);PG=dd.groupby('l2').genus.agg(set).to_dict()
o=o[o.origin_status.eq('native')&o.acc.notna()&o.island_id.isin(M.index)].copy();o['g']=o.acc.str.split().str[0];o=o[['island_id','g']].drop_duplicates()
def grp(k):
    r=y[~y.fam.isin(WF)|y.index.isin(CON)]
    return {'keel':set(r.index[(r.b>=.9)&r.fam.eq('Fabaceae')]),'legrad':set(r.index[(r.b<=.1)&r.fam.eq('Fabaceae')]),'radial':set(r.index[(r.b<=.1)&r.fam.ne('Fabaceae')])-CON,'control':CON,'otherbil':set(r.index[(r.b>=.9)&r.fam.ne('Fabaceae')])-CON}[k]
RR=[]
def go(lab,rg,a,b,bee='B_large',oth='O',lev=.05):
    q=M[M.analysis_regime.eq(rg)];pr=o[o.island_id.isin(q.index)];c=pr.g.value_counts();A,B_=grp(a),grp(b);ok={x for x in A|B_ if c.get(x,0)>=5};P=set(zip(pr.island_id,pr.g));rows=[]
    for i,r in q.iterrows():
        pool=set().union(*(PG.get(z,set()) for z in r.P3.split('|')))&ok;rows+=[(i,x,(i,x) in P) for x in pool]
    f=pd.DataFrame(rows,columns=['i','g','y']);f['y']=f.y*1.;n=f.groupby('g').y.agg(['sum','mean']);f=f[f.g.isin(n.index[(n['sum']>=5)&(n['mean']<1)])];h=f.groupby('i').y.agg(['sum','mean']);f=f[f.i.isin(h.index[(h['sum']>0)&(h['mean']<1)])].reset_index(drop=True)
    f['t']=f.g.isin(A)*1.;ng,nr_=f[f.t>0].g.nunique(),f[f.t==0].g.nunique();ni=f.i.nunique();z=q.loc[f.i];cols=[bee,oth,'x','la','ln','climate_pc1','climate_pc2','lr'];D=z[cols].reset_index(drop=True);u=q.loc[f.i.unique(),cols];D=(D-u.mean())/u.std();D[bee]=z[bee].to_numpy()-u[bee].mean();D=D.mul(f.t,axis=0)
    if ng<5 or ni<40:print(lab,rg,'support fails',ng,ni);return
    ic=pd.factorize(f.i)[0];gc=pd.factorize(f.g)[0];N=len(f);X=sp.hstack([sp.csr_matrix(D.to_numpy()),sp.csr_matrix((np.ones(N),(np.arange(N),gc))),sp.csr_matrix((np.ones(N),(np.arange(N),ic)))]).tocsr();Y=f.y.to_numpy();L=np.r_[np.full(len(cols),1e-6),np.full(X.shape[1]-len(cols),1e-2)];be=np.zeros(X.shape[1])
    for _ in range(60):
        p=1/(1+np.exp(-np.clip(X@be,-30,30)));H=(X.T@sp.diags(p*(1-p))@X).toarray()+np.diag(L);st=np.linalg.solve(H,X.T@(Y-p)-L*be);be+=st
        if abs(st).max()<1e-7:break
    p=1/(1+np.exp(-np.clip(X@be,-30,30)));Hi=np.linalg.inv((X.T@sp.diags(p*(1-p))@X).toarray()+np.diag(L));U=sp.diags(Y-p)@X
    def meat(k_):
        k_=pd.factorize(k_)[0];S=(sp.csr_matrix((np.ones(N),(k_,np.arange(N))))@U).toarray();return S.T@S*len(S)/(len(S)-1)
    bl=z.spatial_block.astype(str).to_numpy();mg,mb=meat(f.g),meat(bl);V=Hi@(mg+mb-meat(f.g.astype(str).to_numpy()+'|'+bl))@Hi;se=np.sqrt(max(V[0,0],(Hi@mg@Hi)[0,0],(Hi@mb@Hi)[0,0]));df=min(ng,len(set(bl)))-1;q_=td.ppf(1-lev/2,df);k_=pd.qcut(z[bee].rank(method='first'),4,labels=False).to_numpy();ra=lambda s2:(100*f.y[(f.t==1)&(k_==s2)].mean())
    RR.append([lab,rg,bee,ni,len(set(bl)),ng,nr_,be[0],be[0]-q_*se,be[0]+q_*se,1-lev,2.8*se])
NM,TP='northern_midlatitude','tropical'
print('islands',M.analysis_regime.value_counts().to_dict(),'without large bees',M[M.large.eq(0)].analysis_regime.value_counts().to_dict(),'without Bombus',M[M.bombus.eq(0)].analysis_regime.value_counts().to_dict())
go('POSITIVE CONTROL',NM,'control','radial','B_bombus')
for rg in(NM,TP):go('PRIMARY keel legumes v radial genera',rg,'keel','radial',lev=.025)
for rg in(NM,TP):
    go('Bombus' if rg==NM else 'Xylocopa',rg,'keel','radial','B_bombus' if rg==NM else 'B_xylocopa');go('any large bee',rg,'keel','radial','B_any');go('strict records',rg,'keel','radial','B_large_strict','O_strict');go('keel v radial legumes',rg,'keel','legrad');go('other bilateral genera',rg,'otherbil','radial')
go('control, large bees',NM,'control','radial','B_large');go('Xylocopa north',NM,'keel','radial','B_xylocopa')
R=pd.DataFrame(RR,columns='test region bee islands blocks genera comparators estimate lower upper level mde80'.split());R.round(4).to_csv(OUT,index=False);pd.set_option('display.width',220);print('V103');print(R.round(3).to_string(index=False))
