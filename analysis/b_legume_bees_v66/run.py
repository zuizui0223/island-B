"""v66: see PROTOCOL.md. Prints and writes aggregates only."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
LARGE=set("bombus xylocopa anthophora habropoda amegilla eucera tetralonia tetraloniella centris epicharis eulaema eufriesea".split())
CUCKOO={'bombus '+x for x in "vestalis bohemicus campestris barbutellus rupestris sylvestris norvegicus maxillosus perezi quadricolor flavidus fernaldae citrinus insularis suckleyi variabilis ashtoni".split()}
PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4'];BASE=['li','la','ln','lr']+PCS
def read(p):
    for e in ('utf-8-sig','latin-1'):
        try:return pd.read_csv(p,dtype=str,encoding=e)
        except UnicodeDecodeError:pass
def sid(s):return s.astype(str).str.strip().str.replace(r'\.0+$','',regex=True)
def bees(c,uncertain=True):
    c=c.assign(sid=sid(c.OBJECTID_1),t=c.Corrected.astype(str).str.lower().str.split().str.join(' '))
    c=c[c.t.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')&c.NonNative.astype(str).str.strip().isin(['0','0.0'])]
    if not uncertain:c=c[c.Uncertain.astype(str).str.strip().isin(['0','0.0'])]
    c=c.drop_duplicates(['sid','t']);g=c.t.str.split().str[0]
    f=pd.DataFrame({'sid':c.sid,'all':1,'large':(g.isin(LARGE)&~c.t.isin(CUCKOO)).astype(int),'bombus':((g=='bombus')&~c.t.isin(CUCKOO)).astype(int),'xylocopa':(g=='xylocopa').astype(int)})
    return f.groupby('sid').sum()
def fit(d,y,x,extra=(),level=.05):
    v=[x,*extra,*BASE];X=(d[v]-d[v].mean())/d[v].std(ddof=0);X[x]=d[x]-d[x].mean();X=sm.add_constant(X);k=pd.factorize(d.spatial_block)[0]
    r=sm.OLS(d[y],X).fit(cov_type='cluster',cov_kwds={'groups':k},use_t=True);lo,hi=r.conf_int(level).loc[x]
    R2=sm.OLS(X[x],X.drop(columns=[x])).fit().rsquared;L=[]
    for b in np.unique(k):
        z=X[k!=b]
        if np.linalg.matrix_rank(z)==z.shape[1]:L.append(sm.OLS(d[y][k!=b],z).fit().params[x])
    return dict(islands=len(d),blocks=int(k.max()+1),estimate=r.params[x],lower=lo,upper=hi,vif=1/(1-R2),loo_min=min(L),loo_max=max(L))
def analyse(d):
    rows=[]
    for reg in ['northern_midlatitude','tropical']:
        for un in (True,False):
            s='' if un else '_strict';q=d[d.analysis_regime.eq(reg)&d['all'+s].ge(1)].copy()
            for k in ['all','large','bombus','xylocopa']:q['l_'+k]=np.log2(q[k+s]+1)
            q['l_other']=np.log2(q['all'+s]-q['large'+s]+1);q['hasB']=q['bombus'+s].gt(0).astype(float)
            def add(n,z,y,x,ex,lev):
                ok=len(z)>=50 and z.spatial_block.nunique()>=10 and z[x].nunique()>1
                rows.append(dict(region=reg,uncertain_kept=un,test=n,outcome=y,**(fit(z,y,x,ex,lev) if ok else dict(islands=len(z),blocks=z.spatial_block.nunique())),status='fit' if ok else 'not testable'))
            for y in ['legume','aster']:
                add('P1 large bees, other bees held',q,y,'l_large',['l_other'],.025)
                add('large bees alone',q,y,'l_large',[],.05);add('all bees',q,y,'l_all',[],.05)
                add('Bombus species, other bees held',q,y,'l_bombus',['l_other'],.05);add('Xylocopa species, other bees held',q,y,'l_xylocopa',['l_other'],.05)
            z=q[q.Cov.ge(.8)];g=z.groupby('hasB').spatial_block.agg(['size','nunique']).reindex([0.,1.]).fillna(0)
            if (g['size']>=10).all() and (g['nunique']>=5).all():add('P2 Bombus recorded, all bees held',z,'legume','hasB',['l_all'],.025)
            else:rows.append(dict(region=reg,uncertain_kept=un,test='P2 Bombus recorded, all bees held',outcome='legume',islands=len(z),blocks=z.spatial_block.nunique(),status='not testable: without/with %d/%d islands, %d/%d blocks'%(g['size'][0],g['size'][1],g['nunique'][0],g['nunique'][1])))
    return pd.DataFrame(rows)
def selftest():
    r=np.random.default_rng(1);n=160;d=pd.DataFrame({k:r.normal(size=n) for k in BASE});d['spatial_block']=np.repeat(np.arange(20),8);d['analysis_regime']='northern_midlatitude';d['Cov']=.9
    d['large']=r.poisson(3,n);d['bombus']=r.binomial(1,.5,n);d['xylocopa']=r.binomial(1,.5,n);d['all']=d.large+2+r.poisson(20,n)
    for k in ['all','large','bombus','xylocopa']:d[k+'_strict']=d[k]
    d['legume']=5+2*np.log2(d.large+1)+r.normal(size=n)*.3;d['aster']=r.normal(size=n);x=analyse(d);p=x[x.test.str.startswith('P1')&x.uncertain_kept&x.region.eq('northern_midlatitude')].set_index('outcome')
    assert abs(p.estimate['legume']-2)<.2 and p.lower['aster']<0<p.upper['aster'];k=bees(pd.DataFrame({'OBJECTID_1':['1']*4,'Corrected':['Bombus terrestris','Bombus vestalis','Apis mellifera','Xylocopa sp.'],'NonNative':['0','0','1','0'],'Uncertain':['0']*4}));assert k.loc['1'].tolist()==[2,1,1,0];print('SELFTEST PASS')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--selftest',action='store_true')
    for x in ['native','geography','islands','bees','output']:ap.add_argument('--'+x,type=Path)
    A=ap.parse_args()
    if A.selftest:return selftest()
    import geopandas as gpd
    from shapely import make_valid
    f=lambda n:next(p for p in A.bees.rglob(n) if '__MACOSX' not in str(p))
    o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')&o.acc.notna()].drop_duplicates(['island_id','acc']);k=o.groupby('island_id').wfam
    P=pd.DataFrame({'N':k.size(),'legume':100*k.apply(lambda x:x.eq('Fabaceae').mean()),'aster':100*k.apply(lambda x:x.eq('Asteraceae').mean())})
    m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id');m=m.join(c,how='inner').dropna().join(P,how='inner')
    g=gpd.read_file(f('islands.shp'));g=g[g.geometry.notna()].copy();g.geometry=g.geometry.map(make_valid);g['sid']=sid(g.OBJECTID_1);g=g[~g.sid.duplicated(keep=False)];g['bee_area']=g.to_crs(6933).area/1e6;g=g.to_crs(4326)
    pt=gpd.GeoDataFrame(m[['area_km2']],geometry=gpd.points_from_xy(m.island_longitude,m.island_latitude),crs=4326);j=gpd.sjoin(pt,g[['sid','bee_area','geometry']],predicate='within').reset_index();j=j[(j.area_km2/j.bee_area).between(.8,1.25)]
    j=j[~j.island_id.duplicated(keep=False)&~j.sid.duplicated(keep=False)].set_index('island_id').sid;d=m.join(j,how='inner')
    s=read(f('islandspecieslist.csv'));t=read(f('model_table.csv'));t['sid']=sid(t.OBJECTID_1);t=t.drop_duplicates('sid').set_index('sid')[['n_records','Cov']].apply(pd.to_numeric,errors='coerce')
    d=d.join(bees(s),on='sid').join(bees(s,False).add_suffix('_strict'),on='sid').join(t,on='sid');bc=['all','large','bombus','xylocopa'];bc+=[x+'_strict' for x in bc];d[bc]=d[bc].fillna(0)
    print('matched',len(d),d.analysis_regime.value_counts().to_dict());d=d[(d.N>=30)&d.n_records.ge(10)&d.area_km2.gt(0)].copy()
    d['li']=np.log10(d.distance_to_continent_km+1);d['la']=np.log10(d.area_km2);d['ln']=np.log10(d.N);d['lr']=np.log10(d.n_records);d=d.dropna(subset=BASE)
    print('eligible',d.analysis_regime.value_counts().to_dict());q=d[d.analysis_regime.isin(['northern_midlatitude','tropical'])];print(q.assign(noB=q.bombus.eq(0),noX=q.xylocopa.eq(0),noL=q.large.eq(0)).groupby('analysis_regime')[['noB','noX','noL']].agg(['sum']).to_string());print(q.groupby(['analysis_regime',q.bombus.gt(0),q.xylocopa.gt(0)]).legume.agg(['size','median']).round(2).to_string())
    r=analyse(d);r.round(4).to_csv(A.output,index=False);pd.set_option('display.width',260);print('V66RESULT');print(r.round(3).to_csv(index=False))
if __name__=='__main__':main()
