"""Continuous floral trait divergence & directional trait matching.
Published reward/field sources separate from NLP botanical-description values.
Fixed strict endemic congener pairs; broad observed congeners separately."""
import sys,pathlib,gzip,json,re,zipfile,io
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v199'))
import join as j
from paired_excess import model
P=j.P;S=P/'v200_sources';E=P/'v200_extra';O=P/'v200_owner';O.mkdir(exist_ok=True)
K=['island_id','genus','block'];I=['island_id','genus','sa','sb']
def range_value(d,axis):
    def mm(s):return pd.to_numeric(s.astype(str).str.extract(r'^\s*(\d+(?:\.\d+)?)\s*cm\s*$',expand=False),errors='coerce')*10
    a=mm(d[axis+' min. '+('length' if axis in ['corolla tube','spur'] else 'width')+' [cm]'])
    b=mm(d[axis+' max. '+('length' if axis in ['corolla tube','spur'] else 'width')+' [cm]'])
    return np.sqrt(a*b).where(a.gt(0)&b.ge(a)&b.le(500)&(b/a).le(10))
def named(s):return j.names(s.astype(str).str.replace('_',' ',regex=False))
def get_traits():
    F={};source={}
    n,l,reg,_=j.network(P);native=set(n.species)
    a=pd.read_csv(S/'nhm_github/combined.csv',low_memory=False);assert len(a)==59369
    a['species']=named(a.taxon)
    for axis,tag in [('corolla tube','nhm_tube'),('petal','nhm_petal_width'),('spur','nhm_spur')]:
        a['value']=range_value(a,axis);q=a[a.detected.eq(True)&a.species.notna()&a.value.notna()][['species','value']].drop_duplicates();q=q[~q.species.duplicated(keep=False)]
        F[tag]=q.set_index('species').value
    q=pd.read_csv(S/'rewards/Flower_trait_lookup.csv',encoding='latin1',low_memory=False);q['species']=named(q.Species);q['value']=pd.to_numeric(q.Tube_length,errors='coerce')
    q=q[q.species.notna()&q.Source.notna()&q.value.between(.01,500)]
    F['literature_tube']=q.groupby(['species','Source']).value.median().groupby('species').median()
    F['dalsgaard_tube']=q[q.Source.str.contains('Dalsgaard et al., 2021',regex=False)].groupby('species').value.median()
    a=pd.read_csv(S/'rewards/Nectar_dataset.csv',encoding='latin1');a['species']=named(a.Species);a['value']=pd.to_numeric(a['Nectar.microg.per.day'],errors='coerce')
    a=a[a.species.notna()&a.Source.notna()&a.value.gt(0)];F['nectar_daily_sugar']=a.groupby(['species','Source']).value.median().groupby('species').median()
    a=pd.read_csv(S/'rewards/Pollen_dataset_no_duplicates.csv');a['species']=named(a.Species);a=a[a.species.notna()&a.log10Pollen.between(0,12)]
    F['pollen_per_flower']=10**a.groupby('species').log10Pollen.median()
    for k,x in F.items():source[k]=dict(named_species=len(x),native_species=int(x.index.isin(native).sum()))
    both=pd.concat([F['nhm_tube'].rename('a'),F['literature_tube'].rename('b')],axis=1).dropna();source['tube_concordance']=dict(overlap=len(both),native_overlap=int(both.index.isin(native).sum()),log_pearson=float(np.log(both).corr().iloc[0,1]),median_absolute_log_ratio=float(np.log(both.a/both.b).abs().median()))
    return F,source
def cov(z):return dict(pairs=len(z),units=len(z[K].drop_duplicates()),geographic_pairs=z.island_id.nunique(),genera=z.genus.nunique(),blocks=z.block.nunique())
def main():
    F,source=get_traits()
    # Optional additional source-backed tables written by extra.py with
    # documented, commensurate measurement units. No overwriting NHM.
    if (O/'extra_flower_traits.csv.gz').exists():
        e=pd.read_csv(O/'extra_flower_traits.csv.gz')
        for k,q in e.groupby('axis'):
            F[k]=q.set_index('species').value
            source[k]=dict(named_species=len(q),native_species=int(q.native.sum()))
    d=pd.read_csv(P/'v199_owner/pairs.csv.gz',low_memory=False);assert d.strict.sum()==19585
    d=d[~d.conspecific].copy()
    v=pd.read_csv(O/'primary_combined_tongue_pairs.csv.gz',low_memory=False)
    v=v[~v.conspecific].copy();v['scaled_excess2']=v.excess2/np.sqrt(v.bee_fd.where(v.bee_fd.gt(1e-8)));v['scaled_excess3']=v.excess3/np.sqrt(v.bee_fd.where(v.bee_fd.gt(1e-8)))
    p=v[I+['bee_fd','shift','shift_excess','pool_shift','min_morph','morph_degree','pool_measured_log','energy2','energy3','excess2','excess3','scaled_excess2','scaled_excess3']]
    d=d.merge(p,on=I,how='left',validate='one_to_one')
    results={};mom={};support={}
    def fit(k,q,y,tt,focus,within=False):
        q=q.dropna(subset=[y]+tt).groupby(K)[[y]+tt].mean().reset_index()
        if within:
            q=q[q.groupby('genus').island_id.transform('size').gt(1)].copy()
            for c in [y]+tt:q[c]=q[c]-q.groupby('genus')[c].transform('mean')
        a,b=model(q,y,tt,focus);results[k]=a
        if b is not None:mom[k]=b
    for k,x in F.items():
        z=d[d.sa.isin(x.index)&d.sb.isin(x.index)].copy()
        z['delta']=np.log(z.sb.map(x))-np.log(z.sa.map(x));z['distance']=z.delta.abs()
        z.to_csv(O/f'flower_{k}_pairs.csv.gz',index=False)
        for typ,q in [('strict',z[z.strict]),('all',z),('observed_guild',z[z.rare2.notna()]),('observed_tongue',z[z.energy2.notna()])]:
            tag=k+'/'+typ;support[tag]=dict(cov(q),different=int(q.distance.gt(1e-8).sum()),median_distance=float(q.distance.median()) if len(q) else None,guild_m2=int(q.rare2.notna().sum()),tongue_m2=int(q.energy2.notna().sum()),tongue_m3=int(q.energy3.notna().sum()))
            if not len(q):continue
            base=['fd','pool_turnover','log_distance','pool_log_visitors']
            geo=['area','outer_gap','nearest_island','fragment','climate_heterogeneity']
            b=['bee_fd','log_distance','pool_measured_log','morph_degree']
            if typ in ['strict','all']:
                for spec,tt in [('fd',['fd']),('adjusted',base),('geography',base+geo),('bee_fd',['bee_fd','log_distance','pool_measured_log']),('bee_fd_terrain',['bee_fd','log_distance','pool_measured_log','fragment','climate_heterogeneity'])]:
                    fit(tag+'/'+spec,q,'distance',tt,['fd','bee_fd','mean'])
                fit(tag+'/within_genus',q,'distance',base,['fd'],True)
                # Joint channel effects, explicitly standardized on pair-genus units.
                q=q.copy();u=q.groupby(K)[['fd','local_backup','autofertility']].mean().reset_index()
                for a,c in [('fd','local_backup'),('fd','autofertility')]:
                    t=u.dropna(subset=[a,c]);wt=1/t.groupby('island_id').island_id.transform('size')
                    def std(s):
                        if not len(t):return pd.Series(np.nan,index=q.index)
                        mu=np.average(t[s],weights=wt);sd=np.sqrt(np.average((t[s]-mu)**2,weights=wt));return (q[s]-mu)/sd if sd>1e-9 else np.nan
                    q['fd_'+c]=std(a)*std(c)
                fit(tag+'/channels',q,'distance',base+['local_backup','fd_local_backup','autofertility','fd_autofertility'],['fd','fd_local_backup','fd_autofertility'])
            if typ=='observed_guild':
                for m in [2,3]:
                    w=q[q['rare'+str(m)].notna()].copy();w['niche']=w['rare'+str(m)]-w['poolrare'+str(m)]
                    fit(tag+f'/guild{m}',w,'niche',base+['log_degree','distance'],['distance','fd'])
            if typ=='observed_tongue':
                for m in [2,3]:
                    w=q[q['energy'+str(m)].notna()].copy()
                    for resp,terms in [('shift',['delta','pool_shift']),('shift_excess',['delta','bee_fd','log_distance','pool_measured_log','morph_degree']),('excess'+str(m),b+['distance']),('scaled_excess'+str(m),b+['distance'])]:
                        fit(tag+f'/{m}/{resp}',w,resp,terms,['delta','distance','bee_fd'])
        # Local macro carrier: observed >=2 measured bee identities per plant species,
        # matched to nonfocal local availability and aggregated island x genus.
        for axis in ['tongue','itd']:
            q=pd.read_csv(O/f'local_{axis}.csv.gz');q=q[q.species.isin(x.index)].copy();q['trait']=np.log(q.species.map(x));q['log_morph_degree']=np.log1p(q.min_morph);q['log_pool_n']=np.log1p(q.pool_n)
            tag=k+'/local_'+axis;support[tag]=dict(cov(q),species=q.species.nunique())
            for spec,resp,terms,within in [('raw','mean_visitor',['trait','mean_pool'],False),('relative','residual',['trait','bee_fd','log_morph_degree','log_pool_n'],False),('within_genus','residual',['trait','bee_fd','log_morph_degree','log_pool_n'],True)]:
                fit(tag+'/'+spec,q,resp,terms,['trait','bee_fd'],within)
    out=dict(receipt=source,support=support,results=results,moments=mom)
    (O/'flower_results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print(source,flush=True);print('fits',len(mom),flush=True)
if __name__=='__main__':main()
