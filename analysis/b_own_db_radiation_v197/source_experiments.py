"""Versioned actual exclusion/open and supplement/open records. Bagout in GloPL
is hand outcrossing of bagged flowers, NOT autonomous reproduction.
"""
import pandas as pd,numpy as np,hashlib,pathlib,json,re,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v193'))
from point_join import exact_points
def name(x):
    v=str(x).replace('_',' ').strip()
    return v if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',v) and v.split()[1] not in ['sp','spp','cf','aff','indet','unknown'] else None
def med(d):
    return d.groupby(['species','study']).value.median().groupby('species').median()
def local(p,d,n):
    q=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)].copy();q['point_id']=np.arange(len(q))
    if len(q)==0:return {}
    x=exact_points(q[['point_id','latitude','longitude']],p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    z=q.merge(x,on='point_id',validate='one_to_one').merge(n,on=['island_id','species'],validate='many_to_one')
    s=z[['island_id','species','genus']].drop_duplicates()
    a=s.groupby('island_id').agg(n=('species','size'),g=('genus','nunique'))
    return {'valid_coordinates':len(q),'island_positive_records':len(x),'native_exact_local_records':len(z),'native_exact_local_species':z.species.nunique(),'native_exact_local_islands':z.island_id.nunique(),'native_exact_local_species_islands':len(s),'islands_3species_2genera':int((a.n.ge(3)&a.g.ge(2)).sum())}
def read_sources(p,s,n):
    r={};values={}
    f=s/'rodger/S3_pc_publish.csv';assert hashlib.sha256(f.read_bytes()).hexdigest()=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
    d=pd.read_csv(f,encoding='latin1');assert len(d)==1528
    d['species']=d['genus.species'].map(name)
    a=np.array([x['auto.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')]);o=np.array([x['open.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0);assert ok.sum()==1504
    d['value']=np.nan;d.loc[ok,'value']=np.clip(a[ok]/o[ok],0,1)
    x=d[d.alien.eq('native')].dropna(subset=['species','study','value']).copy()
    z=med(x);values['exclusion_open']=z
    r['exclusion_open']={'raw_records':len(d),'qualified_native_records':len(x),'species':len(z),'studies':x.study.nunique(),'source_dataset':x['source.dataset'].value_counts().to_dict(),'local':local(p,x,n)}
    # GloPL only true pollen supplementation (not bagged hand outcross).
    f=s/'glopl/GloPL.csv';d=pd.read_csv(f,encoding='latin1',low_memory=False);assert len(d)==2969
    d['species']=d.Species_accepted_names.map(name)
    d['study']=d.DOI.where(d.DOI.notna(),d.Author.astype(str)+'|'+d.Year.astype(str))
    d=d.rename(columns={'Latitude':'latitude','Longitude':'longitude'})
    a=np.array([v['Natural_X_'+v['PL_Effect_Size_Type1']] for v in d.to_dict('records')],dtype=float)
    o=np.array([v['Sup_X_'+v['PL_Effect_Size_Type1']] for v in d.to_dict('records')],dtype=float)
    ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0)&d['PL_Effect_Size_Type2'].eq('Sup').to_numpy()
    # Bounded deficit, zero means no positive deficit in this assay, not no
    # pollinator dependence; no pseudocount or mixing with bagged hand-outcross.
    d['value']=np.nan;d.loc[ok,'value']=np.clip(1-a[ok]/o[ok],0,1)
    x=d.dropna(subset=['species','study','value']).copy()
    v=med(x);values['pollen_deficit']=v
    r['pollen_deficit']={'raw_records':len(d),'qualified_supplement_records':len(x),'species':len(v),'studies':x.study.nunique(),'site_nativeness':'not specified in GloPL; native island roster matched separately','local':local(p,x,n)}
    r['exclusion_open']['species_overlap_supplement']=int(z.index.isin(v.index).sum())
    # Source-specific same measured species common carrier: reduce differences
    # in source taxonomic coverage, do not pool the different experimental quantities.
    common=z.index.intersection(v.index);values['exclusion_common']=z.loc[common];values['deficit_common']=v.loc[common]
    r['exclusion_common']={'species':len(common),'source':'same species as deficit_common'}
    r['deficit_common']={'species':len(common),'source':'same species as exclusion_common'}
    return values,r
