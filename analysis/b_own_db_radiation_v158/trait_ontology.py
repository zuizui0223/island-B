"""Source-native reproductive traits missing from legacy target vocabulary.
Use exact accepted species, source-backed species-direct medium/high confidence,
nonempty source URL and record ID. No genus imputation and no conversion of
broad biotic mode to specialized guild. Conflicts omitted, not voted away.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import pandas as pd,numpy as np
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v157'))
from joint_replay import load_centroids,model,f,j,v,KEYS
from seal import decrypt
from globi_source import ident
FIELDS={
 'sex_system':{'hermaphroditic','monoecious','dioecious','gynodioecious','androdioecious'},
 'pollen_vector_mode':{'biotic','abiotic_wind','mixed'},
 'pollination_functional_guild':{'mixed_or_generalist','wind_water','other_bees','flies','beetles_wasps_ants','birds','butterflies','moths','bats','self_only'},
 'autonomous_selfing_capacity':{'autonomous','absent','mixed_or_variable'},
 'floral_symmetry':{'actinomorphic','zygomorphic','asymmetric'},
 'mating_system':{'predominantly_outcrossing','mixed_mating','predominantly_selfing','obligate_selfing'},
 'self_incompatibility':{'SC','SI','mixed_or_variable'},
 'floral_form':{'bilabiate','tubular','open_radial','funnel_trumpet','bell_campanulate','salverform','urn_urceolate'},
 'flower_primary_color':{'white','yellow_orange','green_brown_inconspicuous','blue_purple','red_pink'},
}
def norm(k,x):
    if not isinstance(x,str):return None
    x=x.strip()
    try:y=json.loads(x) if x.startswith('[') else [x]
    except ValueError:return None
    if not isinstance(y,list) or not y or not all(isinstance(c,str) and c in FIELDS[k] for c in y):return None
    return tuple(sorted(set(y)))
def source_traits(path):
    parts=[]
    cols=['accepted_species','name_match_method','trait_name','standardized_value','candidate_kind','evidence_scope','confidence','source_record_id','source_url','source_name','source_reliability']
    with zipfile.ZipFile(path) as z:
        for n in z.namelist():
            if n.endswith(('trait_candidates.csv','trait_candidates.csv.gz')):
                d=pd.read_csv(z.open(n),compression='gzip' if n.endswith('.gz') else None,usecols=cols,low_memory=False)
                parts.append(d)
    d=pd.concat(parts,ignore_index=True)
    d=d[d.trait_name.isin(FIELDS)&d.name_match_method.eq('accepted_name_exact')&d.candidate_kind.eq('source_backed')&d.evidence_scope.eq('species_direct')&d.confidence.isin(['medium','high'])&d.source_record_id.notna()&d.source_url.notna()&d.source_reliability.str.startswith(('A_','B_'),na=False)].copy()
    d['norm']=[norm(k,x) for k,x in zip(d.trait_name,d.standardized_value)]
    d=d[d.norm.notna()];a=d.groupby(['accepted_species','trait_name']).norm.agg(lambda x:x.iloc[0] if len(set(x))==1 else None)
    stat={k:{'source_rows':len(t),'species_with_any':int(t.accepted_species.nunique()),'unambiguous_species':int(a.xs(k,level=1).notna().sum()) if k in a.index.get_level_values(1) else 0,'source_databases':int(t.source_name.nunique())} for k,t in d.groupby('trait_name')}
    return a.unstack().reindex(columns=list(FIELDS)),stat

def globi_portfolios(a,known,kind):
    # Either authenticated earlier coordinate-bearing complete source scan, or
    # newly recovered all positive species-level records with and without coordinates.
    with zipfile.ZipFile(a.flower_archive) as z:
        r=json.loads(z.read('receipt.json'))
        member='species_claims.sealed' if 'species_claims.sealed'in z.namelist() else 'source_summary.sealed'
        e=z.read(member);assert hashlib.sha256(e).hexdigest()==r['sealed_sha256']
    assert r['complete_scan'] and r['source_rows']['raw_rows']==24577183 and r['archive_sha256']=='095e57398420d1e0746e61233c796beedcfb8e03bd0c6a732aa17ae62043bd17'
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    with zipfile.ZipFile(io.BytesIO(decrypt(e,key))) as z:
        d=pd.read_csv(z.open('species_claims.csv' if member=='species_claims.sealed' else 'globi_positive_site_claims.csv'),keep_default_na=False)
    assert len(d)==r.get('distinct_cited_claims',r.get('distinct_cited_positive_site_link_claims'))
    # No geography transfer; join only exact plant identity and own genus.
    x=known[['species','genus']].drop_duplicates().copy();x['plant_key']=[ident('plant',s) for s in x.species];assert x.plant_key.is_unique
    d=d.merge(x,on='plant_key',validate='many_to_one');d=d[d.plant_genus.eq(d.genus)&d.guild.ne('unresolved')]
    if kind=='pollination':d=d[d.relation.eq('pollination')]
    d=d[['species','visitor_key','guild','study','provider']].drop_duplicates()
    # If contradictory guild assignments occur for the same visitor, exclude that link globally.
    conflicts=d.groupby('visitor_key').guild.nunique();d=d[d.visitor_key.isin(conflicts[conflicts.eq(1)].index)]
    g=d.groupby('species');p=g.agg(guild_portfolio=('guild',lambda x:tuple(sorted(set(x)))),observed_partner_n=('visitor_key','nunique'),observed_study_n=('study','nunique'),observed_provider_n=('provider','nunique'))
    return p,r

def cover(base,field):
    z=base.assign(known=base[field].notna())
    return {k:{'rows':len(t),'covered':int(t.known.sum()),'fraction':float(t.known.mean()) if len(t) else None} for k,t in [('endemic',z[z.is_endemic.eq(1)]),('other_native',z[z.is_endemic.eq(0)])]}

def main(a):
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    yz=['endemic','raw','excess'];q=v.clean(q,yz,xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    roster=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    N,aud=source_traits(a.traits)
    out={'scope':'Source-native categorical reproductive traits including broad pollen vector and sexual system, not legacy guild or mating proxies. Exact source-backed species-direct records, nonconflicting standardized values, explicit multi-state sets only. Provisional curated reports not independently verified experiments. Positive species-level GloBI partner guild portfolios may include records outside a focal island; not island-local niche, frequency, effectiveness or syndrome. Matched count, climate and functional outcomes recomputed on identical species. No inference from missing observation.','candidate_audit':aud,'coordinate_reference':{'rows':1858,'species_island_rows':10132,'endemic_rows':622},'source_sha256':hashlib.sha256(pathlib.Path(a.traits).read_bytes()).hexdigest(),'panels':[]}
    def run(axis,base,field,extra=None,kind=None):
        q0,sp=j.build(base,m['env'],c,(field,),3)
        if q0.empty:
            out['panels'].append({'axis':axis,'source_kind':kind,'coverage_on_reference':cover(base,field),'carrier':sp,'global':None});return
        xx=xs+['trait_coverage']
        if extra:
            eligible=base.dropna(subset=[field]);a0=eligible.groupby(KEYS)[extra].mean().reset_index()
            q0=q0.merge(a0,on=KEYS,validate='one_to_one');xx+=extra
        q0=f.attach(q0,g,s,T['reported'])
        R={'axis':axis,'source_kind':kind,'coverage_on_reference':cover(base,field),'carrier':sp,'global':model(q0,yz+['functional'],xx,v.GROUPS,True)}
        out['panels'].append(R);print(axis,R['coverage_on_reference'],R['global']['support'],R['global']['result']['status'],flush=True)
    for field in FIELDS:
        base=roster.merge(N[[field]],left_on='species',right_index=True,how='left',validate='many_to_one')
        run(field,base,field,kind='source_native_ontology')
    # Species-level positive portfolios, independent of legacy trait states.
    # Require ≥2 distinct visitors and ≥2 studies in primary; 1+ positive link sensitivity.
    for rel in ['any_flower','pollination']:
        p,r=globi_portfolios(a,known,rel)
        out['globi_source_receipt']=r
        for n in [1,2]:
            pp=p[p.observed_partner_n.ge(n)&p.observed_study_n.ge(n)].copy()
            for k in ['observed_partner_n','observed_study_n','observed_provider_n']:pp['log_'+k]=np.log1p(pp[k])
            base=roster.merge(pp,left_on='species',right_index=True,how='left',validate='many_to_one')
            run(f'{rel}_min{n}',base,'guild_portfolio',extra=['log_observed_partner_n','log_observed_study_n','log_observed_provider_n'],kind='documented_global_partner_portfolio')
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed-zip','recovery-zip','flower-archive','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
