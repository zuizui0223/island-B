#!/usr/bin/env python3
"""B v68 coverage-first bridge; external European visits are not local island pollination."""
import argparse,json,sys
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import defaultdict
import numpy as np
import pandas as pd
from continuity import continuity
def name(s):
    if not isinstance(s,str):return None
    p=s.strip().split()
    return ' '.join(p).casefold() if len(p)==2 and all(x.replace('-','').isalpha() for x in p) else None
def main():
    p=argparse.ArgumentParser()
    for k in ['fd','native','islands','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    sys.path.insert(0,str(a.fd/'scripts'))
    from external_eupolltrait_plant_identity import (load_traits,corrected_traits,scope,components,prepare_network,focal_visits,BASE,SOURCES,PLANT,download)
    tax,m,_,pins=load_traits();traits,_=corrected_traits(m,'bee')
    with TemporaryDirectory() as td:
        path=Path(td);npins={f:download(BASE+f,path/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(path/'Interaction_data.csv.gz',dtype=str,encoding_errors='replace',low_memory=False)
        md=pd.read_csv(path/'Metadata.csv',dtype=str)
    keys,_=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    visits,vi=focal_visits(val,traits,tax)
    assert len(raw)==623476 and vi['trait_linked_rows']==438950
    o=pd.read_pickle(a.native)
    o=o[o.origin_status.eq('native')&o.wfam.eq('Fabaceae')].dropna(subset=['acc']).copy()
    alias=defaultdict(set)
    for r in o[['acc','accepted_species']].drop_duplicates().itertuples(index=False):
        for k in (name(r.acc),name(r.accepted_species)):
            if k is not None:alias[k].add(r.acc)
    aliases={k:next(iter(v)) for k,v in alias.items() if len(v)==1}
    meta=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block']).drop_duplicates('island_id')
    o=o[['island_id','acc']].drop_duplicates().merge(meta,on='island_id',validate='many_to_one')
    arch=pd.read_csv(a.fd/'data/floral_access_traits_20261223.csv',keep_default_na=False)
    arch=arch[arch.family.eq('fabaceae')].copy()
    arch['acc']=arch.species.map(name).map(aliases)
    # Documentation is species-level; do not infer for congeners or identify force as opening force.
    arch=arch.dropna(subset=['acc'])
    documented=set(arch.acc);architecture_counts=arch.groupby('architecture').acc.nunique().to_dict()
    visits['acc']=visits[PLANT].map(name).map(aliases)
    records=[]
    for key,g in visits.groupby(['Study_id','year','Latitude','Longitude']):
        if g[PLANT].nunique()<5 or g.name.nunique()<5: continue
        for acc,h in g.dropna(subset=['acc']).groupby('acc'):
            sizes=[traits[n] for n in sorted(h.name.unique())]
            q=continuity(sizes)
            records.append(dict(acc=acc,study=key[0],group=mp[key[0]],n=q['n'],span=q['span'],max_gap=q['max_gap'],normalized_gap=q['normalized_gap'],components=q['components'],giant_fraction=q['giant_fraction']))
    r=pd.DataFrame(records)
    if r.empty:
        r=pd.DataFrame(columns=['acc','study','group','n','span','max_gap','normalized_gap','components','giant_fraction'])
    donor=set(r.acc); rep=set(r.groupby('acc').group.nunique().loc[lambda x:x>=3].index)
    mult=set(r.loc[r.n>=2,'acc']); joint=rep & documented & mult
    out={'inputs':{'traits':pins,'networks':npins},'taxonomy':{'ambiguous_aliases':sum(len(v)>1 for v in alias.values())},'external':{'species':len(donor),'source_groups':r.group.nunique(),'plant_network_rows':len(r),'species_three_source_groups':len(rep),'species_non_singleton':len(mult),'architecture_documented':len(documented),'architecture_counts':architecture_counts,'joint_architecture_3groups_multisize':len(joint)},'region':{}}
    for region,d in [('pooled',o)]+list(o.groupby('analysis_regime')):
        z={}
        for lab,S in [('all',set(d.acc)),('visitor',donor),('visitor_3groups',rep),('architecture',documented),('joint',joint)]:
            sub=d[d.acc.isin(S)]; by=sub.groupby('island_id').acc.nunique(); eligible=by[by>=5].index
            z[lab]={'species':sub.acc.nunique(),'genera':sub.acc.str.split().str[0].nunique(),'records':len(sub),'islands':sub.island_id.nunique(),'islands_5_species':len(eligible),'blocks_5_species':sub[sub.island_id.isin(eligible)].spatial_block.nunique()}
        out['region'][region]=z
    out['decision']='Coverage only. No cross-region service or island model fitted. European observed visitors may not be island visitors; architecture coverage does not imply force measurement.'
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,default=lambda x:x.item(),allow_nan=False)+'\n')
    print('B68_BRIDGE_CENSUS',json.dumps({k:v for k,v in out.items() if k!='inputs'},default=lambda x:x.item(),allow_nan=False),flush=True)
if __name__=='__main__':main()
