"""Original EMLN source extraction, exact binomials and exact site containment.
No morphospecies counted as species; source coordinate failures do not become local.
"""
import pathlib,sys,hashlib
import numpy as np,pandas as pd,rdata
from parse_sources import points,species,flower_guild,ident
PINS={'emln60_spatial_trojelsgaard_2015.rda':'a1bde277e2ac9cc269ea85f6ba9d55dd4a70b19f','emln71_temporal_perturbation_kaiser_bunbury_2009.rda':'4f1cf162871341b4b37116d83fc3e2bc728df58b'}
def read(private,guild_registry):
    rows=[];glob=[];audit={}
    for f,blob in PINS.items():
        p=private/'v163_glopl'/f;b=p.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==blob
        obj=next(iter(rdata.read_rda(p).values()))
        def wide(key,id):
            d=obj[key];return d.pivot_table(index=id,columns='attribute',values='value',aggfunc='first')
        N=wide('nodes','node_id').set_index('node_name');L=wide('layers','layer').set_index('name')
        # Original verified species, plus strict literal unverified binomials rejected.
        # EMLN71 includes author suffix: remove only for independently verified species.
        N['binomial']=[species(' '.join(str(n).split('_')[:2])) if row.get('taxa_verified')=='TRUE' and row.get('verification_level')=='species' else None for n,row in N.iterrows()]
        E=wide('interactions','interaction_id');E=E[E.type.eq('pollination')&E.layer_from.eq(E.layer_to)&pd.to_numeric(E.weight,errors='coerce').gt(0)]
        P=[]
        for x in E.itertuples(index=False):
            if x.node_from not in N.index or x.node_to not in N.index or x.layer_from not in L.index:continue
            p=N.loc[x.node_from];v=N.loc[x.node_to];l=L.loc[x.layer_from]
            if p.get('type')!='plant' or v.get('type')!='pollinator' or pd.isna(p.binomial) or pd.isna(v.binomial):continue
            nk=ident('visitor',v.binomial)
            guild=flower_guild(v.binomial,v.get('order',''),v.get('family','')) if 'order' in v and pd.notna(v.get('order')) else guild_registry.get(nk,'unresolved')
            g=(p.binomial.split()[0],ident('plant',p.binomial),nk,guild,ident('study',f),ident('provider','EMLN'), 'flower')
            glob.append(g)
            try:lat,lon=float(l.latitude),float(l.longitude)
            except (ValueError,TypeError,AttributeError):continue
            if -90<=lat<=90 and -180<=lon<=180:P.append((lat,lon,*g))
        cols=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
        z=pd.DataFrame(P,columns=['latitude','longitude']+cols).drop_duplicates()
        loc=points(z,str(private/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
        rows.append(loc);audit[f]={'original_git_blob':blob,'positive_source_rows':len(E),'verified_species_located_claims':len(z),'exact_island_claims':len(loc),'exact_islands':int(loc.island_id.nunique())}
    return pd.concat(rows,ignore_index=True),pd.DataFrame(glob,columns=cols).drop_duplicates(),audit
