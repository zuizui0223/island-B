"""Author-reformatted frugivore observations and within-survey EuPPollNet frequency metrics."""
import argparse,io,json,pathlib
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
from parse_sources import unseal,species,make,flower_guild,points,K,ident
from metrics import rare_degree
def fricke(z,gpkg):
    ef=next(x for x in z.namelist() if x.endswith('network_data_long.csv'))
    mf=next(x for x in z.namelist() if x.endswith('network_metadata.csv'))
    d=pd.read_csv(z.open(ef),encoding_errors='replace',low_memory=False)
    m=pd.read_csv(z.open(mf),encoding_errors='replace',low_memory=False)
    assert {'net_id','study_id','freq','plant_accepted_species','animal_accepted_species','animal_group'}<=set(d)
    assert {'net_id','latitude','longitude'}<=set(m)
    m=m[['net_id','latitude','longitude']].drop_duplicates()
    m=m[~m.net_id.duplicated(keep=False)].dropna();m=m[m.latitude.between(-90,90)&m.longitude.between(-180,180)]
    d=d[pd.to_numeric(d.freq,errors='coerce').gt(0)].copy();p0=len(d);d=d.merge(m,on='net_id',validate='many_to_one')
    rows=[]
    for x in d.itertuples(index=False):
        p=species(x.plant_accepted_species);v=species(x.animal_accepted_species)
        if not p or not v:continue
        g=str(x.animal_group).strip();g=g if g and g.lower() not in ('nan','na','unknown') else 'unresolved'
        rec=make(p,v,g,ident('study','Fricke|'+str(x.study_id)),ident('provider','Fricke2020'),'observed_frugivory')
        rows.append((x.latitude,x.longitude,*rec))
    q=pd.DataFrame(rows,columns=['latitude','longitude']+K).drop_duplicates()
    e=points(q,gpkg)
    return e,{'original_positive_rows':p0,'original_networks':int(d.net_id.nunique()),'exact_resolved_site_links':len(q),'island_positive_claims':len(e),'islands':int(e.island_id.nunique())}
def weighted_metrics(d):
    # Source frequency records, never pooled across original networks.
    if d.plant_key.nunique()<5 or d.visitor_key.nunique()<5 or len(d)<20:return None
    n=d.weight.sum()
    if n<20:return None
    pj=d.groupby('visitor_key').weight.sum()/n;pi=d.groupby('plant_key').weight.sum()/n
    p=d.weight/n;ratio=p/(d.plant_key.map(pi)*d.visitor_key.map(pj));mi=float((p*np.log(ratio)).sum())
    hp=-float((pi*np.log(pi)).sum());hv=-float((pj*np.log(pj)).sum());norm=mi/min(hp,hv)
    c=d[d.guild.ne('unresolved')].copy()
    if len(c)<10 or c.weight.sum()/n<.5:return None
    a=c.groupby('guild').weight.sum()/c.weight.sum();fd=float(1-(a*a).sum())
    c=c[c.groupby('plant_key').visitor_key.transform('size').ge(2)].copy()
    if c.plant_key.nunique()<3:return None
    c['rep']=c.groupby(['plant_key','guild']).visitor_key.transform('size').ge(2)
    rep=float((c.weight*c.rep).sum()/c.weight.sum())
    # Input counts should be integers (true number of visits); no rescaling.
    if not np.isclose(d.weight,np.round(d.weight)).all():return None
    richness=rare_degree(int(round(n)),d.groupby('visitor_key').weight.sum().to_numpy())
    return np.array([richness,fd,norm,rep,np.log1p(n),np.log1p(d.plant_key.nunique()),len(c)/len(d)])
def eu(z,gpkg,native,keys):
    d=pd.read_csv(z.open('Interaction_data.csv.gz'),compression='gzip',encoding_errors='replace',dtype=str,keep_default_na=False)
    n0=len(d);d.Interaction=pd.to_numeric(d.Interaction,errors='coerce')
    d.Latitude=pd.to_numeric(d.Latitude,errors='coerce');d.Longitude=pd.to_numeric(d.Longitude,errors='coerce')
    d=d[d.Interaction.gt(0)&d.Latitude.between(-90,90)&d.Longitude.between(-180,180)&d.Plant_rank.str.lower().eq('species')&d.Pollinator_rank.str.lower().eq('species')]
    rows=[]
    for x in d.itertuples(index=False):
        p=species(x.Plant_accepted_name);v=species(x.Pollinator_accepted_name)
        if not p or not v:continue
        g=flower_guild(v,x.Pollinator_order,x.Pollinator_family)
        rec=make(p,v,g,ident('study','EuPPollNet|'+x.Study_id),ident('provider','EuPPollNet'),'flower')
        rows.append((x.Latitude,x.Longitude,*rec,x.Network_id,x.Interaction))
    x=pd.DataFrame(rows,columns=['latitude','longitude']+K+['network','weight'])
    # Include original site coordinates in source network key before point join.
    x['network']=[ident('network',f'{s}|{n}|{lat}|{lon}') for s,n,lat,lon in x[['study','network','latitude','longitude']].itertuples(index=False,name=None)]
    e=points(x,gpkg)
    e=e.merge(native[['island_id','plant_key','genus']],on=['island_id','plant_key'],validate='many_to_one')
    e=e[e.genus.eq(e.plant_genus)]
    # Unique plant/partner survey row weights after summing the original visits;
    # inconsistent guild labels unresolved instead of counting an animal twice.
    k=['island_id','study','network','plant_key','visitor_key','plant_genus']
    g=e.groupby(k).guild.agg(lambda x:tuple(sorted(set(x)-{'unresolved'}))).map(lambda x:x[0] if len(x)==1 else 'unresolved').rename('guild')
    e=e.groupby(k).weight.sum().rename('weight').to_frame().join(g).reset_index()
    out=[];fo=keys.groupby('island_id').genus.agg(set)
    for i,t in e.groupby('island_id'):
        if i not in fo:continue
        gg=[]
        for (study,net),u in t.groupby(['study','network']):
            observed=set(u.plant_genus);common=weighted_metrics(u)
            for g in fo[i]:
                m=weighted_metrics(u[u.plant_genus.ne(g)]) if g in observed else common
                if m is not None:gg.append((g,study,*m))
        if not gg:continue
        cols=['genus','study','partner_richness20','partner_guild_fd','partner_specialization','partner_guild_replacement','documented_log_links','documented_log_plants','classified_fraction']
        a=pd.DataFrame(gg,columns=cols)
        # Equal studies, then equal island weighting in regression.
        q=a.groupby(['genus','study']).mean(numeric_only=True).reset_index()
        b=q.groupby('genus').mean(numeric_only=True).reset_index();b['documented_log_studies']=b.genus.map(np.log1p(q.groupby('genus').study.nunique()));b['island_id']=i
        out.append(b)
    cols=['island_id','genus','partner_richness20','partner_guild_fd','partner_specialization','partner_guild_replacement','documented_log_links','documented_log_plants','classified_fraction','documented_log_studies']
    return pd.concat(out,ignore_index=True) if out else pd.DataFrame(columns=cols),{'source_rows':n0,'source_accepted_positive_rows':len(x),'native_matched_site_network_pairs':len(e),'native_matched_islands':int(e.island_id.nunique()),'networks':int(e.network.nunique()),'scope':'Weighted measures on original within-study source network; no global interaction frequency from GloBI.'}
def main(a):
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),None)
    src=pathlib.Path(a.sources);rec=json.loads((src/'parse_receipt.json').read_text());c=pathlib.Path(a.carrier)
    native=pd.read_csv(c/'native.csv.gz',dtype={'island_id':str})[['island_id','plant_key','genus']].drop_duplicates()
    keys=pd.concat([pd.read_csv(p,dtype={'island_id':str},usecols=['island_id','genus']) for p in [c/'coordinate_only.csv.gz',c/'height_max.csv.gz',c/'seed_mass_mean.csv.gz',c/'SLA_mean.csv.gz']]).drop_duplicates()
    if a.fricke:
        z,rr=unseal(a.fricke,key);e,au=fricke(z,a.gpkg);e.to_csv(src/'fricke_local.csv.gz',index=False);rec['fricke']={'receipt':rr,'counts':au};print('fricke',au,flush=True)
    if a.eu:
        z,rr=unseal(a.eu,key);e,au=eu(z,a.gpkg,native,keys);e.to_csv(src/'eu_weighted_context.csv.gz',index=False);rec['eu_weighted']={'receipt':rr,'counts':au,'context_rows':len(e),'context_islands':int(e.island_id.nunique())};print('eu',au,len(e),e.island_id.nunique(),flush=True)
    # Preserve other completed source receipts (run sources serially).
    current=json.loads((src/'parse_receipt.json').read_text())
    for k in ('fricke','eu_weighted'):
        if (k=='fricke' and a.fricke) or (k=='eu_weighted' and a.eu):current[k]=rec[k]
    (src/'parse_receipt.json').write_text(json.dumps(current,indent=2,default=lambda x:x.item()))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['key','gpkg','sources','carrier','fricke','eu']:p.add_argument('--'+k)
    main(p.parse_args())
