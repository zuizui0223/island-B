"""Owner-side strict plant-name synonym recovery on actual georeferenced links.
Never infer locality from endemism; never overwrite an exact accepted roster name.
"""
import argparse,collections,pathlib,sys,json,zipfile,gzip,re
import numpy as np,pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v189')]
from pool import native,load_network,ident,registry,pool_context,portfolio,context,K
BIN=re.compile(r'^[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
def prior_alias(p,n):
    rows=[]
    with zipfile.ZipFile(p/'master.zip') as z:
        for f in z.namelist():
            if 'name_match_audit' in f and f.endswith('.csv.gz'):
                d=pd.read_csv(z.open(f),compression='gzip',low_memory=False)
                q=d[d.name_match_method.eq('gbif_exact_synonym_to_accepted')&d.match_status.eq('matched')]
                rows.extend(zip(q.source_scientific_name,q.accepted_species))
            if 'gbif_species_match_cache' in f and f.endswith('.jsonl.gz'):
                for line in gzip.open(z.open(f),'rt'):
                    r=json.loads(line);x=r.get('payload') or {}
                    if r.get('http_status')==200 and x.get('status')=='SYNONYM' and x.get('matchType')=='EXACT' and x.get('rank')=='SPECIES' and x.get('kingdom')=='Plantae' and x.get('confidence',0)>=95 and x.get('acceptedUsageKey')==x.get('speciesKey') and x.get('acceptedUsageKey'):
                        a=x.get('canonicalName');b=x.get('species')
                        if r.get('source_scientific_name')==a:rows.append((a,b))
    return rows
def aliases(p,n,external=None):
    rows=prior_alias(p,n)
    tally={'own_verified_alias_rows':len(rows)}
    if external:
        d=pd.read_csv(external,keep_default_na=False)
        # Only name links concordant with stable GBIF IDs and a single resolved
        # binomial. A provided name must not map to conflicting GBIF concepts.
        d=d[d.authority_id.str.startswith('GBIF:')].copy()
        q=d.groupby('provided').agg(ids=('authority_id','nunique'),names=('resolved','nunique'))
        q=q[q.ids.eq(1)&q.names.eq(1)]
        d=d[d.provided.isin(q.index)].drop_duplicates(['provided','resolved'])
        # Matching an accepted own-DB name to the publicly resolved name is
        # direct; no transitive or fuzzy matching across providers.
        rows.extend(zip(d.provided,d.resolved))
        tally['external_single_GBIF_name_links']=len(d)
    z=pd.DataFrame(rows,columns=['alias','species']).drop_duplicates().dropna()
    z=z[z.alias.str.fullmatch(BIN)&z.species.str.fullmatch(BIN)&z.alias.ne(z.species)]
    # Reject aliases that have conflicting destinations, even if the conflicting
    # target is not in the native carrier.
    q=z.groupby('alias').species.nunique();z=z[z.alias.isin(q[q.eq(1)].index)]
    species=set(n.species);z=z[z.species.isin(species)&~z.alias.isin(species)].copy()
    z['plant_key']=z.alias.map(lambda a:ident('plant',a));z['alias_genus']=z.alias.str.split().str[0]
    assert not z.plant_key.duplicated().any()
    tally['unambiguous_native_target_aliases']=len(z)
    return z,tally
def recover(p,n,l,external=None):
    a,tally=aliases(p,n,external)
    status=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    status=status[status.origin_status.eq('native')][['island_id','species','endemic_status']].drop_duplicates()
    assert not status.duplicated(['island_id','species']).any()
    keys=['island_id','plant_key','visitor_key']
    q=[]
    for f in [p/'recovered_183/v183_network/local.csv.gz',p/'v189_source/new_local.csv.gz']:
        w=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str}).merge(a,on='plant_key',validate='many_to_one')
        w=w[w.plant_genus.eq(w.alias_genus)].drop(columns=['alias','alias_genus'])
        w=w.merge(n,on=['island_id','species'],validate='many_to_one')
        w['plant_key']=w.species.map(lambda x:ident('plant',x));w['plant_genus']=w.genus
        q.append(w)
    q=pd.concat(q,ignore_index=True).drop_duplicates()
    pairs=q[keys].drop_duplicates();prior=l[keys].drop_duplicates()
    new=q.merge(prior,on=keys,how='left',indicator=True)
    new=new[new._merge.eq('left_only')].drop(columns='_merge')
    s=new[['island_id','species']].drop_duplicates().merge(status,on=['island_id','species'],validate='one_to_one')
    oldsp=l[['island_id','species']].drop_duplicates()
    z=s.merge(oldsp,on=['island_id','species'],how='left',indicator=True)
    tally.update(alias_matched_native_pairs=len(pairs),additional_pairs=len(new[keys].drop_duplicates()),additional_islands=new.island_id.nunique(),additional_species=new.species.nunique(),
                 additional_endemic_species_island_rows=int(s.endemic_status.eq('endemic').sum()),newly_observed_species_island_rows=int(z._merge.eq('left_only').sum()),newly_observed_endemic_species_island_rows=int((z._merge.eq('left_only')&z.endemic_status.eq('endemic')).sum()),
                 raw_links_before=len(prior),raw_links_after=len(pd.concat([prior,pairs]).drop_duplicates()))
    return new[l.columns],tally
def main():
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--external',type=pathlib.Path);v=a.parse_args()
    n=native(v.private);l,reg,_=load_network(v.private,n,True);o=v.out;o.mkdir(parents=True,exist_ok=True)
    extra,tally=recover(v.private,n,l,v.external)
    extra.to_csv(o/'alias_new.csv.gz',index=False)
    (o/'alias_receipt.json').write_text(json.dumps(tally,indent=2,default=lambda x:x.item()))
    print(tally,flush=True)
if __name__=='__main__':main()
