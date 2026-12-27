"""v107 protocol-conforming NCBI host acquisition, before inspecting outcomes.

No accession or clone substitution for an independent strain/isolate.
All candidate records are metadata only; no nucleotide sequences collected.
"""
import argparse, collections, json, re, time, unicodedata
from pathlib import Path
import pandas as pd
import requests

R={x:x for x in 'Allorhizobium Aminobacter Azorhizobium Bradyrhizobium Burkholderia Cupriavidus Devosia Ensifer Mesorhizobium Methylobacterium Microvirga Neorhizobium Ochrobactrum Pararhizobium Phyllobacterium Rhizobium'.split()}
R.update(Paraburkholderia='Burkholderia',Trinickia='Burkholderia',Sinorhizobium='Ensifer')
U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
ORG='('+' OR '.join(f'{r}[Organism]' for r in R)+')'
def taxon_registry(n):
    n=n[n.family.eq('Fabaceae') & n.taxon_rank.isin(['Species','Subspecies','Variety'])].copy()
    a=n[n.taxon_status.eq('Accepted')].drop_duplicates('plant_name_id').set_index('plant_name_id').genus
    n['ag']=n.accepted_plant_name_id.map(a)
    n.loc[n.taxon_status.eq('Accepted'),'ag']=n.loc[n.taxon_status.eq('Accepted'),'genus']
    n=n.dropna(subset=['ag','taxon_name'])
    n['bi']=n.taxon_name.str.split().str[:2].str.join(' ').str.casefold()
    n['rawgen']=n.bi.str.split().str[0]
    # Accepted usages take precedence; unresolved multi-genus synonym collisions stay missing.
    M={}; aliases={}
    for key,g in n.groupby('bi'):
        g0=g[g.taxon_status.eq('Accepted')]; z=set((g0 if len(g0) else g).ag)
        if len(z)==1:M[key]=next(iter(z))
    for key,g in n.groupby('rawgen'):
        z=set(g.ag)
        if len(z)==1:aliases[key]=next(iter(z))
    return n,M,aliases,set(a.dropna())
def host_genus(host,M,aliases,accepted):
    h=re.sub(r'[^A-Za-z. -]',' ',str(host)).split()
    if not h:return None
    # A multi-host or explicitly hybrid string is not a unique host.
    if re.search(r'[;/,]|\band\b|\bor\b|\bhybrid\b|×',str(host),re.I):return None
    if len(h)>=2 and h[1].casefold() not in ('sp.','sp','spp.','spp'):
        return M.get(' '.join(h[:2]).casefold())
    return h[0].capitalize() if h[0].capitalize() in accepted else aliases.get(h[0].casefold())
def norm_id(x):
    x=unicodedata.normalize('NFKC',str(x)).casefold().strip()
    if x in ('','none','na','n/a','unknown','not available','unidentified','missing','not applicable','unspecified'):return None
    # Normalize punctuation, whitespace and case; conservative identification.
    x=re.sub(r'[^a-z0-9]+','',x)
    return x or None
def extract(x,M,aliases,accepted,ts):
    k=str(x.get('subtype','')).split('|');v=str(x.get('subname','')).split('|')
    if len(k)!=len(v):return None,'malformed_subtype'
    meta=collections.defaultdict(list)
    for a,b in zip(k,v):meta[a.casefold()].append(b)
    if not meta['host']:return None,'no_host'
    hosts={host_genus(h,M,aliases,accepted) for h in meta['host']}
    if len(hosts)!=1 or None in hosts:return None,'unresolved_or_multiple_host'
    genus=next(iter(hosts))
    if genus not in ts:return None,'non_target'
    raw_organism=str(x.get('organism','')).strip();org=raw_organism.removeprefix('uncultured ').split()
    if not org or org[0] not in R:return None,'non_rhizobium'
    # Prefer explicit strain. Isolate is acceptable only when strain is absent.
    # Multiple conflicting values on a record do not prove independent strains.
    strain=next((a for a in ('strain','isolate') if meta[a]),None)
    if not strain:return None,'no_named_strain_or_isolate'
    vals={norm_id(y) for y in meta[strain]}-{None}
    if len(vals)!=1:return None,'ambiguous_or_missing_id'
    ident=next(iter(vals))
    return dict(genus=genus,rhizobia=R[org[0]],isolate_key=ident,id_type=strain,
                strain_label=meta[strain][0],host=meta['host'][0],organism=raw_organism,
                accession=str(x.get('accessionversion','')),nod=bool(re.search(r'\bnod[ABC]\b',str(x.get('title','')),re.I))),'admitted'

def get(s,f,**p):
    for k in range(6):
        try:
            r=s.post(U+f,data=dict(p,db='nuccore',retmode='json',tool='island_b_hosts'),timeout=(15,90))
            r.raise_for_status();j=r.json()
            if 'error' in j:raise ValueError(j['error'])
            time.sleep(.4);return j
        except Exception:
            if k==5:raise
            time.sleep(3*(k+1))

def main(a):
    import pyreadr
    out=Path(a.output);out.mkdir(exist_ok=True,parents=True)
    ts=set(Path(a.targets).read_text().split());z=pyreadr.read_r(a.names);n,M,aliases,accepted=taxon_registry(z[next(iter(z))])
    assert ts <= accepted, sorted(ts-accepted)
    # Preserve the frozen original query universe: accepted targets and former names
    # with >=3 taxonomic entries; extend to unique genus aliases even if rare.
    sp=n[n.ag.isin(ts)].groupby('rawgen').size()
    qs=sorted(ts|{x.capitalize() for x in sp.index[sp>=3]}|{x.capitalize() for x,g in aliases.items() if g in ts})
    print('V107 targets',len(ts),'query names',len(qs),flush=True)
    records=[];queries=[];counts=collections.Counter();seen=set()
    with requests.Session() as s:
        # Boolean union of exactly the same per-name searches, in small batches.
        # Direct term pagination avoids the history-server query-key 0-hit failure.
        for b0 in range(0,len(qs),10):
            names=qs[b0:b0+10];q='|'.join(names)
            term='('+' OR '.join(f'"{name}"[All Fields]' for name in names)+') AND '+ORG
            first=get(s,'esearch.fcgi',term=term,retstart=0,retmax=1000)['esearchresult']
            count=int(first['count']);unique=0;admitted=0;query_seen=set()
            for start in range(0,count,1000):
                z=first if start==0 else get(s,'esearch.fcgi',term=term,retstart=start,retmax=1000)['esearchresult']
                ids=z.get('idlist',[])
                if int(z['count'])!=count or len(ids)!=min(1000,count-start) or query_seen.intersection(ids) or len(set(ids))!=len(ids):
                    raise ValueError(f'incomplete or changed result page {q} {start}: {len(ids)} / {count}')
                query_seen.update(ids)
                ids=[i for i in ids if i not in seen];seen.update(ids);unique+=len(ids)
                for a0 in range(0,len(ids),300):
                    batch=ids[a0:a0+300];d=get(s,'esummary.fcgi',id=','.join(batch)).get('result',{})
                    if set(d.get('uids',[]))!=set(batch):raise ValueError('incomplete ESummary batch')
                    for uid in batch:
                        row,status=extract(d[uid],M,aliases,accepted,ts);counts[status]+=1
                        if row is not None:
                            row['uid']=uid;records.append(row);admitted+=1
            assert len(query_seen)==count
            queries.append(dict(query=q,records=count,new_records=unique,admitted=admitted))
            print('V107_QUERY',q,count,unique,admitted,flush=True)
            pd.DataFrame(queries).to_csv(out/'queries.csv',index=False)
    cols=['genus','rhizobia','isolate_key','id_type','strain_label','host','organism','accession','nod','uid']
    ev=pd.DataFrame(records,columns=cols);ev.to_csv(out/'host_records.csv',index=False)
    # Collapse identical names across accession IDs and strain/isolate qualifiers.
    # Same name across species within one rhizobial genus counts once (conservative).
    keys=['genus','rhizobia'];T=ev.groupby(keys).isolate_key.nunique().rename('strains').to_frame()
    T['nod_strains']=ev[ev.nod.eq(True)].groupby(keys).isolate_key.nunique()
    T=T.fillna(0).astype(int).reset_index()
    T.to_csv(out/'hosts.csv',index=False)
    k=T[T.strains.ge(2)]
    old=pd.read_csv(a.review);rev={r.genus:set(r.rhizobia.split('|')) for r in old.itertuples(index=False)}
    new=k.groupby('genus').rhizobia.agg(set).to_dict()
    union={g:'|'.join(sorted(rev.get(g,set())|new.get(g,set()))) for g in sorted(set(rev)|set(new))}
    pd.DataFrame(list(union.items()),columns=['genus','rhizobia']).to_csv(out/'candidate_union.csv',index=False)
    audit=dict(targets=len(ts),queries=len(qs),source_unique_records=len(seen),metadata_counts=dict(counts),
               explicit_evidence_records=len(ev),admitted_pairs=len(k),admitted_target_genera=len(new),
               novel_target_genera=sorted(set(new)-set(rev)),old_review_genera=len(rev),union_genera=len(union),
               no_qualified_records=sorted(ts-set(new)),complete=True)
    (out/'audit.json').write_text(json.dumps(audit,indent=2))
    print('V107_EVIDENCE_AUDIT',json.dumps(audit),flush=True)
    if not len(ev):raise RuntimeError('No usable host source records; check ESummary source annotation coverage')

def self_test():
    M={'vigna radiata':'Vigna','phaseolus aureus':'Vigna'};als={'phaseolus':'Phaseolus'};acc={'Vigna','Phaseolus'};ts={'Vigna'}
    b=dict(organism='Bradyrhizobium sp.',subtype='host|strain',subname='Phaseolus aureus|USDA 1',accessionversion='A',title='nodA gene')
    r,why=extract(b,M,als,acc,ts);assert r['genus']=='Vigna' and r['nod'] and r['isolate_key']=='usda1'
    assert extract(dict(b,subtype='host|clone',subname='Vigna radiata|c1'),M,als,acc,ts)[0] is None
    assert extract(dict(b,subtype='host',subname='Vigna radiata'),M,als,acc,ts)[0] is None
    assert extract(dict(b,subname='Vigna unknown|USDA 1'),M,als,acc,ts)[0] is None
    assert extract(dict(b,subname='Vigna radiata|Unknown'),M,als,acc,ts)[0] is None
    assert extract(dict(b,subname='Vigna radiata; Vigna mungo|B'),M,als,acc,ts)[0] is None
    assert extract(dict(b,accessionversion='B',subname='Vigna radiata|usda-1'),M,als,acc,ts)[0]['isolate_key']==r['isolate_key']
    print('V107_METADATA_SELF_TEST_PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--targets');p.add_argument('--names');p.add_argument('--review');p.add_argument('--output');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    self_test() if a.self_test else main(a)
