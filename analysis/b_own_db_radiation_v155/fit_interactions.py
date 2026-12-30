"""Exact native plant–partner links: relation-specific background and direct niche analyses.
No unobserved link is recoded zero; a documented partner set is not a realized frequency.
One source-relation island-taxon edge, deduplicated across citations, sites and providers.
"""
import argparse,hashlib,io,itertools,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.spatial.distance import jensenshannon
from cryptography.hazmat.primitives import serialization
from past_connectivity_fit import load_public_own,mk_full,attach,traits_carrier,v,j,fit
from robustness import rare
from integrate import union,GUILDS
from globi_source import ident,sha
from seal import decrypt
REL=['flower','plant_consumption','pathogen','parasite','explicit_dispersal']
KEY='partner_diversity'
EFF=['log_documented_links','log_documented_plants','classified_fraction']
GROUPS={**v.GROUPS,'documented_partners':[KEY]}
def read_sources(a,s):
    sources={};r={}
    for k in ('flower','eu','wol','nonflower'):
        p=getattr(a,k);rp=getattr(a,k+'_receipt')
        if not p:continue
        x=json.loads(pathlib.Path(rp).read_text());assert sha(pathlib.Path(p).read_bytes())==x['exact_match']['matched_csv_sha256']
        d=pd.read_csv(p,keep_default_na=False,dtype={'island_id':str});assert len(d)==x['exact_match']['positive_site_link_claims']
        r[k]=x;sources[k]=d
    assert sources
    # Exact plant species and island, own ledger native status (including unknown
    # endemic status for context only); no synonym/fuzzy upgrades.
    native=s.loc[s.origin_status.eq('native'),['island_id','species','genus']].copy()
    key={x:ident('plant',x) for x in native.species.unique()};native['plant_key']=native.species.map(key)
    native=native[['island_id','plant_key','genus']].rename(columns={'genus':'own_genus'});assert not native.duplicated(['island_id','plant_key']).any()
    native.island_id=native.island_id.astype(str)
    matched={}
    for k,d in sources.items():
        dd=d.merge(native,on=['island_id','plant_key'],validate='many_to_one');dd=dd[dd.plant_genus.eq(dd.own_genus)].drop(columns='own_genus')
        matched[k]=dd
    return sources,matched,r
def edges(d,relation):
    if relation=='flower':
        z=union(d if isinstance(d,list) else [d]);return z.rename(columns={'visitor_key':'partner_key','guild':'taxon_group'})
    if d.empty:return pd.DataFrame(columns=['island_id','plant_key','plant_genus','partner_key','taxon_group'])
    z=d[d.relation.eq(relation)].copy()
    # Consistent taxonomic rank (order); not a trait or mechanistic guild.
    z['cat']=np.where(z.partner_order.ne(''),z.partner_kingdom+'|'+z.partner_order,'unresolved')
    k=['island_id','partner_key']
    cats=z.groupby(k).cat.agg(lambda x:tuple(sorted(set(x)-{'unresolved'})))
    cat=cats.map(lambda x:x[0] if len(x)==1 else 'unresolved').rename('taxon_group')
    return z[['island_id','plant_key','plant_genus','partner_key']].drop_duplicates().merge(cat,on=k,validate='many_to_one')
def audit(e,raw):
    return {'edges':len(e),'islands':int(e.island_id.nunique()),'plant_island_pairs':int(e[['island_id','plant_key']].drop_duplicates().shape[0]),'distinct_plants':int(e.plant_key.nunique()),'distinct_partners':int(e.partner_key.nunique()),'classified_edges':int(e.taxon_group.ne('unresolved').sum()),'positive_site_claims':len(raw),'providers':int(raw.provider.nunique()),'reference_keys':int(raw.study.nunique())}
def omit_provider(d):
    if d.empty:return d,{'largest_share':None,'omitted_references':0}
    key='visitor_key' if 'visitor_key'in d else 'partner_key'
    p=d[['provider','study','island_id','plant_key',key]].drop_duplicates().provider.value_counts();largest=sorted(p[p.eq(p.max())].index)[0];omit=set(d.loc[d.provider.eq(largest),'study'])
    return d[~d.study.isin(omit)],{'largest_share':float(p.max()/p.sum()),'omitted_references':len(omit)}
def context(e,q):
    rows=[];focal=q.groupby('island_id',sort=False).genus.unique().to_dict()
    for island,t in e.groupby('island_id',sort=False):
        fo=focal.get(island,())
        if not len(fo):continue
        y=t[t.taxon_group.ne('unresolved')];N=len(t);C=len(y);ng=y.plant_genus.nunique();nv=y.partner_key.nunique();np0=t.plant_key.nunique()
        if C<10 or ng<2 or nv<5:continue
        totalcat=y.taxon_group.value_counts().sort_index();cv=totalcat.to_numpy()
        bycat=y.groupby(['plant_genus','taxon_group']).size().unstack(fill_value=0).reindex(columns=totalcat.index,fill_value=0)
        bycount=t.plant_genus.value_counts().to_dict();byplant=t.groupby('plant_genus').plant_key.nunique().to_dict()
        # A distinct partner disappears only if all its classified links belong
        # to the excluded focal genus (not merely if that genus uses the partner).
        gp=y[['plant_genus','partner_key']].drop_duplicates()
        single=gp[~gp.partner_key.duplicated(keep=False)].plant_genus.value_counts().to_dict()
        for gen in fo:
            n_raw=N-bycount.get(gen,0);c=cv-bycat.loc[gen].to_numpy() if gen in bycat.index else cv
            c=c[c>0];n=int(c.sum())
            if n<10 or n_raw==0 or n/n_raw<.5 or ng-int(gen in bycat.index)<2 or nv-single.get(gen,0)<5:continue
            h=c/n;H=-float(np.sum(h*np.log(h)))
            rows.append((island,gen,H,rare(n,tuple(sorted(map(int,c)))),np.log1p(n_raw),np.log1p(np0-byplant.get(gen,0)),n/n_raw))
    return pd.DataFrame(rows,columns=['island_id','genus','entropy','rarefied20']+EFF)
def context_fit(q,ys,xs,e,weights=True,levels=('ge10','ge20')):
    c=context(e,q);d=q.merge(c,on=['island_id','genus'],validate='one_to_one')
    r=[]
    for label,method in [('ge10','entropy'),('ge20','rarefied20')]:
        if label not in levels:continue
        z=d.copy();z[KEY]=z[method];xx=xs+EFF+[KEY];z=v.clean(z,ys,xx)
        active=[k for k in EFF if z[k].nunique()>1];xx=xs+active+[KEY]
        # Baseline and expanded fit identical complementary support;
        # do not silently drop a constant driver in the expanded model.
        r.append({'support':label,'metric':method,'rows':len(z),'islands':int(z.island_id.nunique()),'constant_effort_controls':[k for k in EFF if k not in active],'baseline':fit(z,ys,xs+active,weights,groups=v.GROUPS,moment=False),'extended':fit(z,ys,xx,weights,groups=GROUPS,moment=True)})
    return r
def compare_sets(a,b,pool):
    A=set(a);B=set(b);n=len(A);m=len(B);c=len(A&B);assert n>=2 and m>=2 and len(A|B)<=pool
    # Expected overlap given observed set sizes, uniform documented island pool.
    cats=sorted(set(a.values())|set(b.values()));x=np.array([sum(v==g for v in a.values()) for g in cats]);y=np.array([sum(v==g for v in b.values()) for g in cats])
    return 1-2*c/(n+m),(n*m/pool-c)/min(n,m),float(jensenshannon(x,y,base=2)**2),np.log1p((n+m)/2)
def direct(e,carrier,min_congeners=2):
    # Identical known-native-status species for endemic counts and partner
    # disparity. If centroids and traits exist, pass only the matched carrier.
    e=e[e.taxon_group.ne('unresolved')];carrier=carrier.copy()
    if 'plant_key' not in carrier:
        lookup={x:ident('plant',x) for x in carrier.species.unique()};carrier['plant_key']=carrier.species.map(lookup)
    carrier.island_id=carrier.island_id.astype(str)
    z=e.merge(carrier[['island_id','plant_key','genus']],on=['island_id','plant_key'],validate='many_to_one')
    z=z[z.groupby(['island_id','plant_key']).partner_key.transform('nunique').ge(2)]
    links=z[['island_id','plant_key']].drop_duplicates();d=carrier.merge(links,on=['island_id','plant_key'],validate='one_to_one')
    pool=e.groupby('island_id').partner_key.nunique()
    pairs=[]
    for (i,g),t in z.groupby(['island_id','genus']):
        k=t.plant_key.nunique()
        if k<min_congeners:continue
        vv={p:dict(x[['partner_key','taxon_group']].itertuples(index=False,name=None)) for p,x in t.groupby('plant_key')}
        vals=np.array([compare_sets(vv[a],vv[b],pool[i]) for a,b in itertools.combinations(sorted(vv),2)])
        pairs.append((i,g,len(vals),*vals.mean(axis=0),np.log1p(pool[i])))
    q=pd.DataFrame(pairs,columns=['island_id','genus','n_pairs','partner_sorensen','partner_excess','partner_group_js','mean_log_partner_count','log_documented_pool'])
    return d,q
def direct_count_fit(e,known,c,g,s,T,base):
    d,p=direct(e,known)
    keys=['island_id','genus']
    if p.empty:return {'eligible_plant_island_rows':len(d),'pairs':0,'island_genus_rows':0,'islands':0,'fit':None}
    q=d.groupby(keys).agg(n_species=('species','size'),endemic_n_matched=('is_endemic','sum')).reset_index().merge(p,on=keys,validate='one_to_one').merge(c,on=keys,validate='one_to_one')
    q['endemic']=np.log1p(q.endemic_n_matched);q['status_coverage']=q.known_n/q.all_n;q['interaction_coverage']=q.n_species/q.known_n
    q=attach(q,g,s,T)
    xs=base+['interaction_coverage','mean_log_partner_count','log_documented_pool']
    ys=['endemic','partner_sorensen','partner_excess','partner_group_js']
    return {'eligible_plant_island_rows':len(d),'pairs':int(p.n_pairs.sum()),'island_genus_rows':len(p),'islands':int(p.island_id.nunique()),'fit':fit(q,ys,xs,True,groups=v.GROUPS,moment=True)}
def main(a):
    s,known,c,T,g=load_public_own(a);allraw,native,receipts=read_sources(a,s)
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    q=attach(mk_full(c),g,s,T['reported'])
    out={'scope':'Known own native species, exact source coordinates and exact name hashes. Separate relation-specific documented nonfocal diversity (flower guilds, other taxonomic orders) and focal documented partner dissimilarity. Source omission removes all associated reference keys. >=10 and expected 20-edge rarefaction; complete-case weighted genus-fixed models, no zeros for undocumented links. Direct partner niche not utilization frequency. Climate/trait comparisons only when reconstituted exact original centroids supplied.','source_receipts':receipts,'source_pins':{k:v.PINS[k] for k in ['status','traits','geo','raster','effort']},'panels':[]}
    cent=None;meta=None
    if a.sealed:
        # New encryption envelope necessarily differs from old v150 file digest;
        # requiring exact replay counts and pinned source receipt before use.
        rr=json.loads(pathlib.Path(a.recovery_receipt).read_text());assert rr['exact_archives']==103 and rr['verified_original_rows']==120388699 and rr['unique_GBIF_records']==43422124 and rr['unique_species_island_cells']==21716129
        key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
        with zipfile.ZipFile(io.BytesIO(decrypt(pathlib.Path(a.sealed).read_bytes(),key))) as z:
            meta=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
            cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
        cent=cent[cent.n_cells.ge(3)];out['centroid_recovery']=rr
    for rel in REL:
        if rel=='flower':
            orig=[d for k,d in allraw.items() if k!='nonflower'];mat=[d for k,d in native.items() if k!='nonflower']
            if not orig:continue
            raw=pd.concat(orig,ignore_index=True);nraw=pd.concat(mat,ignore_index=True)
            ee=edges(mat,rel);all_edges=edges(orig,rel)
            # Largest GloBI provider among GloBI input only. Field sources remain.
            if 'flower' in native:om,oa=omit_provider(native['flower']);oo=edges([om]+[native[k] for k in ('eu','wol') if k in native],rel)
            else:oa=None;oo=None
        else:
            if 'nonflower' not in native:continue
            raw=allraw['nonflower'].query('relation==@rel');nraw=native['nonflower'].query('relation==@rel')
            ee=edges(nraw,rel);all_edges=edges(raw,rel);om,oa=omit_provider(nraw);oo=edges(om,rel)
        p={'relation':rel,'exact_island_source':audit(all_edges,raw),'exact_native_matched':audit(ee,nraw),'provider_omission':oa,'count':[]}
        for minimum in [1,3]:
            z=q[q.known_n.ge(minimum)]
            p['count'].append({'minimum_native_species':minimum,'counts':context_fit(z,['endemic_full','native_full'],base,ee),'fraction':context_fit(z,['endemic_fraction'],base+['native_full'],ee)})
        if oo is not None and not oo.empty:
            c1=context(ee,q[q.known_n.ge(3)]);c2=context(oo,q[q.known_n.ge(3)])
            # Exact common qualifying island-genus rows for source sensitivity.
            p['provider_common_support']={'all':[],'omitted':[],'common':[]}
            for lev in ['ge10','ge20']:
                cc1,cc2=(c1,c2) if lev=='ge10' else (c1.dropna(subset=['rarefied20']),c2.dropna(subset=['rarefied20']))
                z=q[q.known_n.ge(3)].merge(cc1[['island_id','genus']],on=['island_id','genus'],validate='one_to_one').merge(cc2[['island_id','genus']],on=['island_id','genus'],validate='one_to_one')
                p['provider_common_support']['common'].append({'level':lev,'pre_model_rows':len(z),'pre_model_islands':int(z.island_id.nunique())})
                p['provider_common_support']['all']+=context_fit(z,['endemic_full','native_full'],base,ee,levels=[lev])
                p['provider_common_support']['omitted']+=context_fit(z,['endemic_full','native_full'],base,oo,levels=[lev])
        p['direct_partner']=direct_count_fit(ee,known,c,g,s,T['reported'],base)
        if cent is not None:
            p['joint']=[]
            for mode,axis in [('reported','coordinate_only'),('reported','pollination'),('strict','pollination')]:
                fields=() if axis=='coordinate_only' else j.AXES[axis]
                b=cent.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one');b=b.dropna(subset=list(fields))
                qq,_=j.build(b,meta['env'],c,fields,3);qq=attach(qq,g,s,T[mode])
                ys=['endemic','raw','excess']+(['functional'] if fields else [])
                xs=[k for z in v.GROUPS.values() for k in z]+v.BASE+(['trait_coverage'] if fields else [])
                R={'axis':axis,'mode':mode,'context':context_fit(qq,ys,xs,ee)}
                d,pa=direct(ee,b,2)
                if not pa.empty:
                    z,_=j.build(d,meta['env'],c,fields,2);z=z.merge(pa,on=['island_id','genus'],validate='one_to_one')
                    nc=cent.groupby(['island_id','genus']).size().rename('n_coord_full').reset_index()
                    nt=b.groupby(['island_id','genus']).size().rename('n_trait_full').reset_index()
                    z=z.merge(nc,on=['island_id','genus'],validate='one_to_one').merge(nt,on=['island_id','genus'],validate='one_to_one')
                    assert z.n_species.le(z.n_trait_full).all() and z.n_trait_full.le(z.n_coord_full).all()
                    z['coordinate_coverage']=z.n_coord_full/z.known_n;z['trait_coverage']=z.n_trait_full/z.n_coord_full
                    z['interaction_coverage']=z.n_species/z.n_trait_full
                    z=attach(z,g,s,T[mode])
                    R['direct']=fit(z,ys+['partner_sorensen','partner_excess','partner_group_js'],xs+['interaction_coverage','mean_log_partner_count','log_documented_pool'],True,groups=v.GROUPS,moment=True)
                p['joint'].append(R)
        out['panels'].append(p)
        print('RELATION',rel,p['exact_native_matched'],p['direct_partner']['islands'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    a={'a':'x','b':'y'};b={'a':'x','c':'x'}
    x=compare_sets(a,b,4);assert x[0]==.5 and x[1]==0 and 0<x[2]<1
    d=pd.DataFrame({'island_id':['i']*4,'plant_key':['p','p','q','q'],'plant_genus':['A','A','B','B'],'partner_key':['1','2','1','3'],'partner_kingdom':['Animalia']*4,'partner_order':['Diptera','Hymenoptera','Coleoptera','Diptera'],'relation':['plant_consumption']*4})
    x=edges(d,'plant_consumption');assert len(x)==4 and x[x.partner_key.eq('1')].taxon_group.eq('unresolved').all()
    # Compare optimized exact exclusion to brute force on synthetic overlaps.
    d=pd.DataFrame([(i,g,str(g)+str(p),str(v),'x' if v%2 else 'y') for i in ['I'] for g in ['A','B','C','D'] for p in range(3) for v in range(p,p+4)],columns=['island_id','plant_genus','plant_key','partner_key','taxon_group'])
    q=pd.DataFrame({'island_id':['I']*5,'genus':['A','B','C','D','E']})
    a=context(d,q)
    assert len(a)==5
    for m in a.itertuples(index=False):
        y=d[d.plant_genus.ne(m.genus)];c=y.taxon_group.value_counts().to_numpy();z=c/c.sum()
        assert np.isclose(m.entropy,-sum(z*np.log(z))) and np.isclose(m.rarefied20,rare(len(y),tuple(sorted(map(int,c)))))
        assert np.isclose(m.log_documented_plants,np.log1p(y.plant_key.nunique()))
    print('PASS exact positive edge union, conflict resolution, optimized focal exclusion and observed-pool overlap null')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','flower','flower-receipt','eu','eu-receipt','wol','wol-receipt','nonflower','nonflower-receipt','sealed','key','recovery-receipt','output']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
