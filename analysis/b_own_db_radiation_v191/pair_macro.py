"""Observed visitor guild divergence across geographic partitions.
Same-species island pairs quantify geographic turnover without species identity
change; distinct congeneric native species with disjoint recorded island ranges
are observable distribution partitions, NOT proven speciation events.
"""
import argparse,collections,itertools,json,gzip,pathlib,sys
import numpy as np,pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v190'),str(HERE.parent/'b_own_db_radiation_v189')]
from pool import load_network,native,registry,pool_context,K,fit,GEO,ident
from observed_niche import metrics
from recover import recover
def hav(a,b):
    p,q=np.deg2rad(a[0]),np.deg2rad(b[0]);dp=q-p;dl=np.deg2rad(b[1]-a[1])
    return 6371*2*np.arcsin(min(1,np.sqrt(np.sin(dp/2)**2+np.cos(p)*np.cos(q)*np.sin(dl/2)**2)))
def build(p,n,l,reg,minv):
    status=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    status=status[status.origin_status.eq('native')&status.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
    assert not status.duplicated(['island_id','species']).any()
    ranges=n.groupby('species').island_id.agg(set).to_dict()
    t=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved')).merge(status,on=['island_id','species'],validate='many_to_one')
    prof=[]
    for (i,g,s),z in t.groupby(['island_id','genus','species']):
        v=z[['visitor_key','guild']].drop_duplicates();w=v[v.guild.ne('unresolved')]
        if len(w)<minv or len(w)/len(v)<.5:continue
        prof.append(dict(island_id=i,genus=g,species=s,endemic=int(z.endemic_status.iloc[0]=='endemic'),degree=len(w),target_studies=z.study.nunique(),classified=len(w)/len(v),profile=(set(w.visitor_key),w.guild.value_counts().to_dict(),set(z.study))))
    d=pd.DataFrame(prof)
    geo=pd.read_csv(p/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str});geo=geo[geo.panel.eq('full')][K+GEO+['block','assurance','assurance_n']]
    ctx=pool_context(n,l,reg)
    geo=geo.merge(ctx,on=K,validate='one_to_one')
    geo=geo[geo.plants.ge(5)&geo.genera.ge(3)&geo.visitors.ge(8)&geo.links.ge(10)&geo.pool_classified.ge(.5)]
    g=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str},usecols=['island_id','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    coords={i:(a,b) for i,a,b in g.reset_index().itertuples(index=False,name=None)}
    d=d.merge(geo,on=K,validate='many_to_one')
    # Two comparisons: within island and across islands in same spatial block,
    # max 1000km. No inference from an unrecorded visitor as an absent visitor.
    rows=[];counter=collections.Counter();pairs=set()
    for (genus,block),q in d.groupby(['genus','block']):
        for a,b in itertools.combinations(q.to_dict('records'),2):
            i,j=a['island_id'],b['island_id'];s,u=a['species'],b['species']
            same=i==j;cons=s==u
            if same and cons:continue
            if i not in coords or j not in coords:continue
            dist=hav(coords[i],coords[j])
            if not np.isfinite(dist) or dist>1000:continue
            if same:kind='within_island_congeners'
            elif cons:kind='between_island_same_species'
            elif not ranges[s]&ranges[u]:kind='between_island_disjoint_congeners'
            else:kind='between_island_overlapping_congeners'
            jacc,hell,shared=metrics(a['profile'],b['profile'])
            pair='|'.join(sorted((i,j)));sp='|'.join(sorted((s,u)))
            x=dict(island_id=pair,genus=genus,block=block,kind=kind,species_pair=sp,n_species=2,endemic_n=a['endemic']+b['endemic'],jaccard=jacc,hellinger=hell,shared_study=float(shared),
                   disjoint=float(kind=='between_island_disjoint_congeners'),between=float(not same),different=float(not cons),log_distance=np.log1p(dist),log_degree=np.log1p(min(a['degree'],b['degree'])),log_studies=np.log1p(min(a['target_studies'],b['target_studies'])),classified=min(a['classified'],b['classified']))
            for c in GEO+['pool_simp','pool_log_visitors','pool_coverage','pool_log_studies','pool_classified','assurance','assurance_n']:
                x[c]=np.mean([a[c],b[c]])
            rows.append(x);counter[kind]+=1;pairs.add((kind,genus,sp))
    w=pd.DataFrame(rows)
    # Equal weights by genus x geographic-pair x comparison class. This is
    # deliberately an aggregate unit, avoiding combinatorial large-genus bias.
    group=['island_id','genus','block','kind']
    rep=w.groupby(group).agg(pair_n=('species_pair','size'),**{c:(c,'mean') for c in w.columns if c not in group+['species_pair']}).reset_index()
    uniq=d[['island_id','species']].drop_duplicates()
    receipt=dict(qualified_profiles=len(prof),after_nonfocal_support=len(d),plant_species=d.species.nunique(),islands=d.island_id.nunique(),genera=d.genus.nunique(),raw_pair_rows=len(w),classes={k:dict(raw_pair_rows=len(z),geographic_pairs=z.island_id.nunique(),genera=z.genus.nunique(),blocks=z.block.nunique(),unique_species_pairs=z.species_pair.nunique(),at_least_one_endemic_pairs=int(z.endemic_n.gt(0).sum()),shared_study_pairs=int(z.shared_study.sum())) for k,z in w.groupby('kind')},aggregate_rows=len(rep))
    return w,rep,receipt
def run(p,o,external=None,locality=None):
    n=native(p);l,reg,_=load_network(p,n,True)
    extra,a=recover(p,n,l,external);l=pd.concat([l,extra],ignore_index=True)
    if locality:
        loc=pd.read_csv(locality,keep_default_na=False,dtype={'island_id':str});keys=['island_id','plant_key','visitor_key']
        loc=loc.merge(l[keys].drop_duplicates(),on=keys,how='left',indicator=True);l=pd.concat([l,loc[loc._merge.eq('left_only')][l.columns]],ignore_index=True)
    g=pd.read_csv(p/'recovered_176/v176_network/global.csv.gz',keep_default_na=False)
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    g=g.merge(names,on='plant_key',validate='many_to_one');g=g[g.plant_genus.eq(g.genus)]
    reg=registry(g,l)
    r,m={},{};support={'alias_recovery':a,'panels':{}}
    def add(key,z,y,terms,inter,focus):
        # Fit() expects integer endemic rows. Aggregate mean endemic_n is
        # not a count; report raw pair coverage separately below.
        z=z.copy();z['endemic_n']=0;z['n_species']=2
        a,b=fit(z,y,terms,inter,focus);r[key]=a
        if b is not None:m[key]=b
    for minv in [2,3]:
        w,rep,receipt=build(p,n,l,reg,minv);support['panels'][str(minv)]=receipt
        print('SUPPORT',minv,receipt,flush=True)
        w.to_csv(o/f'private_pairs_{minv}.csv.gz',index=False)
        # Within and disjoint across island: compare at fixed observed pool
        # simplicity; no geographic distance control here (structural zero in
        # sympatry), include distance only in the separate cross-island model.
        z=rep[rep.kind.isin(['within_island_congeners','between_island_disjoint_congeners'])].copy()
        base=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','log_degree','log_studies','classified','shared_study']
        for label,z1 in [('all',z),('congener_class_overlap',z[z.groupby('genus').kind.transform('nunique').eq(2)])]:
            key=f'{minv}/{label}/'
            add(key+'guild',z1,['hellinger'],base+['pool_simp','between'],('pool_simp','between'),['pool_simp','between','pool_simp:between'])
            add(key+'identity',z1,['jaccard'],base+['pool_simp','between'],('pool_simp','between'),['pool_simp','between','pool_simp:between'])
            red=['area','outer_gap','fragment','climate_heterogeneity','pool_log_visitors','log_degree','shared_study']
            add(key+'reduced_guild',z1,['hellinger'],red+['pool_simp','between'],('pool_simp','between'),['pool_simp','between','pool_simp:between'])
        # Cross-island conspecific benchmark: same region/pair and genus with
        # both comparison classes. Compute paired guild-distance contrast.
        a1=rep[rep.kind.eq('between_island_disjoint_congeners')]
        b1=rep[rep.kind.eq('between_island_same_species')]
        pair=a1.merge(b1,on=['island_id','genus','block'],suffixes=('','_same'),validate='one_to_one')
        pair['guild_excess']=pair.hellinger-pair.hellinger_same;pair['identity_excess']=pair.jaccard-pair.jaccard_same
        receipt['matched_same_species_reference']={'rows':len(pair),'geographic_pairs':pair.island_id.nunique(),'genera':pair.genus.nunique(),'blocks':pair.block.nunique(),'mean_guild_excess':float(pair.guild_excess.mean()) if len(pair) else None}
        if len(pair):
            for y in ['guild_excess','identity_excess']:
                add(f'{minv}/matched_reference/{y}',pair,[y],['log_distance','pool_log_visitors','log_degree','pool_simp'],None,['pool_simp','log_distance'])
        # Direct between-island comparison when exact paired baseline is scarce:
        # isolate disjoint congeners against conspecifics in the same region,
        # correcting for island geographic distance.
        cross=rep[rep.kind.isin(['between_island_disjoint_congeners','between_island_same_species'])].copy()
        cross=cross[cross.groupby('genus').kind.transform('nunique').eq(2)]
        add(f'{minv}/cross_reference/guild',cross,['hellinger'],['log_distance','pool_log_visitors','pool_coverage','log_degree','shared_study','pool_simp','disjoint'],('pool_simp','disjoint'),['pool_simp','disjoint','pool_simp:disjoint'])
    out={'support':support,'attempted':len(r),'fitted':len(m),'models':r}
    (o/'pair_macro.json').write_text(json.dumps(out,allow_nan=False,indent=2,default=lambda x:x.item()))
    (o/'pair_moments.gz').write_bytes(gzip.compress(json.dumps(m,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--external',type=pathlib.Path);a.add_argument('--locality',type=pathlib.Path);v=a.parse_args();v.out.mkdir(exist_ok=True,parents=True);run(v.private,v.out,v.external,v.locality)
