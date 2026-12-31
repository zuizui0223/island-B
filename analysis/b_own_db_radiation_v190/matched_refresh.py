"""Same-carrier audit of September GloBI refresh, with old/new pool descriptors
and effort covariates swapped separately, and a new-release-only sensitivity.
No source is treated as an independent biological replication."""
import argparse,pathlib,sys,json,gzip
import pandas as pd,numpy as np
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'b_own_db_radiation_v189'))
from pool import load_network,pool_context,native,ident,K,fit,GEO
KEY=K+['panel'];LINK=['island_id','plant_key','visitor_key']
PRED=['pool_simp','pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage']
def adequate(d,level):
    p,g,v,l=(10,5,10,20) if level=='strict' else (5,3,8,10)
    return d.plants.ge(p)&d.genera.ge(g)&d.visitors.ge(v)&d.links.ge(l)&d.pool_classified.ge(.5)
def main(p,o):
    n=native(p);old,oldreg,_=load_network(p,n,False);new,newreg,_=load_network(p,n,True)
    b=old[LINK].drop_duplicates();a=new[LINK].drop_duplicates()
    x=a.merge(b,on=LINK,how='left',indicator=True);added=x[x._merge.eq('left_only')].drop(columns='_merge')
    assert len(a)==len(b)+len(added)
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda d:d.species.map(lambda v:ident('plant',v)))
    sep=pd.read_csv(p/'v189_source/new_local.csv.gz',keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
    sep=sep[sep.plant_genus.eq(sep.genus)].merge(n,on=['island_id','species','genus'],validate='many_to_one')
    oldsep=sep[LINK].drop_duplicates().merge(b,on=LINK,how='left',indicator=True)
    assert oldsep._merge.eq('left_only').sum()==len(added)
    cohort={'old_native_plants':old.plant_key.nunique(),'updated_native_plants':new.plant_key.nunique(),
            'old_visitors':old.visitor_key.nunique(),'updated_visitors':new.visitor_key.nunique(),
            'added_island_plant_pairs':len(added[['island_id','plant_key']].drop_duplicates()),
            'added_island_visitor_pairs':len(added[['island_id','visitor_key']].drop_duplicates()),
            'new_release_overlap_pairs':int(oldsep._merge.eq('both').sum()),
            'new_release_only_pairs':len(added),'new_release_native_islands':sep.island_id.nunique(),
            'added_pairs_by_existing_registry_guild':added.visitor_key.map(newreg).fillna('unresolved').value_counts().to_dict(),
            'new_release_native_pollination_asserted_pairs':len(sep[sep.relation.eq('pollination')][LINK].drop_duplicates()),
            'added_native_pollination_asserted_pairs':len(sep[sep.relation.eq('pollination')][LINK].drop_duplicates().merge(added,on=LINK)),
            'shared_visitor_keys_classification_changed':sum(oldreg.get(k)!=newreg.get(k) for k in set(old.visitor_key)),
            'newly_classified_previous_visitor_keys':sum(k not in oldreg and k in newreg for k in set(old.visitor_key)),
            'previously_classified_now_unresolved':sum(k in oldreg and k not in newreg for k in set(old.visitor_key))}
    print('source audit',cohort,flush=True)
    prev=pd.read_csv(p/'v189_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    curr=pd.read_csv(p/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    assert not prev.duplicated(KEY).any() and not curr.duplicated(KEY).any()
    outs=['n_species','endemic_n','endemic_log','climate_log','floral','split_density','BM','OU','assurance','assurance_n','log_n','coverage','mean_cells']+GEO
    zz=prev[KEY+outs].merge(curr[KEY+outs],on=KEY,suffixes=('_prev','_curr'),validate='one_to_one')
    assert len(zz)==len(prev)==len(curr)
    for k in outs:assert np.allclose(zz[k+'_prev'],zz[k+'_curr'],equal_nan=True),k
    m={};r={};support={}
    def add(k,w,y,t,inter,focus):
        z,a=fit(w,y,t,inter,focus);r[k]=z
        if a is not None:m[k]=a
    fresh=pool_context(n,sep,newreg)
    # retain only outcomes/geography, replace pool descriptor with fresh archive only
    original=[c for c in prev if c not in fresh.columns or c in K]
    sd=prev[original].merge(fresh,on=K,how='left',validate='many_to_one')
    for level in ['strict','moderate']:
      a=prev[adequate(prev,level)];b=curr[adequate(curr,level)]
      q=a.merge(b[KEY+PRED],on=KEY,suffixes=('','_new'),validate='one_to_one')
      support[level]={'prev_rows':len(a[KEY].drop_duplicates()),'updated_rows':len(b[KEY].drop_duplicates()),'shared_rows':len(q),'panels':{}}
      for panel in ('full','climate','dated','color_augmented'):
        y=['endemic_log']+(['climate_log'] if panel!='full' else [])+(['floral'] if panel=='color_augmented' else [])+(['split_density','BM','OU'] if panel=='dated' else [])
        controls=GEO+PRED[1:]+['coverage']+([] if panel=='full' else ['mean_cells'])
        red=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
        z=q[q.panel.eq(panel)].dropna(subset=y+controls+PRED+[c+'_new' for c in PRED]).copy()
        # all source variants retain the same pre-fit carrier and predictor/outcome transformation;
        # fit() additionally requires repeated genera and adequate spatial blocks.
        d=z[['pool_simp','pool_simp_new']].drop_duplicates()
        support[level]['panels'][panel]={'shared_eligible_rows':len(z),'shared_eligible_islands':z.island_id.nunique(),
            'mean_abs_pool_simp_change_over_unique_values':float(np.mean(abs(d.pool_simp-d.pool_simp_new))) if len(d) else None,
            'pool_simp_distinct_value_correlation':float(d.corr().iloc[0,1]) if len(d)>2 and d.std().min()>0 else None}
        for mode,c in [('base',controls),('reduced',red)]:
          for pp,cc in [('old','old'),('new','old'),('old','new'),('new','new')]:
            w=z.copy()
            if pp=='new':w['pool_simp']=w.pool_simp_new
            if cc=='new':
                for k in PRED[1:]:w[k]=w[k+'_new']
            tag=f'{level}/{panel}/{mode}/{pp}_predictor_{cc}_controls/'
            add(tag+'direct',w,y,c+['pool_simp'],None,['pool_simp'])
            az=w.dropna(subset=['assurance','assurance_n'])
            add(tag+'assurance',az,y,c+['pool_simp','assurance','assurance_n'],('pool_simp','assurance'),['pool_simp','assurance','pool_simp:assurance'])
        # New-release-only corresponds to a smaller positive record set, NOT an independent validation.
        w=sd[sd.panel.eq(panel)&adequate(sd,level)]
        for mode,c in [('base',controls),('reduced',red)]:
            add(f'{level}/{panel}/release_only/{mode}/direct',w,y,c+['pool_simp'],None,['pool_simp'])
            add(f'{level}/{panel}/release_only/{mode}/assurance',w,y,c+['pool_simp','assurance','assurance_n'],('pool_simp','assurance'),['pool_simp','assurance','pool_simp:assurance'])
      print(level,support[level],flush=True)
    report={'cohort':cohort,'fixed_outcomes':True,'support':support,'attempted':len(r),'fitted':len(m),'models':r}
    o.mkdir(parents=True,exist_ok=True);default=lambda x:x.item()
    (o/'matched_refresh.json').write_text(json.dumps(report,indent=2,allow_nan=False,default=default))
    # Store full moments privately; compact replay generated with the same
    # contract as main model output.
    raw=gzip.compress(json.dumps(m,default=default,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for f in o.glob('matched_moments.gz.part*'):f.unlink()
    for i in range(0,len(raw),45000):(o/f'matched_moments.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
