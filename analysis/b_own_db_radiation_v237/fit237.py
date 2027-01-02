"""Reconstitute exact v236 membership and classify independent experimental endpoints.
No individual native/trait/interaction rows leave owner. Cross-denominators and
bag/open denominators remain different; self-compatibility never equals autonomy.
"""
from pathlib import Path
import sys,collections,json,gzip,base64,hashlib
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v237_owner';R=H/'results';R.mkdir(exist_ok=True)
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v236'))
from build236 import Tree,tree_groups,categorical,geo_data
from fit236 import getstage,add,stage,M,mom,py
def maps():
 d=pd.read_csv(P/'restore_v212/v212_owner/razanajatovo_experiments.csv.gz')
 extra=pd.read_csv(O/'v229/island_experiments.csv')
 extra=extra[extra.auto_fs.ge(0)&extra.cross_fs.gt(0)].assign(Data_source=lambda x:x.source,af_fruit=lambda x:(x.auto_fs/x.cross_fs).clip(0,1))
 # Same original paper may occur in later compendia; no duplicate species-study weight:
 # existing Raz record takes precedence over extra record for same species (conservative).
 extra=extra[~extra.species.isin(d[d.af_fruit.notna()].species)]
 p=pd.DataFrame([('Dendrolobium umbellatum',2.6,.6,3.),('Vigna marina',4.,3.8,4.6),('Hibiscus tiliaceus',52.2,47.8,53.),('Thespesia populnea',5.8,11.2,14.2)],columns=['species','bag','cross','handself'])
 p['Data_source']='Yomai_Williams_2021_PMC8317631_Table4'
 p['af_seed']=(p.bag/p.cross).clip(0,1);p['sc_seed']=(p.handself/p.cross).clip(0,1)
 # open treatment was emasculated; not comparable to intact open control.
 raw=pd.concat([d,extra[['species','Data_source','af_fruit']],p[['species','Data_source','af_seed','sc_seed']]],ignore_index=True)
 maps={k:raw.dropna(subset=[k]).groupby(['species','Data_source'])[k].median().groupby('species').median().to_dict() for k in ['af_fruit','af_seed','sc_fruit','sc_seed']}
 # Site-specific exclusion vs open, never transport a local study to a different island.
 loc=pd.read_csv(P/'v227_owner/local_assays227.csv.gz')
 loc=loc[loc.comparison.eq('auto_vs_open')&loc.retained.notna()].copy()
 loc=loc[loc.retained.between(0,1)]
 local={}
 for k,ends in [('local_fruit',['exclusion_fruit']),('local_seed',['exclusion_spfl','exclusion_spofl','exclusion_spfr','exclusion_spofr','exclusion_spp'])]:
  w=loc[loc.endpoint.isin(ends)]
  local[k]=w.groupby(['island_id','species','study']).retained.median().groupby(['island_id','species']).median().to_dict()
 # Hand-self vs cross independent sensitivity, not autonomy.
 bs=pd.read_csv(O/'v229/sources/BSdb_Zell_df_12_29_23.csv',low_memory=False)
 bs['species']=bs.Genus.str.strip()+' '+bs.Species.str.strip();bs['isi']=pd.to_numeric(bs.ISI_value,errors='coerce')
 bs=bs[bs.ISItype.isin(['ISIfruits','ISIseeds'])&bs.isi.between(0,1)&bs['bs.Source'].notna()&bs.Infrasp.isna()]
 bs['retained']=1-bs.isi
 for k,e in [('zell_sc_fruit','ISIfruits'),('zell_sc_seed','ISIseeds')]:
  maps[k]=bs[bs.ISItype.eq(e)].groupby(['species','bs.Source']).retained.median().groupby('species').median().to_dict()
 return maps,local,{'raz_rows':len(d),'additional_island_fruit_species':int(extra.species.nunique()),'pohnpei_native_seed_species':len(p),'endpoint_species':{k:len(m) for k,m in maps.items()},'local_species_island':{k:len(m) for k,m in local.items()}}
def main():
 maps,local,receipt=maps0()
 n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 n=n[n.species.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+')].copy()
 geo,ag=geo_data();n=n.merge(geo[['island_id','reg']],on='island_id',how='left',validate='many_to_one')
 old=pd.read_csv(P/'v236_owner/lineages.csv.gz',low_memory=False);out=[]
 rec={}
 for sc,u in [('island','island_id'),('arch','reg')]:
  groups=collections.defaultdict(dict);where=collections.defaultdict(set)
  for x in n[['island_id','reg','species','genus','strict','status_known']].itertuples(index=False):
   unit=getattr(x,u)
   if pd.isna(unit):continue
   groups[(unit,x.genus)][x.species]=True;where[(unit,x.species)].add(x.island_id)
  # Per-species local experimental ratios aggregated across actual observed islands only.
  locmaps={k:{} for k in local}
  for (unit,s),ids in where.items():
   for k,m in local.items():
    a=[m[(i,s)] for i in ids if (i,s) in m]
    if a:locmaps[k][(unit,s)]=float(np.median(a))
  for tr in ['genus','GBOTB','GBMB']:
   t=None
   if tr!='genus':
    t=Tree(P/'v221_trees'/f'{tr}.tre');t.nleaf=np.zeros(len(t.p),int);t.nleaf[t.leaf]=1
    for j in range(len(t.p)-1,0,-1):t.nleaf[t.p[j]]+=t.nleaf[j]
   rows=[]
   for (unit,gen),z in groups.items():
    sp=list(z) if t is None else [s for s in z if s in t.tips]
    if not sp:continue
    gg={-1:sp} if t is None else tree_groups(t,sp)
    for node,ss in gg.items():
     row={'scale':sc,'tree':tr,'pair':unit,'genus':gen,'node':node,'n_check':len(ss)}
     for k,m in maps.items():row[k],row[k+'_n']=categorical([m.get(s,np.nan) for s in ss])
     for k,m in locmaps.items():row[k],row[k+'_n']=categorical([m.get((unit,s),np.nan) for s in ss])
     rows.append(row)
   a=pd.DataFrame(rows);out.append(a);print(sc,tr,len(a),flush=True)
  del groups,where,locmaps
 q=old.merge(pd.concat(out),on=['scale','tree','pair','genus','node'],how='outer',validate='one_to_one',indicator=True)
 assert q._merge.eq('both').all() and q.n.eq(q.n_check).all()
 q=q.drop(columns=['_merge','n_check'])
 q.to_csv(O/'lineages237.csv.gz',index=False)
 # Native and known-strict species coverage (not just source list size).
 receipt['native_assay_species']={k:len(set(m)&set(n.species)) for k,m in maps.items()}
 receipt['strict_assay_species']={k:len(set(m)&set(n[n.strict].species)) for k,m in maps.items()}
 receipt['local_native_assay_species']={k:len(set(s for i,s in m)&set(n.species)) for k,m in local.items()}
 receipt['native']=json.loads((P/'v236_owner/build_receipt.json').read_text())['native']
 print('coverage',receipt,flush=True)
 for (sc,tr),d in q.groupby(['scale','tree']):
  for ori,w in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
   for trt in list(maps)+list(local):
    for cov in [1.,.5]:
     key=f'{sc}/{tr}/{ori}/{trt}/{cov}'
     z=getstage(key,w,trt,cov)
     if z.empty or z.state.nunique()<2:continue
     z=z.copy();z['dependent']=z.state.eq('D').astype(float);z['log_strict']=np.log1p(z.strict);z['log_total']=np.log1p(z.n)
     matched=z.groupby('pair').dependent.nunique();m=z[z.pair.isin(matched[matched.eq(2)].index)]
     if m.pair.nunique()>=10 and m.groupby('dependent').strict.sum().min()>0:add('stage/'+key,m,['log_strict','log_total'],['dependent'],within=True)
 # Same measured plants for BOTH responses: direct standardized climate-minus-guild slopes.
 p=pd.read_csv(P/'v236_owner/niches.csv.gz',low_memory=False)
 p['log_strict']=np.log1p(p.sample_strict);p['log_sample_n']=np.log1p(p.sample_n);p['logclim']=np.log1p(p.clim)
 for (sc,tr),d in p[p.panel.eq('joint')].groupby(['scale','tree']):
  for ori,z in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
   x=['af','backup_excess','fd','pooldegree','log_sample_n','sample_cov'];geo0=['area','outer','frag250','het','abs_lat']
   for k,w in [('all',z),('complete',z[z.network_coverage.eq(1)&z.sample_cov.ge(.5)])]:
    b=f'contrast/{sc}/{tr}/{ori}/{k}';ys=['logclim','guild','log_strict'];inter=[('af','backup_excess')]
    add(b+'/reduced',w,ys,x,inter)
    add(b+'/full',w,ys,x+geo0,inter)
    if sc=='island':add(b+'/within',w,ys,x,inter,True)
    # Equal geographic blocks to prevent domination by large archipelagos.
    from model220 import fit
    r,m=fit(w,ys,x+geo0,inter,'arch');M[b+'/equal_arch']=r
    if m:mom[b+'/equal_arch']=m
 result={'receipt':receipt,'stage':stage,'models':M,'moments':mom}
 raw=gzip.compress(json.dumps(result,allow_nan=False,separators=(',',':'),default=py).encode(),mtime=0);(O/'result237.json.gz').write_bytes(raw)
 for f in R.glob('replay.part*'):f.unlink()
 for i,j in enumerate(range(0,len(raw),24000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+24000]))
 (R/'receipt.json').write_text(json.dumps({'receipt':receipt,'fits':len(mom),'attempts':len(M),'stage_panels':len(stage),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
 print('fits',len(mom),'panels',len(stage),flush=True)
maps0=maps
if __name__=='__main__':main()
