"""Same species, same island-pair carriers: distinguish binary annotation,
continuous assay, and pollen limitation rather than comparing different pools."""
import numpy as np,pandas as pd,json,gzip
from assurance import O,P,K,readtraits,context,load,prep_interactions,model,sup,Y,D,G
def main():
 n,l,reg=load();T=readtraits();q=pd.read_csv(O/'assurance_pair_context.csv.gz',low_memory=False)
 observed=l[['island_id','genus','species']].drop_duplicates();out={};mom={};receipt={};contrasts={}
 comparisons=[('candidate_auto','autofertility'),('candidate_sc','autofertility'),('autofertility','pollen_deficit'),('exclusion_open','pollen_deficit')]
 if 'combined_bag_cross' in T:comparisons += [('candidate_auto','combined_bag_cross'),('combined_bag_cross','pollen_deficit')]
 if 'raz_af_fruit' in T:comparisons += [('candidate_auto','raz_af_fruit'),('raz_af_fruit','pollen_deficit'),('raz_af_fruit','autofertility')]
 for a,b in comparisons:
  common=T[a].index.intersection(T[b].index)
  key=a+'__'+b;contrasts[key]={'shared_species':len(common),'shared_network_species':int(common.isin(l.species).sum()),'correlation':float(T[a].loc[common].corr(T[b].loc[common])) if len(common)>2 else None}
  for typ,frame,minimum,ming in [('native',n,5,3),('observed',observed,3,2),('native_low',n,3,2)]:
   z=q.copy()
   for k in (a,b):
    u=context(frame,T[k].loc[common],k,minimum,ming)
    c=pd.Series(pd.MultiIndex.from_frame(z[['i','genus']]).map(u),index=z.index,dtype=float)
    e=pd.Series(pd.MultiIndex.from_frame(z[['j','genus']]).map(u),index=z.index,dtype=float)
    z[k+'_matched']=(c+e)/2
   assert z[a+'_matched'].notna().equals(z[b+'_matched'].notna())
   for m in (1,2,3):
    w=z[z.degree.ge(m)].copy();co=w[w.conspecific];w=w[~w.conspecific].copy()
    for y in ['guild_change','within_replacement','identity_equal']:
     lut={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
     def f(r):
      v=[lut[t] for t in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if t in lut];return np.mean(v) if v else np.nan
     w[y+'_anchor']=w[y]-w.apply(f,axis=1)
    w=w.dropna(subset=[a+'_matched',b+'_matched'])
    for panel,ys in [('pool',Y),('anchor',['guild_change_anchor','within_replacement_anchor','identity_equal_anchor'])]:
     ww=w.dropna(subset=ys)
     tag=f'{key}/{typ}/m{m}/{panel}';receipt[tag]=sup(ww)
     for label in (a,b,'joint'):
      if label=='joint':
       cols=[a+'_matched',b+'_matched'];tt=cols+['fd','local_backup']+D;inter=[(c,'fd',c+'_fd') for c in cols];focus=['mean']+tt+[x[2] for x in inter]
      else:tt=[label+'_matched','fd','local_backup']+D;inter=[(label+'_matched','fd',label+'_matched_fd')];focus=['mean']+tt+[x[2] for x in inter]
      # Exactly same complete case support, including other endpoint.
      zz=ww.dropna(subset=ys+[a+'_matched',b+'_matched','fd','local_backup']+D).groupby(K)[ys+tt].mean().reset_index()
      zz=prep_interactions(zz,inter);terms=tt+[x[2] for x in inter]
      for y in ys:
       name=tag+'/'+label+'/'+y;r,v=model(zz,y,terms,focus);out[name]=r
       if v is not None:mom[name]=v
      ks=[tag+'/'+label+'/'+y for y in ys]
      if all(out[x]['status']=='fit' for x in ks):
       for j in out[ks[0]]['coefficients']:assert abs(sum(out[x]['coefficients'][j]['beta'] for x in ks))<1e-8
 d=dict(overlap=contrasts,support=receipt,results=out,moments=mom)
 (O/'common_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
 print('overlap',contrasts,'fits',len(mom),'attempts',len(out),flush=True)
 for k,r in out.items():
  if '/native/' in k and '/anchor/' in k and k.endswith('guild_change_anchor') and r['status']=='fit':
   print(k,r['support'],{i:v for i,v in r['coefficients'].items() if 'matched' in i},flush=True)
if __name__=='__main__':main()
