"""Regional influence and joint support in matched original species carriers."""
import pandas as pd,numpy as np,gzip,json
from assurance import O,K,D,G,prep_interactions,model,sup
from assurance import readtraits,load,context
Y=['guild_change_anchor','within_replacement_anchor','identity_equal_anchor']
def main():
 n,l,reg=load();T=readtraits()
 q=pd.read_csv(O/'assurance_pair_context.csv.gz',low_memory=False)
 pairs=[('candidate_auto','autofertility'),('candidate_auto','raz_af_fruit')] if 'raz_af_fruit' in T else [('candidate_auto','autofertility')]
 if 'combined_bag_cross' in T:pairs.append(('candidate_auto','combined_bag_cross'))
 result={};mom={};receipt={}
 for a,b in pairs:
  common=T[a].index.intersection(T[b].index)
  z=q.copy()
  for k in (a,b):
   s=context(n,T[k].loc[common],k,5,3)
   v=pd.Series(pd.MultiIndex.from_frame(z[['i','genus']]).map(s),index=z.index,dtype=float)
   w=pd.Series(pd.MultiIndex.from_frame(z[['j','genus']]).map(s),index=z.index,dtype=float)
   z[k]=(v+w)/2
  for m in (2,3):
   w=z[z.degree.ge(m)].copy();co=w[w.conspecific];w=w[~w.conspecific].copy()
   for y in ['guild_change','within_replacement','identity_equal']:
    lut={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
    def f(r):
     v=[lut[t] for t in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if t in lut];return np.mean(v) if v else np.nan
    w[y+'_anchor']=w[y]-w.apply(f,axis=1)
   for k in (a,b):
    for spec,extra in [('FD',[]),('terrain',G)]:
     tt=[k,'fd','local_backup']+D+extra;inter=[(k,'fd','af_fd')]+([(k,'log_distance','af_distance')] if extra else [])
     d=w.dropna(subset=Y+[a,b,'fd','local_backup']+D+extra).groupby(K)[Y+tt].mean().reset_index()
     tag=f'{a}__{b}/m{m}/{k}/{spec}'
     counts={}
     for subset,x in [('all',d)]+[(f'omit_{i}',d[d.block.ne(i)]) for i in sorted(d.block.unique())]:
      zz=prep_interactions(x,inter);terms=tt+[c[2] for c in inter]
      for y in Y:
       r,v=model(zz,y,terms,['mean',k,'af_fd','af_distance'])
       p=tag+'/'+subset+'/'+y;result[p]=r
       if v is not None:mom[p]=v
      r=result[tag+'/'+subset+'/'+Y[0]]
      if r['status']=='fit':counts[subset]=r['coefficients']['af_fd']['beta']
     receipt[tag]={'units':len(d),'blocks':d.block.nunique(),'full':counts.get('all'),'leave_block_n':sum(k.startswith('omit_') for k in counts),'leave_block_negative':sum(k.startswith('omit_') and v<0 for k,v in counts.items()),'leave_block_range':[min(v for k,v in counts.items() if k.startswith('omit_')),max(v for k,v in counts.items() if k.startswith('omit_'))] if any(k.startswith('omit_') for k in counts) else None}
 data=dict(support=receipt,results=result,moments=mom)
 (O/'robust_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
 print(receipt,'fits',len(mom),flush=True)
if __name__=='__main__':main()
