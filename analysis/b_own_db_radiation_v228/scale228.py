"""Scale interaction on common archipelagos (and common genera), with raw age-adjusted contrasts.
The two responses use the identical non-missing pair carrier."""
from model228 import *
def main():
 a=pd.read_csv(O/'pairs228.csv.gz',low_memory=False)
 r=json.load(gzip.open(O/'result228.json.gz'))
 M=r['models'];mom=r['moments']
 def add(tag,q,ys,xs,ints=[],within=False):
  cols=list(dict.fromkeys(ys+xs));key=['block','origin','pair','i','j','genus']
  q=q.dropna(subset=cols).groupby(key+['sa','sb'])[cols].mean().reset_index().groupby(key)[cols].mean().reset_index()
  m,v=fit(q,ys,xs,ints,'pair',within);M[tag]=m
  if v:mom[tag]=v
 for (mode,tree),v in a.groupby(['mode','tree']):
  if mode=='weighted':continue
  for tax,w in [('congener',v[v.congener]),('near20',v[v.age.le(20)])]:
   for ori,t in [('all',w),('oceanic',w[w.consensus])]:
    for gate,q in [('degree1',t),('degree2',t[t.min_degree.ge(2)])]:
     q=q.copy();q['between']=q.between.astype(float)
     # Actual climatic distance and guild Hellinger disparity adjusted for log divergence time.
     q['raw_clim']=np.log1p(q.clim_res);q['raw_guild']=q.guild
     q['raw_abs_clim']=np.log1p(q.clim)
     for scale,z in [('within',q[q.between.eq(0)]),('between',q[q.between.eq(1)])]:
      xx=['fd','backup_excess','degree','logage','frag250','het']+(['dist','pool_gap'] if scale=='between' else [])
      k='/'.join(['age_adjust',mode,tree,tax,ori,scale,gate])
      add(k+'/raw',z,['raw_clim','raw_guild'],xx)
      add(k+'/absolute',z,['raw_abs_clim','raw_guild'],xx)
      add(k+'/raw_within_arch',z,['raw_clim','raw_guild'],xx,within=True)
     for common,group in [('arch',['block']),('genus',['block','genus'])]:
      z=q[q.groupby(group).between.transform('nunique').eq(2)].copy()
      if z.empty:continue
      z['dist_between']=np.where(z.between.eq(1),z.dist-z.loc[z.between.eq(1),'dist'].mean(),0)
      xx=['between','fd','backup_excess','degree','logage','frag250','het','dist_between']
      interaction=[('between','fd'),('between','backup_excess'),('between','frag250')]
      k='/'.join(['scale',mode,tree,tax,ori,gate,common])
      add(k+'/raw',z,['raw_clim','raw_guild'],xx,interaction)
      add(k+'/BM',z,['clim_res_BM','guild_BM'],xx,interaction)
      add(k+'/BM_within_arch',z,['clim_res_BM','guild_BM'],xx,interaction,True)
 r['receipt']['attempts']=len(M);r['receipt']['fit_models']=len(mom)
 (O/'result228.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print('all fitted',len(mom),len(M),flush=True)
if __name__=='__main__':main()
