"""Measured female realised maximum bee foraging distances; no trait predictions.
Published measurements may come from another region and are not local pollen
flow. Exact visitor-name keys only, positive measurements and study medians.
"""
from model224 import *
import io,zipfile
def run():
 with zipfile.ZipFile(P/'v224_range/forage-data-script.zip') as z:
  d=pd.read_excel(io.BytesIO(z.read('forage-data/bee-foraging-ranges.xlsx')),sheet_name='ranges-df')
 s=d[d['measure.type'].eq('Realised')&d['range.type'].eq('Max')&d.sex.eq('Female')&d.distance.gt(0)].copy()
 s['species']=s.species.str.replace('_',' ',regex=False)
 s=s[s.species.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+')]
 s['log_m']=np.log(s.distance)
 # Equal publication weights; mean of log distances within publication then
 # median of publication-level values across sources.
 m=s.groupby(['species','publication']).log_m.mean().groupby('species').median().reset_index()
 m['visitor_key']=m.species.map(lambda s:hashlib.sha256(('visitor:'+s).encode()).hexdigest());r=dict(zip(m.visitor_key,m.log_m))
 m.to_csv(O/'range_traits224.csv',index=False)
 l=pd.read_csv(O/'named224.csv.gz');ll=l[l.guild.isin(['bombus','non_bombus_bees'])]
 be=ll.groupby(['island_id','species']).visitor_key.agg(set).to_dict();loc={i:w for i,w in ll.groupby('island_id')}
 @lru_cache(None)
 def pool(i,gen):
  if i not in loc:return np.array([])
  ks=set(loc[i][loc[i].genus.ne(gen)].visitor_key)
  return np.array([r[x] for x in sorted(ks) if x in r])
 d=pd.read_csv(O/'pairs224.csv.gz');rr=[]
 for z in d.itertuples(index=False):
  a,b=be.get((z.i,z.sa),set()),be.get((z.j,z.sb),set());ma=np.array([r[k] for k in sorted(a) if k in r]);mb=np.array([r[k] for k in sorted(b) if k in r])
  if not len(ma) or not len(mb):continue
  p,q=pool(z.i,z.genus),pool(z.j,z.genus);D=(ma.mean()-mb.mean())**2
  x=z._asdict();x.update(range_gap=D,range_degree=np.log1p(min(len(ma),len(mb))),range_min=min(len(ma),len(mb)),range_cov=min(len(ma)/len(a),len(mb)/len(b)),range_pool_n=min(len(p),len(q)),range_mean=(ma.mean()+mb.mean())/2)
  if len(p)>=3 and len(q)>=3:
   pa,pb=popstat(p,len(ma)),popstat(q,len(mb))
   if pa is not None and pb is not None:
    E=(pa[0]-pb[0])**2+pa[1]+pb[1]
    x.update(range_null=E,range_excess=D-E,range_pool=(pa[0]+pb[0])/2,range_pool_sd=(np.std(p)+np.std(q))/2,range_pool_gap=abs(pa[0]-pb[0]))
  rr.append(x)
 q=pd.DataFrame(rr);q.to_csv(O/'range_pairs224.csv.gz',index=False)
 receipt={'source_rows':425,'realised_max_female_rows':len(s),'species':len(m),'matched_visitor_species':int(l[l.visitor_key.isin(r)].visitor_key.nunique()),'matched_links':int(l.visitor_key.isin(r).sum()),'matched_plants':int(l[l.visitor_key.isin(r)][['island_id','species']].drop_duplicates().shape[0]),'matched_islands':int(l[l.visitor_key.isin(r)].island_id.nunique()),'both_matched_pairs':len(q),'both_matched_oceanic':int(q.consensus.sum()),'both_matched2':int(q.range_min.ge(2).sum())}
 summ={};models={};mom={}
 for lab,u in [('all',q),('consensus',q[q.consensus])]:
  for scale,w in [('within',u[~u.between]),('between',u[u.between])]:
   for name,x in [('loose',w),('50pct',w[w.range_cov.ge(.5)&w.range_pool_n.ge(5)]),('both2',w[w.range_cov.ge(.5)&w.range_pool_n.ge(5)&w.range_min.ge(2)])]:
    ys=['range_gap','range_null','range_excess'];z=x.dropna(subset=ys)
    tag=f'{lab}/{scale}/{name}'
    summ[tag]={'matched':len(x),'n_null':len(z),'archipelagos':int(z.block.nunique()),'strict_pairs':int(z.strict.sum())}
    if len(z):
     w0=z.groupby(['block','genus','pair','i','j'],as_index=False)[ys].mean();summ[tag]['summary']=summary(w0,ys)
    xx=['range_pool','range_pool_sd','range_degree','logage','area','frag250']+(['dist','range_pool_gap'] if scale=='between' else [])+(['oceanic'] if lab=='all' else [])
    yy=['strict','range_gap','range_null','range_excess']
    zz=z.dropna(subset=yy+xx).groupby(['block','genus','pair','i','j'],as_index=False)[yy+xx].mean()
    a,b=fit(zz,yy,xx,[],'pair');models[tag]=a
    if b:mom[tag]=b
 val={'receipt':receipt,'summaries':summ,'models':models,'moments':mom}
 (O/'range_result224.json.gz').write_bytes(gzip.compress(json.dumps(val,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(receipt);print([(k,v['matched'],v['n_null'],v['archipelagos'],v['strict_pairs']) for k,v in summ.items()]);print('fits',len(mom))
if __name__=='__main__':run()
