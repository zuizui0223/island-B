"""Direct morphometric replacement: within a visitor group and named measured
taxa only. Conditional identity-preserving permutation of observed union.
Threshold matching is potential morphology similarity, not pollen delivery."""
from model226 import *
import hashlib
def vk(s):return hashlib.sha256(('visitor:'+s).encode()).hexdigest()
def loadtraits():
 src=P/'v226_traits';out={};rec={}
 x=pd.read_excel(next(src.glob('AVONET*.xlsx')),sheet_name='AVONET1_BirdLife')
 x=x[x.Inference.eq('NO')&x['Total.individuals'].gt(0)].copy()
 for col,label in [('Beak.Length_Culmen','bird_culmen'),('Beak.Width','bird_bill_width'),('Beak.Depth','bird_bill_depth'),('Hand-Wing.Index','bird_hwi')]:
  t=x[['Species1',col]].dropna();t=t[t[col].gt(0)].drop_duplicates('Species1')
  out[label]=dict(zip(t.Species1.map(vk),np.log(t[col])));rec[label]={'species':len(t),'source':'AVONET BirdLife, inference NO'}
 p=P/'restore_v202/v202_owner'
 for f,label in [('recorded_bee_itd_traits','bee_itd'),('direct_bee_tongue_female_traits','bee_tongue'),('direct_hoverfly_proboscis_traits','hoverfly_proboscis'),('direct_hawkmoth_tongue_traits','hawkmoth_tongue')]:
  t=pd.read_csv(p/(f+'.csv.gz'));t=t[t.value.gt(0)].groupby('visitor_key',as_index=False).value.median()
  out[label]=dict(zip(t.visitor_key,np.log(t.value)));rec[label]={'species':len(t),'source':'prior measured primary trait records'}
 # Raw specimen data only, exact names and measured positive values. No allometric prediction.
 f=P/'v226_converted/pollimetry_dataset.csv'
 if f.exists():
  d=pd.read_csv(f,low_memory=False)
  # explicit source field mapping validated against converted receipt
  print('pollimetry columns',d.columns.tolist(),flush=True)
  mapping={'bee_pollimetry_itd':('Apoidea','IT'),'bee_dry_mass':('Apoidea','Spec.wgt'),'hoverfly_itd':('Syrphoidea','IT'),'hoverfly_dry_mass':('Syrphoidea','Spec.wgt')}
  for label,(group,col) in mapping.items():
   w=d[d.Superfamily.eq(group)].copy();w['name']=w.Species.astype(str).str.replace('_',' ',regex=False).str.strip()
   w['value']=pd.to_numeric(w[col],errors='coerce')
   w=w[w.value.gt(0)&w.name.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+')&w.name.str.split().str[0].eq(w.Genus)]
   t=w.groupby('name').value.median()
   out[label]=dict(zip(t.index.map(vk),np.log(t)));rec[label]={'species':len(t),'raw_measured_rows':len(w),'source':'Kendall et al. original specimen dataset, positive measurements, both sexes'}
 return out,rec

def matchmass(x,y,w,z,threshold):
 # ordered 1-D optimal cardinality/mass matching with max distance threshold.
 ix=np.argsort(x);iy=np.argsort(y);x=x[ix];y=y[iy];w=w[ix].copy();z=z[iy].copy()
 i=j=0;mass=0.
 while i<len(x) and j<len(y):
  if x[i]<y[j]-threshold:i+=1;continue
  if y[j]<x[i]-threshold:j+=1;continue
  m=min(w[i],z[j]);mass+=m;w[i]-=m;z[j]-=m
  if w[i]<1e-12:i+=1
  if z[j]<1e-12:j+=1
 return float(mass)

def one(a,b,traits,group,seed):
 va={k for k,g in a.items() if g in group};vb={k for k,g in b.items() if g in group};u=va&traits.keys();v=vb&traits.keys()
 if min(len(u),len(v))<2 or len(u)<.5*len(va) or len(v)<.5*len(vb):return None
 keys=sorted(u|v);ix={k:i for i,k in enumerate(keys)};x=np.array([traits[k] for k in keys]);aa=np.array([1/len(u) if k in u else 0 for k in keys]);bb=np.array([1/len(v) if k in v else 0 for k in keys])
 # identical taxon mass fixed; match remaining mass at morphology threshold.
 w=np.maximum(aa-bb,0);z=np.maximum(bb-aa,0);ia=np.where(w>1e-12)[0];ib=np.where(z>1e-12)[0];turn=w.sum()
 if turn<1e-10:return None
 ww=w[ia];zz=z[ib];threshold=np.log(1.5);obs=matchmass(x[ia],x[ib],ww,zz,threshold)
 near=matchmass(x[ia],x[ib],ww,zz,np.log(1.25));wide=matchmass(x[ia],x[ib],ww,zz,np.log(2))
 rng=np.random.default_rng(seed);vals=[]
 for _ in range(128):
  t=rng.permutation(x);vals.append(matchmass(t[ia],t[ib],ww,zz,threshold))
 nul=float(np.mean(vals))
 return {'idtv_measured':float(turn),'morph_replace':obs,'morph_replace_fraction':obs/turn,'morph_null':nul,'morph_excess':obs-nul,'morph_25':near,'morph_100':wide,'coverage_min':min(len(u)/len(va),len(v)/len(vb)),'min_measured':min(len(u),len(v))}
def run():
 tr,receipt=loadtraits()
 bird=['flower_visiting_birds'];bee=['bombus','non_bombus_bees'];grp={k:bird if k.startswith('bird') else bee if k.startswith('bee') else ['diptera'] if k.startswith('hoverfly') else ['lepidoptera'] for k in tr}
 l=pd.read_csv(P/'v224_owner/named224.csv.gz')
 profiles={k:dict(zip(w.visitor_key,w.guild)) for k,w in l.groupby(['island_id','species'])}
 z=pd.read_csv(P/'v216_owner/named216.csv.gz');z=z.merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 pp={k:dict(zip(w.visitor_key,w.guild)) for k,w in z.groupby(['island_id','study','species'])}
 rows=[]
 for scope,q in [('direct',pd.read_csv(O/'pairs226.csv.gz')),('study',pd.read_csv(O/'community226.csv.gz',low_memory=False))]:
  for r in q.itertuples(index=False):
   a=profiles[(r.i,r.sa)] if scope=='direct' else pp[(r.i,r.study,r.sa)];b=profiles[(r.j,r.sb)] if scope=='direct' else pp[(r.j,r.study,r.sb)]
   for label,traits in tr.items():
    seed=int.from_bytes(hashlib.sha256((scope+'|'+label+'|'+r.i+'|'+r.j+'|'+r.sa+'|'+r.sb+('' if scope=='direct' else '|'+r.study)).encode()).digest()[:8],'big')
    y=one(a,b,traits,grp[label],seed)
    if y:rows.append({'scope':scope,'axis':label,'block':r.block,'origin':r.origin,'consensus':r.consensus,'genus':r.genus,'pair':r.pair,'i':r.i,'j':r.j,'sa':r.sa,'sb':r.sb,'study':r.study if scope=='study' else 'pooled','between':r.between,'conspecific':r.conspecific if scope=='direct' else False,'congener':not r.conspecific if scope=='direct' else r.congener,**y})
 d=pd.DataFrame(rows);d.to_csv(O/'morph226.csv.gz',index=False);desc={};dm={}
 ys=['idtv_measured','morph_replace','morph_replace_fraction','morph_null','morph_excess','morph_25','morph_100','coverage_min']
 for (scope,ax),w in d.groupby(['scope','axis']):
  for ori,z in [('all',w),('consensus',w[w.consensus])]:
   for sc,q in [('within',z[~z.between]),('between',z[z.between])]:
    for kind,u in [('all',q),('congener',q[q.congener]),('conspecific',q[q.conspecific])]:
     if u.empty:continue
     k=f'{scope}/{ax}/{ori}/{sc}/{kind}';ks=['block','pair','i','j','genus'];v=u.groupby(ks+['study'],as_index=False)[ys].mean().groupby(ks,as_index=False)[ys].mean()
     ans=summary(v,ys);ans['rows']=len(u);ans['studies']=int(u.study.nunique());desc[k]=ans
     ar=v.groupby(['block','pair'])[ys].mean().groupby('block').mean();dm[k]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':ans['values'][y]} for y in ys}
 lkey=set(l.visitor_key);rr={k:v|{'matched_visitor_species':len(lkey&tr[k].keys()),'matched_links':int(l.visitor_key.isin(tr[k]).sum())} for k,v in receipt.items()}
 out={'receipt':{'trait_sources':rr,'rows':len(d),'trait_axis_rows':d.axis.value_counts().to_dict(),'oceanic_rows':int(d.consensus.sum())},'models':{},'moments':{},'summaries':desc,'descriptive_moments':dm}
 (O/'morph_result226.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':'),allow_nan=False).encode(),mtime=0));print(out['receipt'],flush=True)
if __name__=='__main__':run()
