"""Predefined color robustness: multicolor set Jaccard, common binary and
continuous assurance taxa, geographic block/genus deletion; no significance
selection of color signatures or populations."""
from floral import *
def main():
 n,l,reg=load();F,_,v12=src();d=pd.read_csv(P/'v202_owner/pairs.csv.gz',low_memory=False);d=d[d.strict&~d.conspecific].copy()
 for c in ['outer_gap','nearest_island']:d[c]=np.log1p(d[c].clip(lower=0))
 d[['i','j']]=d.island_id.str.split('|',expand=True)
 a=singleton(v12,'autonomous_selfing_capacity',{'absent':0,'autonomous':1});b=readtraits()['combined_bag_cross'];common=a.index.intersection(b.index)
 for key,s in [('binary',a),('continuous',b),('matched_binary',a.loc[common]),('matched_continuous',b.loc[common])]:
  v=context(n,s,key,5,3)
  d[key]=(pd.Series(pd.MultiIndex.from_frame(d[['i','genus']]).map(v),index=d.index,dtype=float)+pd.Series(pd.MultiIndex.from_frame(d[['j','genus']]).map(v),index=d.index,dtype=float))/2
 assert d.matched_binary.notna().equals(d.matched_continuous.notna())
 s=F['db12_flower_primary_color'][0];d['singleton']=gaps(d,s,'nominal')
 # Keep explicit multi-color states but not unresolved or conflicting atomic rows.
 x=v12[v12.trait_name.eq('flower_primary_color')][['accepted_species','canonical_signature']].drop_duplicates();x=x[~x.accepted_species.duplicated(keep=False)].dropna()
 S={t:frozenset(v.split('|')) for t,v in x.itertuples(index=False,name=None)}
 d['set_jaccard']=[1-len(S[a]&S[b])/len(S[a]|S[b]) if a in S and b in S else np.nan for a,b in zip(d.sa,d.sb)]
 rr={};mm={};cover={}
 for resp in ['singleton','set_jaccard']:
  for af in ['binary','continuous','matched_binary','matched_continuous']:
   for label,terms in [('base',BASE+[af]),('geo',BASE+GEO+[af]),('within_genus',BASE+[af])]:
    w=d.dropna(subset=[resp]+terms);z=w.groupby(K)[[resp]+terms].mean().reset_index();z=prep_interactions(z,[('fd',af,'fd_af')]);tt=terms+['fd_af']
    if label=='within_genus':
     z=z[z.groupby('genus').island_id.transform('size').gt(1)].copy()
     for c in [resp]+tt:z[c]-=z.groupby('genus')[c].transform('mean')
    key=f'{resp}/{af}/{label}';cover[key]=sup(w)
    r,m=model(z,resp,tt,['fd','fd_af',af]);rr[key]=r
    if m is not None:mm[key]=m
    if label!='geo':continue
    for col in ['block','genus']:
     vals=[]
     for g in z[col].unique():
      sub=z[z[col].ne(g)].copy();sub=prep_interactions(sub,[('fd',af,'fd_af')]);r,b=model(sub,resp,tt,['fd_af'])
      if b is not None and 'fd_af'in r['coefficients']:vals.append(r['coefficients']['fd_af']['beta'])
     cover[key+'/omit_'+col]=dict(total=int(z[col].nunique()),fit=len(vals),positive=sum(x>0 for x in vals),negative=sum(x<0 for x in vals),minimum=min(vals) if vals else None,maximum=max(vals) if vals else None)
 data=dict(coverage=cover,results=rr,moments=mm)
 (O/'color_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('color fits',len(mm))
 for k,r in rr.items():
  print(k,r)
 for k,v in cover.items():
  if '/omit_' in k:print(k,v)
if __name__=='__main__':main()
