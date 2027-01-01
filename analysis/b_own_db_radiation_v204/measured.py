"""Direct visitor morphology x floral distance overlap, and leave-block
robustness of the categorical display x guild diversity panel. No estimated
bee tongue or pseudo-replicated pair-level regression."""
from floral import *
I=['island_id','genus','sa','sb'];T=['direct_bee_tongue_female','direct_bee_tongue_allsex','recorded_bee_itd','direct_hoverfly_proboscis','direct_hawkmoth_tongue']
def main():
 F,_,_=src();rr={};mm={};cov={}
 for t in T:
  w=pd.read_csv(P/'v202_owner'/f'{t}_pairs.csv.gz',low_memory=False);w=w[~w.conspecific].copy()
  for k,(s,typ) in F.items():
   if k.startswith('db10_'):continue
   w['floral_gap']=gaps(w,s,typ)
   for m in (2,3):
    if f'excess{m}' not in w:
     v=w[w.degree.ge(m)&w.floral_gap.notna()]
     cov[f'{t}/{k}/m{m}']=sup(v);continue
    v=w[w[f'excess{m}'].notna()&w.floral_gap.notna()].copy();key=f'{t}/{k}/m{m}';cov[key]=sup(v)
    terms=['fd_measured','log_distance','logpool','logmorph','floral_gap']
    for y in [f'excess{m}','shift_excess']:
     q=v.dropna(subset=[y]+terms).groupby(K)[[y]+terms].mean().reset_index()
     if not len(q) or q.floral_gap.nunique()<2:continue
     for spec,ints in [('main',[]),('interaction',[('fd_measured','floral_gap','fd_gap')])]:
      z=prep_interactions(q,ints);tt=terms+[x[2] for x in ints]
      key2=key+'/'+y+'/'+spec;r,b=model(z,y,tt,['mean']+tt);rr[key2]=r
      if b is not None:mm[key2]=b
 # All predeclared axes; omit each geographic block and genus separately, not p-filtered.
 q=pd.read_csv(P/'v203_owner/assurance_pair_context.csv.gz',low_memory=False)
 for m in (1,2,3):
  z=q[q.degree.ge(m)].copy();co=z[z.conspecific];w=z[~z.conspecific].copy()
  lut={(r.island_id,r.genus,r.sa):r.guild_change for r in co.itertuples()}
  def match(r):
   a=[lut[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lut]
   return np.mean(a) if a else np.nan
  w['guild_anchor']=w.guild_change-w.apply(match,axis=1)
  for k in ['db12_floral_symmetry','db12_floral_form','db12_flower_primary_color','db12_inflorescence_display','db12_tube_depth_class','db12_flower_size_class']:
   s,typ=F[k];w['floral_gap']=gaps(w,s,typ);terms=BASE+['log_degree','floral_gap'];ys=['guild_anchor']
   z=w.dropna(subset=ys+terms).groupby(K)[ys+terms].mean().reset_index()
   if z.floral_gap.nunique()<2:continue
   # Sensitivity across all estimable block deletions (at least five remaining).
   for col in ['block','genus']:
    vals=[];nfit=0
    for g in z[col].unique():
     a=prep_interactions(z[z[col].ne(g)], [('fd','floral_gap','fd_gap')])
     if a.floral_gap.nunique()<2:continue
     r,b=model(a,'guild_anchor',terms+['fd_gap'],['fd_gap'])
     if b is not None and 'fd_gap' in r['coefficients']:vals.append(r['coefficients']['fd_gap']['beta']);nfit+=1
    cov[f'omit/m{m}/{k}/{col}']={'total':int(z[col].nunique()),'fit':nfit,'negative':int(sum(x<0 for x in vals)),'positive':int(sum(x>0 for x in vals)),'min':min(vals) if vals else None,'max':max(vals) if vals else None}
 d=dict(coverage=cov,results=rr,moments=mm)
 (O/'measured_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('measured',len(mm),len(rr))
 for k,v in rr.items():
  if v['status']=='fit':print(k,v)
 for k,v in cov.items():
  if k.startswith('omit') and 'inflorescence' in k:print(k,v)
if __name__=='__main__':main()
