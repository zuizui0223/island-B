"""Same species, same rows; distinguish confirmation from sparse-context exploration."""
import argparse,pathlib,sys,json,gzip
import numpy as np,pandas as pd
from scipy.stats import t
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from fit import fit,stats,BASE,eff,holm

def comparison(m,col,ra,gs):
 A=np.array(m['xx']);inv=np.linalg.inv(A);b=inv@np.array(m['xy'])
 c=np.zeros(len(b));c[m['columns'].index(col+':'+gs)]=1;c[m['columns'].index(col+':'+ra)]=-1
 V=[]
 for tag in ['block','genus','intersection']:
  n=m['clusters'][tag];V.append(inv@np.array(m['meat'][tag])@inv*n/(n-1)*(m['n']-1)/(m['n']-len(b)))
 se=np.sqrt(max(0,*[c@v@c for v in [V[0],V[1],V[0]+V[1]-V[2]]]));est=float(c@b)
 df=min(m['clusters']['block'],m['clusters']['genus'])-1;c95=t.ppf(.975,df)*se
 return dict(beta=est,se=float(se),lower=float(est-c95),upper=float(est+c95),p=float(2*t.sf(abs(est/se),df)) if se>0 else 1.,contrast=c.tolist())

def sparse_fit(d,y,x,inter,weight):
 # Exploration, NOT a relaxation of the confirmation gate. Keep a small fixed
 # covariate set, 3 rows per coefficient and 5 blocks, ≥20 distinct pairs.
 d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[y]+x)
 n=len(d);pairs=d.pair_key.nunique();blocks=d.block.nunique();genera=d.genus.nunique()
 rec=dict(n=n,unique_pairs=pairs,regions=d.region.nunique(),disjoint=int(d.disjoint.sum()),blocks=blocks,genera=genera,status='insufficient exploratory support')
 if n<max(40,3*(len(x)+len(inter)+1)) or pairs<20 or min(blocks,genera)<5:return None,rec
 w=np.ones(n) if weight=='row' else 1/d.region.map(d.region.value_counts()).to_numpy()
 w=w/w.mean()
 def std(v):
  a=np.average(v,axis=0,weights=w);s=np.sqrt(np.average((v-a)**2,axis=0,weights=w));return a,s
 xx=d[x].to_numpy(float);mu,sd=std(xx);keep=[a for a,s in zip(x,sd) if s>1e-10]
 if any(a not in keep or b not in keep for a,b in inter):rec['status']='constant interaction';return None,rec
 X=pd.DataFrame((d[keep].to_numpy()-mu[sd>1e-10])/sd[sd>1e-10],columns=keep)
 for a,b in inter:X[a+':'+b]=X[a]*X[b]
 X.insert(0,'intercept',1.);a=X.to_numpy(); yy=d[y].to_numpy(float);my,sy=std(yy)
 if sy<1e-10 or np.linalg.matrix_rank(a)<a.shape[1] or np.linalg.cond(a*np.sqrt(w[:,None]))>1e5:rec['status']='singular/invariant';return None,rec
 yy=(yy-my)/sy; aw=a*np.sqrt(w[:,None]);yw=yy*np.sqrt(w);xx=aw.T@aw;xy=aw.T@yw;b=np.linalg.solve(xx,xy)
 score=a*((yy-a@b)*w)[:,None];meat={};clusters={}
 for name,g in [('block',d.block),('genus',d.genus),('intersection',d.block.astype(str)+'|'+d.genus.astype(str))]:
  g0=pd.DataFrame(score).groupby(g.to_numpy()).sum().to_numpy();meat[name]=(g0.T@g0).tolist();clusters[name]=len(g0)
 m=dict(columns=X.columns.tolist(),n=n,disjoint=rec['disjoint'],regions=rec['regions'],pairs=pairs,clusters=clusters,xx=xx.tolist(),xy=xy.tolist(),yy=float(yw@yw),meat=meat,geo_z0=0.,geo_z1=0.)
 # Leave one block out, preserving fixed calibration/weights and no refit if rank fails.
 ix1=X.columns.get_loc(inter[0][0]+':'+inter[0][1]);ix2=X.columns.get_loc(inter[1][0]+':'+inter[1][1]);vals=[]
 for g in d.block.unique():
  ix=d.block.ne(g).to_numpy();aw0=aw[ix]
  if len(aw0)<a.shape[1]+5 or np.linalg.matrix_rank(aw0)<a.shape[1]:continue
  z=np.linalg.lstsq(aw0,yw[ix],rcond=None)[0];vals.append(z[ix2]-z[ix1])
 rec.update(status='fit',condition=float(np.linalg.cond(aw)),interaction_correlation=float(np.corrcoef(a[:,ix1],a[:,ix2])[0,1]),coefficients=stats(m),clusters=clusters,leave_block_difference={'n':len(vals),'min':float(min(vals)) if vals else None,'max':float(max(vals)) if vals else None,'fraction_positive':float(np.mean(np.array(vals)>0)) if vals else None})
 return m,rec

def main(p,out):
 d=pd.read_csv(p/'v178_expanded_pairs.csv.gz');assert len(d)==5424
 rec=json.loads((p/'v178_matched_receipt.json').read_text());rec['expanded']=json.loads((p/'v178_expanded_receipt.json').read_text())
 # Check the independent synonym rebuild equals the exact primary when it adds no names.
 if rec['expanded']['sources']['syn_rank']['native_species']==rec['matched']['rank']['native_species']:
  for term in ['n_species','n_genera','RA','GS']:
   assert np.allclose(d['rank_'+term],d['syn_rank_'+term],equal_nan=True),(term,'synonym rebuild differs')
 m={};r={};contr={};primary={}
 def add(k,w,x,inter,col,ra,gs,mode):
  if mode=='full':
   mm,v=fit(w,'global_guild',x,inter)
  else:mm,v=sparse_fit(w,'global_guild',x,inter,mode)
  r[k]=v
  if mm is None:return
  m[k]=mm;contr[k]=comparison(mm,col,ra,gs)
  if '/rank/3/full/matched/' in k:primary[k]=contr[k]['p']
 for prot,dd in d.groupby('protocol'):
  for cohort in ['rank','ext_rank','syn_ext_rank']:
   # Primary v177 rank matched set (≥3 nonfocal species, 2 genera), plus
   # source expansion sensitivity and explicitly exploratory ≥2 species.
   for min_n in [3,2]:
    x=dd[dd[cohort+'_n_species'].ge(min_n)&dd[cohort+'_n_genera'].ge(2)].copy()
    for co in ['flower_color','flower_color_augmented']:
     ra=cohort+'_RA';gs=cohort+'_GS';nn=cohort+'_log_n'
     fdc=['FD_projected','FD_projected_log_visitors','FD_projected_log_plants','FD_projected_classified','FD_projected_log_studies']
     full=BASE+fdc+['geo_jaccard',co]+eff('global_guild')
     small=['logage','geo_jaccard','area','outer_gap','within_fragment','within_climate','effort','FD_projected','FD_projected_log_visitors','global_log_min_partners','global_log_studies',co]
     for mode in (['full'] if min_n==3 else ['full','row','region']):
      base=full if mode=='full' else small
      # Both regressions use identical support and model covariates; fixed
      # matching coverage variable. Include original n counts in full mode.
      b=base+[nn]+(['assurance_rank_n','ctx_genetic_selfing_n'] if mode=='full' else [])
      w=x.dropna(subset=list(dict.fromkeys(b+[ra,gs,'assurance_rank','ctx_genetic_selfing','global_guild']))).copy()
      for scope,a,g in [('matched',ra,gs),('original','assurance_rank','ctx_genetic_selfing')]:
       k=f'{prot}/{cohort}/{min_n}/{mode}/{scope}/{co}'
       z=list(dict.fromkeys(b+[a,g]))
       add(k,w,z,[(co,a),(co,g),(co,'FD_projected')],co,a,g,mode)
      # exact same pair rows by construction: record coverage of actual fit support
      rec.setdefault('complete_case',{})[f'{prot}/{cohort}/{min_n}/{mode}/{co}']={'n':len(w),'pairs':w.pair_key.nunique(),'regions':w.region.nunique(),'blocks':w.block.nunique()}
 # Primary Holm family across 2 scales and 2 flower endpoints; no correction
 # or confirmatory status for exploratory models.
 for k,pv in holm(primary).items():contr[k]['holm']=pv
 out.mkdir(exist_ok=True,parents=True)
 rec['models']={'attempted':len(r),'fitted':len(m),'primary_fitted':len(primary)}
 (out/'receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
 (out/'results.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 (out/'contrasts.json').write_text(json.dumps(contr,indent=2,allow_nan=False))
 i=0;b={}
 for k,v in m.items():
  a={**b,k:v}
  if b and len(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode()))>82000:
   (out/f'moments_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0));b={k:v};i+=1
  else:b=a
 if b:(out/f'moments_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 print('models',rec['models'],flush=True)
 for k,z in contr.items():
  if k.endswith('flower_color_augmented'):
   v=r[k];print(k,v['n'],v.get('regions'),{a:round(z[a],3) for a in ['beta','lower','upper','p']},v.get('leave_block_difference'),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.output)
