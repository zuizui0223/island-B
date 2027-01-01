"""Within-archipelago, same strict endemic species-pair carrier.
Compare flower length divergence with height/leaf/fruit length. The 5 islands
and their 10 dyads are NOT 10 independent regions; effect estimates exploratory."""
import pathlib,sys,gzip,json
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v199'))
import join as j
from paired_excess import model
P=j.P;O=P/'v200_owner'
def main():
 a=pd.read_csv(P/'v200_extra/canary_mirror/TraitTable_DRYAD.csv',sep=';',encoding='latin1');a['species']=j.names(a.Species);a=a[a.species.notna()&a['Source of information'].notna()&a.Status.ne('A')].copy()
 axes={'flower':'Flower length [mm]','leaf':'Leaf length [cm]','height':'Plant heigth [m]','fruit':'Fruit length [cm]'}
 for k,c in axes.items():a[k]=pd.to_numeric(a[c],errors='coerce').where(lambda x:x.gt(0))
 a=a.groupby('species')[list(axes)].median()
 d=pd.read_csv(P/'v199_owner/pairs.csv.gz');d=d[d.strict].copy()
 for key in axes:
  d[key]=abs(np.log(d.sa.map(a[key]))-np.log(d.sb.map(a[key])))
 r={};mom={};support={};loo={}
 for t in ['flower','leaf','height','fruit']:
  q=d.dropna(subset=['flower',t]).copy();q['contrast']=q.flower-q[t];q['block']=q.island_id # dyad error only, NOT independent islands
  key='flower_vs_'+t;support[key]=dict(pairs=len(q),island_pairs=q.island_id.nunique(),genera=q.genus.nunique(),islands=len(set('|'.join(q.island_id).split('|'))),median_flower=float(q.flower.median()),median_comparison=float(q[t].median()))
  for y in list(dict.fromkeys(['flower',t,'contrast'])):
   if y=='contrast' and t=='flower':continue
   for tag,tt in [('fd',['fd']),('terrain',['fd','log_distance','fragment','climate_heterogeneity']),('adjusted',['fd','pool_turnover','log_distance'])]:
    z=q.dropna(subset=[y]+tt).groupby(['island_id','genus','block'])[[y]+tt].mean().reset_index()
    a,b=model(z,y,tt,['fd']);k=key+'/'+y+'/'+tag;r[k]=a
    if b is not None:
     mom[k]=b
     vals=[]
     for i in sorted(set('|'.join(z.island_id).split('|'))):
      zz=z[~z.island_id.map(lambda s:i in s.split('|'))];v,_=model(zz,y,tt,['fd'])
      if v['status']=='fit':vals.append(v['coefficients']['fd']['beta'])
     loo[k]={'n':len(vals),'min':min(vals) if vals else None,'max':max(vals) if vals else None}
 out=dict(support=support,results=r,moments=mom,leave_island_out=loo,receipt={'dyad_cluster_only':True,'no_global_inference':True,'log_ratio_units_commensurable':True})
 (O/'canary_results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print(support,'fits',len(mom),flush=True)
if __name__=='__main__':main()
