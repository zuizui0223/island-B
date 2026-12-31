"""Exploratory directly observed community relationship, equal island weight.
No significance claims; report geographic block deletion and source coverage.
"""
import json,pathlib
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=pathlib.Path('private_inputs');O=pathlib.Path('analysis/b_own_db_radiation_v183/results')
def main():
 d=pd.read_csv(P/'v183_specialization_island_networks.csv.gz');rec={}
 for mode in ['full','all_quantitative']:
  a=d[d.full] if mode=='full' else d
  cols=['FD','H2','plant_specialization','dominance','log_plants','log_polls','coverage']
  b=a.groupby(['island_id','spatial_block','study'])[cols].mean().groupby(['island_id','spatial_block']).mean().reset_index()
  r={'islands':len(b),'studies':a.study.nunique(),'spatial_blocks':b.spatial_block.nunique(),'networks':len(a),'mean':b[cols].mean().to_dict(),'exploratory':{}}
  for y in ['H2','plant_specialization']:
   # Alpha is source visitor guild Simpson. Model controls only visitor and plant
   # richness (sampling/breadth), no causal interpretation, no significance gate.
   q=b[['FD',y,'log_plants','log_polls','spatial_block']].dropna()
   X=q[['FD','log_plants','log_polls']].to_numpy();X=(X-X.mean(axis=0))/X.std(axis=0);Y=q[y].to_numpy();Y=(Y-Y.mean())/Y.std()
   X=np.c_[np.ones(len(X)),X]
   def coef(ix):
    if len(ix)<7 or np.linalg.matrix_rank(X[ix])<4:return None
    return float(np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0][1])
   full=coef(np.arange(len(q)))
   blocks=q.spatial_block.to_numpy();lev=np.unique(blocks)
   loo=[coef(np.flatnonzero(blocks!=g)) for g in lev];loo=[x for x in loo if x is not None]
   # Report reproducible aggregate moments for the descriptive coefficient.
   C={'spearman_rho':float(spearmanr(q.FD,q[y]).statistic),'standardized_partial_beta':full,'leave_one_geographic_block_range':[min(loo),max(loo)] if loo else None,'leave_one_blocks':len(loo),'n':len(q),'xx':(X.T@X).tolist(),'xy':(X.T@Y).tolist(),'leave_one_moments':[]}
   for g in lev:
    ix=np.flatnonzero(blocks!=g)
    if coef(ix) is not None:C['leave_one_moments'].append({'xx':(X[ix].T@X[ix]).tolist(),'xy':(X[ix].T@Y[ix]).tolist()})
   r['exploratory'][y]=C
  rec[mode]=r
 (O/'ecology_descriptive.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
 print(json.dumps({k:{'islands':v['islands'],'studies':v['studies'],'spatial_blocks':v['spatial_blocks'],'exploratory':{a:{z:b[z] for z in ['spearman_rho','standardized_partial_beta','leave_one_geographic_block_range']} for a,b in v['exploratory'].items()}} for k,v in rec.items()},indent=2))
if __name__=='__main__':main()
