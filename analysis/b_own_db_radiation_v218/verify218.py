"""Recompute public aggregate block summaries, coefficients and clustered
intervals from owner-derived nonidentifying moments; not raw-data ingestion."""
from pathlib import Path
import json,gzip,base64,hashlib
import numpy as np
from scipy.stats import t
p=Path(__file__).parent/'results'
def main():
 raw=b''.join(base64.b64decode(f.read_bytes()) for f in sorted(p.glob('replay.part*')))
 md=json.loads((p/'receipt.json').read_text())
 assert hashlib.sha256(raw).hexdigest()==md['replay_sha256']
 v=json.loads(gzip.decompress(raw));assert v['receipt']['matched_fits']==24 and v['receipt']['conditional_fits']==20
 assert v['receipt']['v216_carrier']['exact_carrier_pairs']==2804 and v['receipt']['conditioned_pairs']==2788
 assert v['receipt']['source']['xml_success']==44 and v['receipt']['source']['table_count']==147
 g=v['genetics'];assert g['v218_genetic_units']==18 and g['pollen_joint_units']==3 and g['hopea_new_pairs']==45
 n=0;panels=0
 for label in ['matched','conditional']:
  a=v[label];res=a['models'];mom=a['moments']
  assert sum(q['status']=='fit' for q in res.values())==len(mom)
  for k,m in mom.items():
   q=res[k];X=np.asarray(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
   for f,ys in q['coefficients'].items():
    j=m['terms'].index(f)
    for y,s in ys.items():
     i=m['outcomes'].index(y);b=float(B[j,i]);assert np.isclose(b,s['beta'],atol=1e-8)
     for scope,H in m['meat'].items():
      G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
      assert np.allclose(s[scope],[b-w,b+w],atol=1e-8)
   for i,y in enumerate(m['outcomes']):
    if '_minus_' in y:
     f,h=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(h)],atol=1e-8)
   n+=1
  for k,q in a['panels'].items():
   x=q['block_values'];assert len(x)==q['blocks'];B=len(x)
   for c,z in q['mean'].items():
    A=np.array([r[c] for r in x.values()]);mean=float(A.mean())
    if isinstance(z,dict):
     assert np.isclose(mean,z['mean']);assert int((A>0).sum())==z['positive_blocks']
     if B>1:
      w=t.ppf(.975,B-1)*A.std(ddof=1)/np.sqrt(B);assert np.allclose([mean-w,mean+w],z['ci'])
     if label=='conditional' and c=='preservation_tv':
      assert np.allclose(A,[r['expected_tv']-r['guild_tv'] for r in x.values()])
    else:assert np.isclose(mean,z)
   if label=='conditional':
    for r in x.values():assert np.isclose(r['replacement_tv'],r['taxon_tv']-r['guild_tv'])
   panels+=1
 Path('b_v218_verified.json').write_text(json.dumps(dict(fits=n,block_panels=panels,receipt=v['receipt'],genetics=g),indent=2))
 print(n,'model fits and',panels,'block summary panels independently validated')
if __name__=='__main__':main()
