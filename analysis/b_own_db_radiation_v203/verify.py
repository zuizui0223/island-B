"""Replay numerical fits from aggregate normal equations, not private joins."""
import gzip,json,pathlib,sys,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
def check(d):
 for k,m in d['moments'].items():
  q=d['results'][k];assert q['status']=='fit';X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
  for f,s in q['coefficients'].items():
   j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(k,f)
   for c,H in m['meat'].items():
    G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
    assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(k,f,c)
 return len(d['moments'])
def main():
 if len(sys.argv)>1:
  o=pathlib.Path(sys.argv[1]);total=0
  for n in ('assurance','anchor','common','robust'):
   d=json.load(gzip.open(o/(n+'_results.json.gz'),'rt'))
   assert sum(v['status']=='fit' for v in d['results'].values())==len(d['moments'])
   k=check(d);print(n,k,'PASS');total+=k
  print('All local aggregate fits PASS',total)
 else:
  d=json.load(gzip.open(p/'primary_replay.json.gz','rt'))
  r=json.loads((p/'receipt.json').read_text());assert len(d['moments'])==r['github_replay_fits']
  assert r['coverage']['candidate_auto']['network_species']==430 and r['coverage']['candidate_sc']['network_species']==673
  assert r['experiment']['new_to_old']==82 and r['experiment']['expanded_species']==558
  assert check(d)==r['github_replay_fits']
  print('Selected predeclared primary aggregate fits PASS',len(d['moments']))
if __name__=='__main__':main()
