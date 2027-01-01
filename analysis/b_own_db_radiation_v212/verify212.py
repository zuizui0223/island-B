import pathlib,sys,json,gzip,base64,hashlib
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
r=json.loads((H/'results/receipt.json').read_text())
b=base64.b64decode(''.join(f.read_text().strip() for f in sorted((H/'results').glob('replay.part*'))));assert hashlib.sha256(b).hexdigest()==r['sha256']
v=json.loads(gzip.decompress(b));assert {k:check(w) for k,w in v.items()}==r['github_selected_fits']
a=r['integration'];assert a['original_taxa']==1752 and a['expanded_af_species']==984 and a['native_new']==8 and a['terceira']['novel_named']==49
assert v['matched']['named_edges']==20489
import numpy as np
from scipy.stats import t
for k,s in v['slopes']['slopes'].items():
 m=v['slopes']['moments'][k];iv=np.linalg.inv(m['xx']);B=iv@np.array(m['xy'])
 for f,g in s['slopes'].items():
  for h in g.values():
   x=np.array(h['contrast'])
   for j,y in enumerate(m['outcomes']):
    a=h['coefficients'][y];z=float(x@B[:,j]);assert np.isclose(z,a['beta'])
    for cl,H0 in m['meat'].items():
     G=m['clusters'][cl];se=np.sqrt(max(0,x@iv@np.array(H0[j])@iv@x*G/(G-1)));d=t.ppf(.975,G-1)*se;assert np.allclose(a[cl],[z-d,z+d])
print('B v212 replay PASS' ,r['github_selected_fits'])
