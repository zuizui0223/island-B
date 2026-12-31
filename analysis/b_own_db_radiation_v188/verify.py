"""Reconstruct all published aggregate coefficients, cluster CIs and response contrasts."""
import pathlib,json,gzip
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
s=json.loads((P/'support.json').read_text());assert s['native_islands']==425 and s['native_species']==51881
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(P.glob('replay.gz.part*')))))
r=a['result'];m=a['moments'];assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
for k,v in r['models'].items():
 assert (v['status']=='fit')==(k in m)
 if k not in m:continue
 M=m[k];B=np.linalg.solve(M['xx'],M['xy']);o=M['outcomes']
 for term,z in v['coefficients'].items():
  j=M['terms'].index(term)
  for i,y in enumerate(o):
   q=z[y];b=B[j,i];assert np.isclose(b,q['beta'],atol=1e-9)
   for scope,V in M['contracted_meat'][term].items():
    G=M['clusters'][scope];se=np.sqrt(max(0,V[i]*G/(G-1)));w=t.ppf(.975,G-1)*se
    assert np.allclose(q[scope],[b-w,b+w],atol=1e-8)
   if '_minus_' in y:
    x,h=y.split('_minus_');assert np.allclose(B[:,i],B[:,o.index(x)]-B[:,o.index(h)],atol=1e-8)
assert s['baseline_rebuild']['old_context_rows']==s['baseline_rebuild']['shared_rows']==s['baseline_rebuild']['recovered_context_rows']
assert max(s['baseline_rebuild']['max_abs'].values())<1e-8
assert s['source']['new_native_pairs']+s['source']['already_observed_native_pairs']==s['source']['native_species_pairs']
for stage in ('existing','expanded'):
 for k in ('context_rows','context_islands'):
  v=[s['thresholds'][stage+'/'+a][k] for a in ('10_5','5_3','3_2')]
  assert v==sorted(v)
for k in ('full','climate'):
 for stage in ('existing','expanded'):
  for a,b in zip(('10_5','5_3'),('5_3','3_2')):
   v=s['thresholds'][stage+'/'+a]['panels'][k];w=s['thresholds'][stage+'/'+b]['panels'][k]
   assert v['rows']<=w['rows'] and v['islands']<=w['islands']
z=json.loads((P/'rarefaction.json').read_text())
assert z['draws']==40
for name,v in z['models'].items():
 assert len(v['draws'])==z['draws']
 panel,mode=name.split('/')
 base=r['models']['expanded/10_5/'+panel+'/'+mode]
 assert base['support']==v['support']
 for key,d in v['baseline'].items():
  assert np.isclose(d['beta'],base['coefficients']['local_concentration'][key]['beta'],atol=1e-9)
  a=np.array([q[key] for q in v['draws']])
  assert np.allclose(np.quantile(a,[.1,.5,.9]),v['quantiles'][key])
  assert np.isclose(np.mean(a>0),v['fraction_positive'][key])
print('PASS',r['fitted'],'aggregate models, response contrasts, nested support and rarefaction summaries.')
