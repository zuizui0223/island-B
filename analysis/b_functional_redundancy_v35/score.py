"""Verify aggregate moments; infer across source components, not plant pairs."""
import math,json,sys
from pathlib import Path
from scipy.stats import t
base=Path(__file__).parent
d=json.loads((base/'moments.json').read_text())
def calc(m):
 n,s,ss=m['n'],m['sum'],m['ss']
 assert n>=1 and ss>=0 and ss+1e-12>=s*s/n
 assert 0<=m['positive']+m['negative']<=n
 avg=s/n
 if n<3:return dict(mean=avg,ci95=None,p=None)
 se=math.sqrt(max(0,ss-s*s/n)/(n-1)/n)
 return dict(mean=avg,ci95=[avg-t.ppf(.975,n-1)*se,avg+t.ppf(.975,n-1)*se],p=float(2*t.sf(abs(avg/se),n-1)) if se>0 else None)
for r in d['pair']:r['estimate']=calc(r['moments'])
for r in d['contrasts']:r['estimates']={k:calc(v) for k,v in r['metrics'].items()}
# No independent causal island test: sparse components, no controlled matched sample.
for r in d['rare']:assert 0<r['components']<=r['n'] and 0<r['plants']<=r['n']
d['interpretation']='Visitation proxies; exploratory source-level t intervals, no shared-plant or spatial independence guarantee. No pollination-effectiveness or causal island inference.'
(base/'results.json').write_text(json.dumps(d,indent=2,allow_nan=False))
for r in d['pair']:
 if r['metric']=='adjusted' and r['mode']=='phylo': print(r['model'],r['scope'],r['pairs'],r['moments']['n'],r['estimate'],r['genus_range'])
for r in d['rare']:print('rare',r)
print('shared rare plant counts',d['matched_species'])
