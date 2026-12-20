"""Public aggregate replay, not raw-data extraction."""
import json,math,itertools
from pathlib import Path
from scipy.stats import t
base=Path(__file__).parent
d=json.loads((base/'moments.json').read_text())
def stat(x):
 n,s,ss=x['n'],x['sum'],x['ss'];assert n>=0 and ss>=0 and x['positive']+x['negative']<=n and (not n or ss+1e-10>=s*s/n)
 if not n:return None,None
 return s/n,max(0,(ss-s*s/n)/(n-1)) if n>1 else None
def one(x):
 m,v=stat(x); n=x['n']
 if n<3 or v is None or v<=0:return {'mean':m,'ci':None,'p':None}
 se=math.sqrt(v/n); q=t.ppf(.975,n-1)
 return {'mean':m,'ci':[m-q*se,m+q*se],'p':float(2*t.sf(abs(m/se),n-1))}
def welch(a,b):
 x,u=stat(a);y,v=stat(b);n=a['n'];m=b['n']
 if not n or not m:return {'diff':None,'ci':None,'p':None}
 delta=x-y
 if min(n,m)<3 or u is None or v is None or (u/n+v/m)<=0:return {'diff':delta,'ci':None,'p':None}
 se=math.sqrt(u/n+v/m);df=(u/n+v/m)**2/((u/n)**2/(n-1)+(v/m)**2/(m-1));q=t.ppf(.975,df)
 return {'diff':delta,'ci':[delta-q*se,delta+q*se],'p':float(2*t.sf(abs(delta/se),df))}
for kind in ['removal','turnover']:
 for r in d[kind]:r['estimates']={k:one(v) for k,v in r['metrics'].items()}
for r in d['interaction']:
 r['paired_estimate']=one(r['paired'])
 r['disjoint_estimate']=welch(r['island'],r['mainland'])
# exact random-removal arithmetic self-test over tiny enumeration
for N in range(5,9):
 for k in range(1,N+1):
  L=N//2;sets=list(itertools.combinations(range(N),L))
  brute=sum(set(range(k))<=set(s) for s in sets)/len(sets)
  exact=math.prod((L-i)/(N-i) for i in range(k)) if k<=L else 0.
  assert abs(brute-exact)<1e-12
(base/'results.json').write_text(json.dumps(d,indent=2,allow_nan=False))
for r in d['interaction']:
 if r['kind']=='removal' and r['model']=='six' and r['metric'] in ['random_loss','high_excess','order_excess']:
  print(r['scope'],r['degree_matched'],r['metric'],'paired',r['paired']['n'],r['paired_estimate'],'disjoint',r['island']['n'],r['mainland']['n'],r['disjoint_estimate'])
print('audit:',d['audit'],d['direct_pollen_coverage'])
