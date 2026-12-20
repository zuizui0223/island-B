import json,csv,sys,math
from pathlib import Path
a=json.loads(Path(__file__).with_name('aggregate.json').read_text())
w=csv.writer(sys.stdout);w.writerow("panel model n correct introduced_recall native_recall BA RMSE always_I_correct min_train min_blocks fallback".split())
for k,r in sorted(a.items()):
  v=r['scores']['mean']; ni=sum(v[:2]);nn=sum(v[2:4]); n=ni+nn
  if not k.endswith('/strict'):assert n==(3 if k.endswith('/three') else 13 if '/MA/' in k else 11)
  for name,(i,mi,u,mu,ss,wt) in r['scores'].items():
     assert i+mi==ni and u+mu==nn and ss>=0 and math.isfinite(ss) and wt==v[5]
     w.writerow([k,name,n,i+u,round(i/ni,4) if ni else '',round(u/nn,4) if nn else '',round(.5*(i/ni+u/nn),4) if ni*nn else '',round(math.sqrt(ss/wt),3) if wt else '',ni,r['min_train'],r['min_groups'],r['fallback'][name]])
