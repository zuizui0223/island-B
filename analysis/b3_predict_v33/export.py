import json,itertools
from pathlib import Path
from collections import Counter
from statistics import mean
root=Path(__file__).parent
def correct(x,y):
 return .5 if x==0 else float((x>0)==bool(y))
out={}
for panel,groups in json.loads((root/'folds.json').read_text()).items():
 if len(groups)<2:continue
 for name,weights in [('richness',(1,0)),('PD',(0,1)),('combined',(.5,.5))]:
  counts=Counter()
  differences=[]
  for g in groups:
   train=[v for h in groups if h is not g for v in h]
   prev=mean(v[2] for v in train)-.5
   dif=0
   for a,b,y in g:
    hit=correct(a*weights[0]+b*weights[1],y)
    base=correct(prev,y)
    counts[(int(y),hit,base)]+=1
    dif+=hit-base
   differences.append(dif)
  null=Counter(round(sum(x*s for x,s in zip(differences,signs)),6) for signs in itertools.product([-1,1],repeat=len(groups)))
  out[panel+'/'+name]=[len(groups),[[*k,n] for k,n in sorted(counts.items())],sorted(null.items())]
(root/'summary.json').write_text(json.dumps(out))
# Counts only, without species, island identifiers, feature values or distances.
validation={}
for panel,groups in json.loads((root/'folds.json').read_text()).items():
 if not panel.endswith('/all_realized'):continue
 summaries=[]
 for group in groups:
  v=[]
  for fn in [lambda a,b:1,lambda a,b:-1,lambda a,b:a,lambda a,b:-a,lambda a,b:b,lambda a,b:-b,lambda a,b:a+b,lambda a,b:-a-b]:
   v.append(sum(correct(fn(a,b),y) for a,b,y in group))
  summaries.append([len(group),v])
 validation[panel]=summaries
(root/'validation.json').write_text(json.dumps(validation))
