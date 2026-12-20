"""Evaluate paired forecasts and enumerate every maximum disjoint island set."""
import csv,itertools,json,sys
from pathlib import Path
base=Path(__file__).parent
w=csv.writer(sys.stdout)
w.writerow('panel islands distance_hits richness_hits PD_hits independent_capacity subsets distance_beats_both'.split())
for panel,inputs in json.loads((base/'graph.json').read_text()).items():
 votes=inputs['votes']
 conflicts=set(map(tuple,inputs['conflicts']))
 for size in range(len(votes),0,-1):
  subsets=[s for s in itertools.combinations(range(len(votes)),size) if all(e not in conflicts for e in itertools.combinations(s,2))]
  if subsets:break
 wins=0
 for indices in subsets:
  d,n,p=map(sum,zip(*(votes[i] for i in indices)))
  wins+=d>max(n,p)
 hits=list(map(sum,zip(*votes)))
 w.writerow([panel,len(votes),*hits,size,len(subsets),wins])
