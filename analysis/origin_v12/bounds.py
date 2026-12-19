"""Partial identification for the 106-island tropical supplement, v12.
Inputs are aggregate allocated coverage points and counts, never origin records.
Only explicitly tagged introduced and native records are treated as known.
"""
from pathlib import Path
import json
x=json.loads(Path(__file__).with_name('summary.json').read_text())
T,I,N,U=[x[k] for k in ['total','introduced','native','outside']]
assert 0<I+N+U<T and x['other_intro']+x['other_native']<=U
# All unresolved weight outside the focal category is assigned native here.
threshold=(T/2-I)/U
print(f'Introduced share feasible interval {I/T:.3%} to {1-N/T:.3%}')
print(f'Outside weight needed for majority if all other unknowns native: {threshold:.3%}')
for p in [0,.25,.5,.75,1]:
    print(f'Outside weight assigned introduced {p:.0%}: {(I+p*U)/T:.3%} of coverage')
print('Outside weight with same-species regional comparator:',
      (x['other_intro']+x['other_native'])/U)
print('Range mismatch among known introductions and natives:')
for s in ('I','N'):
    print(s,x[s+'_out']/(x[s+'_in']+x[s+'_out']))
assert .49<threshold<.51 and x['N_out']>0
