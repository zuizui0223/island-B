"""Recompute inclusive exact conditional probabilities from score frequencies."""
import json, math
from pathlib import Path
here=Path(__file__).resolve().parent
data=json.loads((here/'aggregate.json').read_text())
ref=here.parent/'b3_repeat'/'aggregate.json'
prev=json.loads((ref if ref.exists() else here/'v17.json').read_text())
print('|panel|islands|blocks|components|observed|expected|N|P upper scaled|P abs scaled|P upper mean|P abs mean|P signs ≥ observed|')
print('|---|'+'---:|'*11)
def tails(item,n,scaled):
    v,h=item
    assert sum(m for k,m in h)==n and v in dict(h)
    assert all(m>0 and isinstance(m,int) for k,m in h)
    if scaled:
        assert max(abs(k) for k,m in h)<=math.sqrt(r['blocks'])*1e8+1
    else:
        assert abs(sum(k*m for k,m in h)/n)<1
        assert abs(v/1e8-r['delta']+r['expected'])<2e-8
    return [sum(m for k,m in h if f(k)>=f(v))/n for f in (float,abs)]
for key,r in data.items():
    n=r['n']
    assert len(r['signs'])==r['blocks']+1 and sum(r['signs'])==n
    assert 1<=r['components']<=r['blocks']<=r['islands']
    assert r['variable']==r['blocks'] and r['mobile']<=r['species']
    tree,rule,geo,var=key.split('/')
    if tree!='all_genus' and var!='block_counts':
        old,=[a for a in prev if [a[k] for k in ('tree','rule','geo','restriction')]==key.split('/')]
        assert n==old['assignments'] and r['positive']==old['positive']
        for k,l in [('island','delta'),('island_null','expected')]:
            assert abs(r[k]-old[l])<1e-6
    p=tails(r['pivot'],n,True)+tails(r['centered'],n,False)+[sum(r['signs'][r['positive']:])/n]
    print('',key,r['islands'],r['blocks'],r['components'],round(r['delta'],4),round(r['expected'],4),n,*[f'{x:.6f}' for x in p],'',sep='|')
assert data['proxy/strict/all/linked']==data['proxy/strict/all/block_counts']
