"""Recompute inclusive exact conditional probabilities from score frequencies."""
import json, math
from pathlib import Path
here=Path(__file__).resolve().parent
data=json.loads((here/'aggregate.json').read_text())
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
    p=tails(r['pivot'],n,True)+tails(r['centered'],n,False)+[sum(r['signs'][r['positive']:])/n]
    print('',key,r['islands'],r['blocks'],r['components'],round(r['delta'],4),round(r['expected'],4),n,*[f'{x:.6f}' for x in p],'',sep='|')
coverage=json.loads((here/'coverage.json').read_text())
for name,row in coverage.items():
    nt,total,raw,linked,f,fr,fl,m,mr,ml,gaps,used=row
    assert raw<=linked<=total and fr<=fl<=f and mr<=ml<=m and used<=gaps
    print(f'\n{name} filler coverage {fl}/{f} ({fl/f:.1%}), mainland {ml}/{m} ({ml/m:.1%})')
for t,s,b in [('proxy','old',3),('ALLMB','local',4),('ALLOTB','local',4),('ALLMB','native',3),('ALLOTB','native',3)]:
    subsets=[a for k,a in data.items() if k.startswith(t+'/'+s+'_disjoint')]
    assert subsets and all(a['components']==a['blocks']==b for a in subsets)
assert data['ALLMB/local']['islands']==12
assert data['ALLMB/native']['islands']==11
