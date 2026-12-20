import json, math
from pathlib import Path
a=json.loads(Path(__file__).with_name('aggregate.json').read_text())
def solve(M,v):
    rows=[x+[y] for x,y in zip(M,v)]
    for j in range(len(rows)):
        c=rows[j][j]
        assert abs(c)>1e-10
        rows[j]=[x/c for x in rows[j]]
        for k in range(len(rows)):
            if k!=j:rows[k]=[x-rows[k][j]*y for x,y in zip(rows[k],rows[j])]
    return [row[-1] for row in rows]
print('|Panel|Islands|Blocks|Slope|Linked p|Offset p|Block RMSE base / fitted|Held-out predicted gap|Disjoint p|')
print('|'+'---|'*9)
for key,r in a.items():
    c=solve(r['matrix'],r['rhs'])
    assert abs(c[1]-r['beta'])<1e-6 and r['blocks']<=r['n']
    pred=''
    if r['training']:
        m,y,z=r['training']
        delta=sum(x*b for x,b in zip(z,solve(m,y)))
        assert abs(delta-r['held'][1])<1e-6
        pred=f'{delta:.2f}'
    def prob(p):
        n,k=p
        assert 0<k<=n
        return f'{k/n:.4f}'
    v=r['perm']
    if v:assert v[1]==math.factorial(r['blocks'])
    print('',key,r['n'],r['blocks'],f'{c[1]:.3f}',prob(r['linked']),prob(r['offset']),' / '.join(f'{e:.2f}' for e in r['rmse']),pred,prob(v[1:]) if v else '','',sep='|')
for t in ['ALLMB','ALLOTB']:
    for k in ['S','PD','joint']:
        r=a[t+'/MA/range/exclude/'+k]
        assert r['n']==13 and r['blocks']==8 and 209<r['held'][0]<210
    assert not any('/target/' in x for x in a)
