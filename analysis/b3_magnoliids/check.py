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
def p(t):
    n,lo,two=t
    assert 0<lo<=n and 0<two<=n
    return two/n
print('|Panel|Islands|Blocks|Cells|Slope|Linked p|Offset p|Slope omitting one block|Predicted gap at min / max|Separate block slope and p|')
print('|'+'---|'*10)
for key,r in a.items():
    M=r['matrix']
    co=solve(M,r['rhs'])
    assert abs(co[1]-r['beta'])<1e-6 and abs(M[0][0]-r['blocks'])<1e-7
    assert abs(r['rhs'][0]/M[0][0]-r['mean'])<1e-7
    pred=' / '.join(f'{co[0]+co[1]*math.log2(1+x):.2f}' for x in r['limits']) if len(co)==2 else ''
    b=r['block_test']
    if b:assert b[1]==math.factorial(r['blocks'])
    block=f'{b[0]:.2f}, {p(b[1:]):.4f}' if b else ''
    print('',key,r['islands'],r['blocks'],r['cells'],f'{co[1]:.3f}',f"{p(r['linked']):.4f}",f"{p(r['offset']):.4f}",' to '.join(f'{x:.2f}' for x in r['loo']),pred,block,'',sep='|')
for tree in ('ALLMB','ALLOTB'):
 for name,g,expected in [('base/tag',6,11),('MA/range',8,13)]:
    r=a[tree+'/'+name]
    assert (r['blocks'],r['islands'])==(g,expected)
assert abs(a['ALLMB/base/tag']['mean']-50.841)<0.001
assert abs(a['ALLMB/MA/range']['mean']-23.8316)<0.001
