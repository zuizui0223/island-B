import csv,sys,json
from pathlib import Path
x=json.loads(Path(__file__).with_name('aggregate.json').read_text())
w=csv.writer(sys.stdout)
w.writerow('panel n always_I correct recall_I recall_N balanced_accuracy beat_always_I perfect'.split())
x.update(json.loads(Path(__file__).with_name("block.json").read_text()))
assert len(x)==384
for key,(i,n,h) in sorted(x.items()):
    tree,panel,scenario,*group,model,scope=key.split('/')
    assert (i,n)==((1,2) if scope=='three' else (9,2 if panel=='base' else 4))
    b=sum(q for a,c,q in h)
    assert b==(10000 if 'thin' in model else 1)
    assert all(0<=a<=i and 0<=c<=n and q>0 for a,c,q in h)
    r=sum(a*q for a,c,q in h)/b
    s=sum(c*q for a,c,q in h)/b
    w.writerow([key,i+n,i,*[round(t,5) for t in (r+s,r/i,s/n,(r/i+s/n)/2,sum(q for a,c,q in h if a+c>i)/b,sum(q for a,c,q in h if a+c==i+n)/b)]])
for file in ['bounds.json','partial.json']:
    for key,(m,full,three) in json.loads(Path(__file__).with_name(file).read_text()).items():
        assert m==sum(full)==sum(three)==(1309 if file=='bounds.json' else 282744)
        if key.endswith('/blocked'):assert three[0]==m
        print(file,key,'correct range',min(j for j,a in enumerate(full) if a),max(j for j,a in enumerate(full) if a),'three',three)
