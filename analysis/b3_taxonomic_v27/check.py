import csv,sys,json
from pathlib import Path
a=json.loads(Path(__file__).with_name('aggregate.json').read_text())
w=csv.writer(sys.stdout)
w.writerow('rank test observed null_mean exceedances draws upper_p'.split())
for level,d in a['taxonomy'].items():
    for k in ['pair_test','contrast','exact']:
        obs,mean,count,B=d[k]
        assert B==10000 and 0<=count<=B
        if k!='pair_test':
            sup=d['support' if k=='contrast' else 'exact_support']
            assert sup[1][1]==obs
        w.writerow([level,k,obs,mean,count,B,round((1+count)/(1+B),6)])
w.writerow('panel n always_I avg_correct recall_I recall_N balanced_accuracy beat_always_I'.split())
for k,(I,N,hist) in sorted(a['scores'].items()):
    t=sum(c for i,n,c in hist)
    assert t==(1 if k.endswith(('/raw','/equal_rate')) else 10000)
    assert (I,N)==((9,4) if '/MA/' in k else (9,2))
    assert all(0<=i<=I and 0<=n<=N and c>0 for i,n,c in hist)
    i=sum(i*c for i,n,c in hist)/t
    n=sum(n*c for i,n,c in hist)/t
    w.writerow([k,I+N,I,*[round(x,5) for x in [i+n,i/I,n/N,(i/I+n/N)/2,sum(c for u,v,c in hist if u+v>I)/t]]])
