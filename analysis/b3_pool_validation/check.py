from pathlib import Path
import json,math,csv,sys
d=json.loads(Path(__file__).with_name('aggregate.json').read_text())
def score(t):
    i,miss_i,n,miss_n,ss,w=t
    assert min(t)>=0 and i+miss_i>0 and n+miss_n>0
    return [i+n,round((i/(i+miss_i)+n/(n+miss_n))/2,4),round(math.sqrt(ss/w),3)]
writer=csv.writer(sys.stdout)
writer.writerow('key n correct BA RMSE base_correct base_BA base_RMSE always_I_correct min_train_blocks fallback observed_gap predicted_gap'.split())
for k,r in sorted(d.items()):
    m=r['model'];a=r['baseline']
    assert sum(m[:2])==sum(a[:2]) and sum(m[2:4])==sum(a[2:4])
    total=sum(m[:4])
    assert total==(3 if 'three' in k else 13 if '/MA/' in k else 11)
    assert r['min_blocks']>=1
    writer.writerow([k,total,*score(m),*score(a),sum(m[:2]),r['min_blocks'],r['fallback'],*[round(x,3) if x!=None else '' for x in r.get('gap',[None,None])]])
for tree in ['ALLMB','ALLOTB']:
    assert all(tree+'/MA/range/'+s+'/review/PD/purge' in d for s in ['gaps','target'])
