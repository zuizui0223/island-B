from pathlib import Path
import json,math
path=Path(__file__).parent
a=json.loads((path/'aggregate.json').read_text())['taxonomy']
for k,(obs,pmf) in json.loads((path/'null.json').read_text()).items():
    rank,control=k.split('_')
    i,mean,count,B=a[rank]['contrast' if control=='frequency' else 'exact']
    assert obs==i and min(pmf)>=0 and abs(sum(pmf)-1)<1e-8
    p=math.fsum(pmf[obs:])
    assert abs(count/B-p)<6*math.sqrt(p*(1-p)/B)+1/B
    print(k,obs,round(sum(j*v for j,v in enumerate(pmf)),4),p)
