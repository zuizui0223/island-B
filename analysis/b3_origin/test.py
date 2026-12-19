"""Exact conditional tails and a spatial sign test from aggregate inputs."""
from math import comb
import json
from pathlib import Path
data=json.loads(Path(__file__).with_name("counts.json").read_text())
assert len(data)==8
extra=Path(__file__).with_name("extra.json")
if extra.exists():data+=json.loads(extra.read_text())
print("tree rule geography islands delta p_far p_two spatial_p_two")
for r in data:
    n,hi,lo=r["counts"]
    assert 0<hi<=n and 0<lo<=n and hi+lo>=n
    k=r["pos"]+r["neg"]
    assert k<=r["blocks"]<=r["islands"]
    p=min(1,2*sum(comb(k,j) for j in range(min(r["pos"],r["neg"])+1))/2**k)
    print(r["tree"],r["rule"],r["geo"],r["islands"],r["diff"],round(hi/n,6),round(min(1,2*min(hi,lo)/n),6),p)
