"""Maximal fully occupied tip clusters on a supplied exact tree. No inference of arrival events."""
import collections
import numpy as np
def descendant_counts(t,allowed):
    # Exact original tree with only the explicitly named sensitivity tips retained.
    n=np.zeros(len(t.parent),dtype=np.int32)
    n[[t.byname[s] for s in allowed]]=1
    for i in range(len(n)-1,0,-1):n[t.parent[i]]+=n[i]
    return n
def partition(t,ids,total):
    """Maximal fully recorded local descendant-tip clusters. Disjoint cover."""
    ids=list(map(int,ids))
    ct=collections.Counter()
    for u in ids:ct.update(t.ancestors(u))
    roots={}
    for u in ids:
        root=u
        for k in t.ancestors(u)[1:]:
            if ct[k]!=total[k]:break
            root=k
        roots[u]=root
    assert sum(ct[u] for u in set(roots.values()))==len(ids)
    assert all(ct[u]==total[u] for u in set(roots.values()))
    return roots
