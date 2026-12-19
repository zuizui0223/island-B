import itertools as it
def subsets(z):
    groups=z.groupby('block').species.agg(set).to_dict()
    for size in range(len(groups),0,-1):
        good=[a for a in it.combinations(sorted(groups),size) if all(groups[i].isdisjoint(groups[j]) for i,j in it.combinations(a,2))]
        if good:
            for a in good:yield z[z.block.isin(a)]
            return
