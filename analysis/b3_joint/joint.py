import itertools,json,collections
import support as s
from support import pd,np

def joint(z,cols,variant):
    mixed=set(z.groupby('species').status.nunique().loc[lambda x:x>1].index)
    if variant=='remove_mixed':z=z[~z.species.isin(mixed)]
    if variant=='omit_acacia':z=z[~z.species.str.startswith('Acacia ')]
    z=z[z.groupby(cols).status.transform('nunique')==2].copy()
    if z.island.nunique()<4:return
    assert not z.duplicated(cols+['species']).any() and z.groupby('species').profile.nunique().max()==1
    assert z.block.notna().all() and z.groupby('island').block.nunique().max()==1
    block=z.groupby('island').block.first()
    comp=block.copy()
    for _,h in z.groupby('species'):
        ids=comp.loc[h.island].unique()
        comp.loc[comp.isin(ids)]=ids[0]
    tab=z.groupby(cols+['status']).dist.mean().unstack()
    obs=(tab.I-tab.N).groupby(level=0).mean().loc[block.index]
    counts=z.groupby(cols+['status']).size().unstack()
    z=z.join(counts,on=cols)
    scale=z.island.map(tab.groupby(level=0).size())
    z['u']=z.dist/scale
    z['v']=z.u*(1/z.I+1/z.N)
    D=np.zeros((1,len(block)))
    mobile=0
    for _,h in z.groupby('profile'):
        a=h[~h.species.isin(mixed)]
        x=a.groupby('species').status.first().eq('I').astype(int)
        vals=np.array(list(itertools.product([0,1],repeat=len(x))),int)
        for keys in [cols]+([['block']] if variant=='block_counts' else []):
            M=a.groupby(keys+['species']).size().unstack(fill_value=0).reindex(columns=x.index).to_numpy()
            if keys==['block']:M=(M>0).astype(int)
            vals=vals[(vals@M.T==M@x.values).all(1)]
        if variant=='unique_counts':vals=vals[vals.sum(1)==x.sum()]
        mobile+=int((np.ptp(vals,axis=0)>0).sum())
        j=np.where((vals==x.values).all(1))[0].item()
        vals[[0,j]]=vals[[j,0]]
        coef=a.groupby(['species','island']).v.sum().unstack().reindex(index=x.index,columns=block.index).fillna(0)
        change=(vals-x.values)@coef.to_numpy()
        assert len(D)*len(change)<100000
        D=(D[:,None,:]+change[None,:,:]).reshape(-1,len(block))
    D+=obs.values
    B=np.stack([D[:,block.values==b].mean(1) for b in block.unique()],axis=1)
    C=B-B.mean(0)
    den=np.linalg.norm(C,axis=1)
    score=np.divide(C.sum(1),den,where=den>1e-9,out=np.zeros(len(B)))
    pos=(B>1e-8).sum(1)
    def hist(arr):
        k=np.rint(arr*1e8).astype(int).tolist()
        assert np.sum(arr>=arr[0]-1e-9)==sum(v>=k[0] for v in k)
        assert np.sum(abs(arr)>=abs(arr[0])-1e-9)==sum(abs(v)>=abs(k[0]) for v in k)
        return [k[0],sorted(collections.Counter(k).items())]
    return dict(islands=len(block),blocks=B.shape[1],components=comp.nunique(),species=z.species.nunique(),mobile=mobile,cells=len(tab),n=len(B),
        variable=int((np.ptp(B,axis=0)>1e-8).sum()),island=round(D[0].mean(),8),island_null=round(D.mean(),8),
        delta=round(B[0].mean(),8),expected=round(B.mean(),8),positive=int(pos[0]),signs=np.bincount(pos,minlength=B.shape[1]+1).tolist(),
        pivot=hist(score),centered=hist(C.mean(1)))
out={}
for tree in ['proxy','event','all_genus']:
    s.d=pd.read_csv(tree+'_private.csv')
    for rule,geo,exact,cols,z in s.samples():
        if not exact or rule not in ['tagged','strict','explicit']:continue
        focal=(tree,rule,geo)==('proxy','strict','all')
        if not focal and (geo!='all' and (rule!='strict' or tree!='proxy')):continue
        for var in (['linked','block_counts','unique_counts','remove_mixed','omit_acacia'] if focal else ['linked']):
            r=joint(z,cols,var)
            if r:out['/'.join([tree,rule,geo,var])]=r
json.dump(out,open('v18/aggregate.json','w'),separators=(',',':'))
