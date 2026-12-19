import itertools,json,collections
import pandas as pd,numpy as np

def joint(z,cols,variant):
    mixed=set(z.groupby('species').status.nunique().loc[lambda x:x>1].index)
    if variant=='remove_mixed':z=z[~z.species.isin(mixed)]
    if variant=='omit_acacia':z=z[~z.species.str.startswith('Acacia ')]
    z=z[z.groupby(cols).status.transform('nunique')==2].copy()
    if z.island.nunique()<3:return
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
from disjoint import subsets
from panels import panel,cols
for tree in ['WP','ALLMB','ALLOTB']:
 for mode in ['old','local','clean','regional','dual','full','retain','tag','native','noJava','noHAW','regional_native','pure']:
    if tree=='WP' and mode not in ['old','local']:continue
    z=panel(tree,{'native':'local','noHAW':'local','noJava':'local','regional_native':'regional','pure':'local'}.get(mode,mode))
    if 'native' in mode:z=z[(z.status!='N')|(z.ext=='N')]
    if mode=='pure':z=z[z.direct_tip]
    if mode=='noHAW':z=z[z.region!='HAW']
    if mode=='noJava':z=z[z.region!='JAW']
    z=z[z.groupby(cols).status.transform('nunique')==2]
    assert z.groupby('species').profile.nunique().max()==1
    assert z.dropna(subset=['accepted']).groupby('accepted').species.nunique().max()==1
    r=joint(z,cols,'linked')
    if r:
        out[tree+'/'+mode]=r
        print(tree,mode,*[r[k] for k in ['islands','blocks','components','species','cells','n','positive']],round(r['delta'],2),round(r['expected'],2),*[round(sum(n for a,n in h if abs(a)>=abs(v))/r['n'],4) for v,h in [r['pivot'],r['centered']]])
for tree in ['proxy','ALLMB','ALLOTB']:
 if tree=='proxy':
    z=pd.read_csv('proxy_private.csv')
    z.loc[z.strict & z.status.eq('U'),'status']='I'
    z=z[z.status!='U']
 else:z=panel(tree,'local')
 for mode in (['old'] if tree=='proxy' else ['native','local']):
    u=z if mode!='native' else z[(z.status=='I')|(z.ext=='N')]
    u=u[u.groupby(cols).status.transform('nunique')==2]
    for i,a in enumerate(subsets(u)):
        r=joint(a,cols,'linked')
        assert r and r['components']==r['blocks']
        out[f'{tree}/{mode}_disjoint{i+1}']=r
        print(tree,mode,i,r['islands'],r['components'],r['positive'],round(r['delta'],2),r['n'],*[sum(n for t,n in h if abs(t)>=abs(v))/r['n'] for v,h in [r['pivot'],r['centered']]])
json.dump(out,open('v19/aggregate.json','w'),separators=(',',':'))
