"""Run FD's pinned prefix unchanged, followed by independent genus summary."""
import sys, subprocess
from pathlib import Path
fd=Path(sys.argv[1]).resolve()
output=Path(sys.argv[2]).resolve()
src=fd/'scripts/fabaceae_loss_scenarios.py'
s=src.read_text()
marker="out['mechanism_coverage']="
assert s.count(marker)==1
prefix=s.split(marker)[0]
suffix=r'''
# Species-level summary, with observed + 199 phylogenetic rank surrogates;
# same fixed 297-web roster for all pre-removal modes.
output=__OUTPUT__
Z=np.column_stack([y,YY[:,:199]]).T
genera=np.array([names[i].split()[0] for i in bs])
rowsout=[]; nullout=[]
for mode in ('all','noBombus','no4'):
    excl=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
    rr=[]; aa=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        q={p:np.array([i for i in a if genera[i] not in excl],int) for p,a in pl.items()}
        assert all(len(a)>0 for a in q.values())
        pool=np.unique(np.concatenate(list(q.values())))
        k=max(1,int(np.floor(.5*len(pool)+.5)))
        for p in sorted(set(q)&fab):
            a=q[p]; vals=Z[:,a]; dd=np.abs(vals[:,:,None]-vals[:,None,:])
            cross=genera[a,None]!=genera[a][None,:]
            red=((dd<=.25)&cross).any(2).mean(1)
            red5=((dd<=.5)&cross).any(2).mean(1)
            anyred=((dd<=.25).sum(2)>1).mean(1)
            # Uniform tie probabilities for exposure; actual coverage expected
            # over deterministic seeded permutations of cutoff ties.
            rng=np.random.default_rng(261226+wi)
            order=np.argsort(-Z[:,pool]+rng.uniform(0,1e-10,(len(Z),len(pool))),axis=1)
            loss=np.zeros_like(order,bool);np.put_along_axis(loss,order[:,:k],True,axis=1)
            l=loss[:,np.searchsorted(pool,a)]; near=dd<=.25
            un=(~(near&~l[:,None,:]).any(2)).mean(1)
            # Exact random removal baseline, same network pool and count.
            from math import comb
            nc=near.sum(2); ref=np.array([comb(k,j)/comb(len(pool),j) if j<=k else 0. for j in range(len(a)+1)])[nc].mean(1)
            rr.append(dict(plant=p,source=mp[key[0]],web=wi,nbee=len(a),red=red[0],red5=red5[0],anyred=anyred[0],extra_uncovered=un[0]-ref[0],large_exposure=l[0].mean()-k/len(pool)))
            aa.append(red)
    d=pd.DataFrame(rr);assert len(d)==528 and d.web.nunique()==297
    A=np.array(aa)
    for p,h in d.groupby('plant'):
        cols=['red','red5','anyred','extra_uncovered','large_exposure','nbee']
        x=h.groupby(['source','web'])[cols].mean().groupby('source').mean()
        v=x.mean()
        w=(1/h.groupby('source').web.transform('nunique')/h.source.nunique()).to_numpy()
        null=w@A[h.index]
        assert abs(null[0]-v.red)<1e-9
        rowsout.append(dict(plant=p,mode=mode,webs=h.web.nunique(),sources=h.source.nunique(),**v.to_dict()))
        nullout.append(dict(plant=p,mode=mode,**{f'n{i}':x for i,x in enumerate(null[1:])}))
    print('FD species',mode,d.plant.nunique(),d.web.nunique(),flush=True)
pd.DataFrame(rowsout).to_csv(output/'FD_SPECIES.csv',index=False)
pd.DataFrame(nullout).to_csv(output/'FD_NULL.csv',index=False)
'''
output.mkdir(parents=True,exist_ok=True)
target=fd/'scripts/_v79_extract.py'
target.write_text(prefix+suffix.replace('__OUTPUT__',f'Path({str(output)!r})'))
subprocess.run([sys.executable,'-u',str(target)],cwd=fd,check=True)
