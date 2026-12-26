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
def targeted_probability(values,k):
    a=np.asarray(values)
    return np.array([np.clip((k-np.sum(a>v))/np.sum(a==v),0,1) for v in a])
assert np.allclose(targeted_probability([1,2,2,3],2),[0,.5,.5,1])
output=__OUTPUT__
result=[]
cross=[]
for mode in ('all','noBombus','no4'):
    excl=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
    rr=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        q={p:np.array([i for i in a if names[bs[i]].split()[0] not in excl],dtype=int) for p,a in pl.items()}
        assert all(len(a)>0 for a in q.values())
        pool=np.unique(np.concatenate(list(q.values())))
        k=max(1,int(np.floor(.5*len(pool)+.5)))
        probs=targeted_probability(y[pool],k)
        assert abs(probs.sum()-k)<1e-7
        for p in sorted(set(q)&fab):
            a=q[p];excess=float(probs[np.searchsorted(pool,a)].mean()-k/len(pool))
            rr.append(dict(genus=p.split()[0],plant=p,web=wi,source=mp[key[0]],exposure=excess,mean_ITD=float(y[a].mean()),upper_share=float((y[a]>=cut).mean())))
    d=pd.DataFrame(rr)
    assert len(d)==528 and d.web.nunique()==297,(len(d),d.web.nunique())
    for genus,g0 in d.groupby('genus'):
        cols=['exposure','mean_ITD','upper_share']
        gv=g0.groupby(['source','web'])[cols].mean().groupby('source').mean()
        a=gv.mean(); se=gv.std(ddof=1)/np.sqrt(len(gv))
        result.append(dict(genus=genus,mode=mode,n=len(g0),webs=g0.web.nunique(),sources=len(gv),species=g0.plant.nunique(),**a.to_dict(),exposure_se=se.exposure))
        if mode=='all':
            cross.extend(dict(genus=genus,reported_name=p) for p in sorted(g0.plant.unique()))
    print('FD_FIXED',mode,len(d),d.web.nunique(),d.genus.nunique(),flush=True)
pd.DataFrame(result).to_csv(output/'FD_GENUS.csv',index=False)
pd.DataFrame(cross).to_csv(output/'FD_TAXON.csv',index=False)
print('FD_GENUS\n'+pd.DataFrame(result).to_string(index=False),flush=True)
'''
output.mkdir(parents=True,exist_ok=True)
target=fd/'scripts/_v69_extract.py'
target.write_text(prefix+suffix.replace('__OUTPUT__',f'Path({str(output)!r})'))
subprocess.run([sys.executable,'-u',str(target)],cwd=fd,check=True)
