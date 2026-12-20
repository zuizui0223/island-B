import pickle,numpy as np,pandas as pd,zipfile,itertools
from phy import tree,ancestry
from collections import defaultdict
from sample import sample
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
m,syn,w=pickle.load(open('v19/m_private.pkl','rb'))
g=pd.read_csv('matches_private.csv')
z=zipfile.ZipFile('p3')
reg=pd.read_csv(z.open('resolved/island_tdwg_l3_mapping.csv')).query("tdwg_match_status=='accepted'").set_index('island_id').tdwg_l3_code.to_dict()
f=pd.read_csv(zipfile.ZipFile('orig.zip').open('fixed/canonical/input/chapter1_status_flora.csv.gz'),compression='gzip',low_memory=False)
trop=[i for i in focus if env.at[i,'analysis_regime']=='tropical']
f=f[f.island_id.isin(trop)]
avail=set(f[(f.origin_status=='native')&~f.status_conflict].island_id)
status={(a.island_id,a.accepted_species):('X' if a.status_conflict else a.origin_status) for a in f[f.accepted_species.isin(ids)].itertuples()}
alien=set(zip(g[g.strict].island,g[g.strict].species))
def key(s):return m[s] or s
focal=sample('ALLMB','MA')
exclude=set(map(key,set(focal.species)|set(sample('ALLOTB','MA').species)))
def hits(s):return H[[ids[x] for x in s]]
out=[]
for t in ['ALLMB','ALLOTB']:
 tips,par=tree(t)
 cand=defaultdict(list)
 for x in tips:
    if x in syn:cand[syn[x]].append(x)
 match={s:tips[s.lower()] for s in ids if s.lower() in tips}
 for s in ids:
    if s not in match and m[s] and len(cand[m[s]])==1:match[s]=tips[cand[m[s]][0]]
 anc={s:ancestry(v,par) for s,v in match.items()}
 def path(x,y):
    a,b=anc[x],anc[y]
    k=next(k for k in a if k in b)
    return a[k]+b[k]
 genera=defaultdict(list)
 for label,node in tips.items():genera[label.split()[0]].append(node)
 for i in trop:
    S=set().union(*(gift.get(j,set()) for j in donors[i]))
    B=flor[i]&S
    gaps=hits(S-B).any(0)&~hits(B).any(0)
    targets=set(focal[focal.island==i].target)
    assert all(gaps[j] for j in targets)
    region=reg.get(i)
    for method in ['tag','range']:
        ok=i in avail if method=='tag' else bool(region)
        def allowed(s):
            u=status.get((i,s),'unresolved')
            v=w.get((m[s],region))
            return (i,s) not in alien and u not in ('X','introduced') and v!='I' and (u=='native' if method=='tag' else v=='N')
        bad={key(s) for s in flor[i] if status.get((i,s)) in ['X','introduced'] or (i,s) in alien}
        native=[s for s in sorted(flor[i]) if allowed(s) and key(s) not in bad]
        for scope in ['all','exclude','target','broad']:
            if scope=='target' and not targets:continue
            js=np.flatnonzero(gaps) if scope!='target' else sorted(targets)
            if scope=='broad':js=list(range(H.shape[1]))
            pool={}
            for s in native:
                if scope!='broad' and s in S:continue
                if scope!='all' and key(s) in exclude:continue
                if H[ids[s],js].any() and (key(s) not in pool or s in match):pool[key(s)]=s
            taxa=sorted(s for s in pool.values() if s in match)

            edges=set().union(*(anc[s].keys() for s in taxa))
            pdlen=sum(par[k][1] for k in sorted(edges) if k in par)
            # Expected rooted PD after independent uniform congeneric tip draws for unresolved tips.
            from collections import Counter
            unseen=defaultdict(lambda:1.0)
            imputed=0
            for s in sorted(pool.values()):
                if s in match:continue
                nodes=genera[s.split()[0].lower()]
                if not nodes:continue
                imputed+=1
                num=Counter()
                for u in nodes:num.update(ancestry(u,par).keys())
                for e,count in num.items():
                    if e in par and e not in edges:unseen[e]*=1-count/len(nodes)
            exp=pdlen+sum(par[e][1]*(1-p) for e,p in unseen.items())
            mpd=np.mean([path(x,y) for x,y in itertools.combinations(taxa,2)]) if len(taxa)>1 else np.nan
            out.append([t,i,region,method,scope,len(js),ok,len(pool) if ok else None,len(taxa) if ok else None,pdlen if ok and (not pool or taxa) else None,mpd if ok else None,exp if ok and len(taxa)+imputed==len(pool) else None])
d=pd.DataFrame(out,columns='tree island region origin scope gaps available richness mapped PD MPD expected_PD'.split())
d.to_csv('v23/island_metrics.csv',index=False)
print(d[d.scope=='all'].groupby(['tree','origin']).available.sum())
print(d[d.island.isin(focal.island)].groupby(['scope','origin']).expected_PD.count())
