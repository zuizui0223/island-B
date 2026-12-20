from base import *
from phy import tree,ancestry
from collections import defaultdict,Counter
import zipfile
traits=list(partial.columns)
ledger=pd.read_csv(zipfile.ZipFile('orig.zip').open('fixed/realm/evidence/all_analysis_eligible_trait_ledger.csv.gz'),compression='gzip')
ledger=ledger[ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.trait_name.isin(traits)]
states=ledger.pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits].reindex(partial.index)
manual={'Cyrtandra dentata':(1,'tubular'),'Brasenia schreberi':(1,'open_radial'),'Emilia sonchifolia':(0,'blue_purple'),'Heritiera littoralis':(0,'blue_purple'),'Dracontomelon dao':(0,'white')}
def build(kind):
 a=states.copy()
 if kind!='ledger':a=a.fillna(partial)
 if kind in ('review','genus','noBrasenia'):
    for s,(k,v) in manual.items():
        if s=='Brasenia schreberi' and kind=='noBrasenia':continue
        name=traits[k];old=a.at[s,name]
        a.at[s,name]='|'.join(sorted(set(str(old).split('|')+[v]))) if pd.notna(old) else v
    a.loc['Canavalia hawaiiensis',traits[:2]]=['white|red_pink','papilionaceous']
 if kind=='genus':a=a.fillna(boost)
 if kind=='single':a=complete
 res={}
 for s,row in a.dropna().iterrows():
    combos=np.array(list(itertools.product(*(v.split('|') for v in row))))
    diff=(combos[:,None,:]!=rare).sum(2)
    res[s]=(diff==1).all(0)
 return res
codes={k:build(k) for k in ['ledger','single','external','review','noBrasenia','genus']}
# Stronger exclusion removes every recorded tropical filler in the direct-trait tree panels.
wider=set()
for t0 in ['ALLMB','ALLOTB']:
 wider.update(map(key,pd.read_csv('v19/'+t0+'_private.csv').species))
codes['wide']={k:v for k,v in codes['review'].items() if key(k) not in wider}
out=[];pools={}
cache={(i,k):inputs(i,k) for i in reg for k in ["tag","range"]}
for t in ['ALLMB','ALLOTB']:
 tips,par=tree(t)
 cand=defaultdict(list)
 for x in tips:
    if x in syn:cand[syn[x]].append(x)
 genera=defaultdict(list)
 for label,node in tips.items():genera[label.split()[0]].append(node)
 match={s:tips[s.lower()] for s in partial.index if s.lower() in tips}
 for s in partial.index:
    if s not in match and m.get(s) and len(cand[m[s]])==1:match[s]=tips[cand[m[s]][0]]
 anc={s:ancestry(v,par) for s,v in match.items()}
 for i,region in reg.items():
    for origin in ['range','tag']:
        if origin=='tag' and region in ['PHI','MOL']:continue
        pair,js=cache[i,origin]
        for role,native in pair.items():
          for scope,jj in [('gaps',js),('target',focal[focal.island==i].target.unique())]:
            for kind,code in codes.items():
                pool={}
                for s in native:
                    if s in code and code[s][jj].any() and (key(s) not in pool or s in match):pool[key(s)]=s
                taxa=sorted(s for s in pool.values() if s in match)
                edges=set().union(*(anc[s].keys() for s in taxa))
                pdlen=sum(par[k][1] for k in sorted(edges) if k in par)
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

                assert not set(pool)&ex
                pools[(t,i,origin,scope,kind,role)]=set(pool)
                out.append([t,i,region,origin,scope,kind,role,len(pool),len(taxa),imputed,pdlen,exp,len(js),len(set(key(s) for s in native if s in code))])
d=pd.DataFrame(out,columns='tree island region origin scope kind role S mapped imputed tip_PD PD gaps eligible'.split())
d.to_csv('v25/metrics.csv',index=False)
pickle.dump(pools,open('v25/pools_private.pkl','wb'))
print(d.query("tree=='ALLMB' and kind=='review' and scope=='gaps'").pivot(index=['origin','region','island'],columns='role',values=['S','PD','eligible']).round(1).to_string())
