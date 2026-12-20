from base import *
added,alltax=pickle.load(open("v26/input.pkl","rb"))
extra,complete,boost,rare,main,partial=pickle.load(open("v26/trait_private.pkl","rb"))
m,syn,w=pickle.load(open("v26/m_private.pkl","rb"))
fam=pickle.load(open("v26/fam.pkl","rb"))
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
# Limit to WCVP-resolved species in families with direct floral records.
valid={fam.get(syn.get(s.lower())) for s in ids}-{None}
wider={key(s) for t in ('ALLMB','ALLOTB') for s in pd.read_csv('v19/'+t+'_private.csv').species}
assert not ex-wider
states=ledger.pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits]
codes={}
for typ in ['review','ledger']:
 d={}
 for s,v in build(typ).items():
    k=syn.get(s.lower())
    if k:d[k]=d.get(k,v)&v
 codes[typ]=d
valid.update(fam[k] for k in codes["review"])
out=[];audit=[];sets={}
for i,r in reg.items():
 h=f[f.island_id.eq(i)]
 donors0={key(s) for j in donors[i] for s in main[j]}
 block=donors0|wider|{key(s) for s in h[h.status_conflict].accepted_species}
 gaps=inputs(i,'tag')[1]
 prev={'I':set(h[h.origin_status.eq('introduced')].accepted_species)|local[i],'N':set(h[h.origin_status.eq('native')].accepted_species)|extra[i]}
 def keep(names):return {m[s] for s in names if m.get(s) and fam.get(m[s]) in valid}
 for mode in ['prior','tag','range','noGRIIS']:
    new={k:keep(v) for k,v in added[i].items()}
    a={k:keep(v) | (set() if mode=='prior' or mode=='noGRIIS' and r=='JAM' else new[k]) for k,v in prev.items()}
    universe=keep(set(h.accepted_species))|a['I']|a['N']
    geo={k:{s for s in universe if w.get((s,r))==k} for k in a}
    conflict=(a['I']|geo['I'])&(a['N']|geo['N'])
    for k in a:
        x=(a[k]|(geo[k] if mode=='range' else set()))-block-conflict
        assert not x&wider
        if mode=='tag':audit.append([i,r,k,len(new[k]),len((new[k]-keep(prev[k])-conflict)),len((new[k]-keep(prev[k]))&x),len(new[k]&conflict)])
        for typ,code in codes.items():
            known=x&code.keys()
            for scope,jj in [('gaps',gaps),('target',focal[focal.island==i].target.unique())]:
                hits0={s for s in known if code[s][jj].any()}
                sets[i,k,mode,typ,scope]=hits0
                out.append([i,r,k,mode,typ,scope,len(x),len(known),len(hits0)])
d=pd.DataFrame(out,columns='island region role mode trait scope total known S'.split())
d['coverage']=d.known/d.total
d.to_csv('v26/counts.csv',index=False)
pd.DataFrame(audit,columns='island region role resolved new_nonconflict new_retained conflict'.split()).to_csv('v26/audit.csv',index=False)
pickle.dump(sets,open('v26/sets.pkl','wb'))
print(d.query('trait=="review" and scope=="gaps" and (mode=="tag" or mode=="range" and region in ["JAM","MOL","PHI"])').drop(columns=['island','trait','scope']).round(4).to_string(index=False))
