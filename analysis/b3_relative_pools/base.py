import pickle,numpy as np,pandas as pd,itertools
from sample import sample
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
extra,complete,boost,rare,main,partial=pickle.load(open('v24/trait_private.pkl','rb'))
m,syn,w=pickle.load(open('v24/m_private.pkl','rb'))
f=pd.read_csv('v22/flora_private.csv')
g=pd.read_csv('matches_private.csv')
alien=set(zip(g[g.strict].island,g[g.strict].species))
focal=sample('ALLMB','MA')
def key(s):return m.get(s) or s
ex=set(map(key,set(focal.species)|set(sample('ALLOTB','MA').species)))
reg=focal.groupby('island').region.first().to_dict()
def hits(s):return H[[ids[x] for x in s]]
import re
from collections import defaultdict
# Reuse the v24 trait universe for both origins.
def checklist():
    local=defaultdict(set)
    names=pd.read_csv('map_private.csv').query('iou>.8').set_index('island').name.to_dict()
    codes={"Läna'i":"L","Kaua'i":"K","O'ahu":"O","Moloka'i":"Mo","Hawai'i (Big Island)":"H","Maui":"M"}
    for row in open('v24/h.txt'):
        a=re.match(r"^\s*([A-Z][a-z]+ [a-z-]+)\s.*?\s+nat\s+((?:(?:Ni|Le|Kl|K|O|Mo|L|M|Ka|H)\s+)+)",row)
        if a:
            for i,r in reg.items():
                if r=='HAW' and codes[names[i]] in a[2].split():local[i].add(a[1])
    for x in open('v24/ast.html').read().split('<li class="species_record">')[1:]:
        x=x.split('</li>')[0]
        q=re.search(r'<b><i>([A-Z][a-z]+ [a-z-]+)</i></b>',x)
        if q and 'MINDANAO' in x.split('<b>Distribution:</b>')[-1].split('<b>Notes:')[0] and 'annotation naturalized' in x:
            local[next(i for i,r in reg.items() if r=='PHI')].add(q[1])
    pairs=pd.read_csv('map_private.csv').query('area1>=.9 and area2>=.9 and iou>=.8 and is_island==1')
    pairs=pairs[pairs.island.isin(reg)&~pairs.name.isin(['Trinidad and Tobago','Guadeloupe','Mayotte'])]
    tx=pd.read_csv('glo/glonaf_taxon_wcvp.csv',low_memory=False)
    tx=tx[(tx.wcvp_taxon_status=='Accepted')&(tx.wcvp_taxon_rank=='Species')&tx.accepted_plant_name_id.notna()]
    x=pd.read_csv('glo/glonaf_flora2.csv',low_memory=False)
    x=x[x.status.isin(['Naturalized','Invasive'])&x.region_id.isin(pairs.id)].merge(tx[['id','taxa_accepted']],left_on='taxon_wcvp_id',right_on='id')
    for i,j in zip(pairs.island,pairs.id):local[i].update(x.loc[x.region_id==j,'taxa_accepted'])
    return local
local=checklist()
def inputs(i,mode):
    h=f[f.island_id.eq(i)]
    S=set().union(*(gift.get(j,set()) for j in donors[i]))
    gaps=np.flatnonzero(hits(S-flor[i]).any(0)&~hits(S&flor[i]).any(0))
    block=set(map(key,set().union(*(main[j] for j in donors[i]))))|ex
    block.update(key(s) for s in h[h.status_conflict].accepted_species)
    island=set(h.accepted_species)|extra[i]|local[i]
    n=set(map(key,set(h[h.origin_status.eq('native')].accepted_species)|extra[i]))
    a=set(map(key,set(h[h.origin_status.eq('introduced')].accepted_species)|local[i]))
    rn={key(s) for s in island if w.get((m.get(s),reg[i]))=='N'}
    ra={key(s) for s in island if w.get((m.get(s),reg[i]))=='I'}
    block.update((n|rn)&(a|ra))
    if mode=='range':n|=rn;a|=ra
    p={k:sorted(s for s in island if key(s) in labels-block) for k,labels in [('I',a),('N',n)]}
    assert not (set(map(key,p['I']))&set(map(key,p['N'])))
    return p,gaps
