import pandas as pd,numpy as np,zipfile,itertools,json
from pathlib import Path
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
f=pd.read_csv(z.open(next(x for x in z.namelist() if x.endswith('/chapter1_status_flora.csv.gz'))),compression='gzip',low_memory=False)
g=pd.read_csv('v28/geo.csv').set_index('taxon_name')
e=pd.read_csv('v28/evidence.csv')
l=pd.read_csv('v28/dir.gz',low_memory=False)
traits=['flower_primary_color','floral_form','floral_symmetry']
t=l[l.trait_name.isin(traits)&l.quality.isin(['medium','high'])&l.resolution_status.eq('resolved')&l.normalized_value.notna()]
d=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits]
a=d[~d.apply(lambda x:x.str.contains('|',regex=False,na=False)).any(axis=1)].dropna()
assert not set(e.id)&set(g.reindex(d.dropna().index).id.dropna())
a=a.copy();a['genus']=a.index.str.split().str[0]
rare=a.groupby(traits).genus.nunique().loc[lambda x:x<=2].reset_index()[traits].values
print(len(a),len(rare))
a=a.join(g)
a['native']=a.native.fillna('')
names={'J':'Jamaica','O':"O'ahu",'M':"Moloka\'i"}
codes={'J':'cf540','O':'39d93','M':'cd364'}
def hits(q):
 return (np.sum(q[:,None,:]!=rare,axis=2)==1)
for code in names:
 present=set(f[f.island_id.str.slice(-20).str[:5]==codes[code]].accepted_species)
 present_id=set(g.reindex(sorted(present)).id.dropna())
 local=e.island==code
 for mode in ['near','broad','any']:
    areas=('BLZ HON NIC PAN COS' if code=='J' else 'CAL ORE WAS MXN BRC').split()
    if mode=='broad':areas+=('MXT MXG GUA ELS FLA CLM VEN' if code=='J' else 'ARI NEV MXS MXC').split()
    source=a[a.native.str.split().map(lambda v:bool(set(v)&set(areas)))]
    shared=source.id.isin(present_id)
    gap=hits(source.loc[~shared,traits].values).any(0)&~hits(source.loc[shared,traits].values).any(0)
    if mode=='any':gap[:]=True
    h=hits(e.loc[local,['colour','form','ledger_symmetry']].values)&gap
    for j,(_,r) in enumerate(e[local].iterrows()):
        for c in r.colour.split("|"):
            if "|" in r.colour:
                if c==r.colour.split("|")[0]:h[j]=gap.copy()
                h[j]&=hits(np.array([[c,r.form,r.ledger_symmetry]]))[0]
    e.loc[local,mode]=h.any(1)
    print(code,mode,gap.sum(),h.any(1).sum(),len(e[local]))
e.to_csv('v28/traits.csv',index=False)
