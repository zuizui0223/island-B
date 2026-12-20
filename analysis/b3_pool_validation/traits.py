from sample import *
import numpy as np,zipfile,glob,re
from collections import defaultdict
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
u=sample('ALLMB','MA')
z=zipfile.ZipFile('orig.zip')
traits=['flower_primary_color','floral_form','floral_symmetry']
l=pd.read_csv(z.open('fixed/realm/evidence/all_analysis_eligible_trait_ledger.csv.gz'),compression='gzip')
t=l[l.trait_name.isin(traits)&l.evidence_quality.isin(['high','medium'])&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains('|',regex=False)]
d=t[t.evidence_scope=='species_direct'].pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits]
profiles=sorted(set(map(tuple,d.dropna().to_numpy())))
assert len(profiles)==100 and all(tuple(d.loc[k])==profiles[v] for k,v in ids.items())
rare=np.array(profiles)[R]
fl=pd.read_csv('v22/flora_private.csv')
reg=u.groupby('island').region.first().to_dict()
names=pd.read_csv('map_private.csv').query('iou>.8').set_index('island').name.to_dict()
ext=defaultdict(set)
for r in open('v24/h.txt'):
 q=re.match(r"^\s*([A-Z][a-z]+ [a-z-]+)\s.*?\s+(end|ind)\s+((?:(?:Ni|Le|Kl|K|O|Mo|L|M|Ka|H)\s+)+)",r)
 if q:
    for k in q[3].split():
        if k in ['K','O','Mo','L','M','H']:ext[k].add(q[1])
for x in open('v24/ast.html').read().split('<li class="species_record">')[1:]:
 x=x.split('</li>')[0]
 q=re.search(r'<b><i>([A-Z][a-z]+ [a-z-]+)</i></b>',x)
 if q and 'MINDANAO' in x.split('<b>Distribution:</b>')[-1].split('<b>Notes:')[0] and 'annotation native' in x:ext['Mindanao'].add(q[1])
print({k:len(v) for k,v in ext.items()})
extra={}
for i,k in reg.items():
 if k=='PHI':extra[i]=ext['Mindanao']
 elif k=='HAW':extra[i]=ext[{"Läna'i":"L","Kaua'i":"K","O'ahu":"O","Moloka'i":"Mo","Hawai'i (Big Island)":"H","Maui":"M"}[names[i]]]
 else:extra[i]=set()
allnames=set(fl.accepted_species)|set.union(*extra.values())
nh=pd.read_csv('v24/combined.csv',low_memory=False)
color={x:y for y,z in {'white':'white whitish','red_pink':'pink rose red reddish','blue_purple':'purple blue violet purplish','green_brown_inconspicuous':'green brown greenish','yellow_orange':'yellow yellowish orange'}.items() for x in z.split()}
form={'campanulate':'bell_campanulate','tubular':'tubular','urceolate':'urn_urceolate','rotate':'open_radial','infundibuliform':'funnel_trumpet','papilionaceous':'papilionaceous'}
sy={x:x for x in ['actinomorphic','zygomorphic','asymmetric']}
nh=nh[nh.taxon.isin(allnames)&~nh.taxon.duplicated(keep=False)].set_index('taxon')
def hue(r):
 h=[x for x in r if pd.notna(x)]
 return color.get(h[0]) if h and all(x in color and color[x]==color.get(h[0]) for x in h) else None
e=pd.DataFrame({traits[0]:nh[['flower colour','corolla colour','petal colour']].apply(hue,axis=1),traits[1]:nh['flower shape'].map(form),traits[2]:nh['flower symmetry'].map(sy)})
print(l[l.evidence_scope=='genus_consensus'].evidence_quality.value_counts());gen=l[(l.evidence_scope=='genus_consensus')&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains('|',regex=False)].pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits]
partial=d.reindex(sorted(allnames)).fillna(e)
complete=partial.dropna()
boost=partial.fillna(gen).dropna()
print(len(allnames),len(complete),len(boost),len(set(complete.index)-set(ids)))
don=pd.read_csv(z.open('fixed/source/source/gift_native_mainland_flora.csv.gz'),compression='gzip')
main=don.groupby('entity_ID').work_species.agg(set).to_dict()
for i,r in reg.items():
 h=fl[fl.island_id==i]
 n=(set(h[(h.in_range|h.origin_status.eq('native'))&~h.alien&~h.origin_status.eq('introduced')].accepted_species)|extra[i])-set().union(*(main[j] for j in donors[i]))
 print(r,len(n),len(n&set(complete.index)),len(n&set(boost.index)),len(n&set(complete.index)-set(ids)),len(extra[i]-set(h.accepted_species)))
pickle.dump((extra,complete,boost,rare,main,partial),open('v24/trait_private.pkl','wb'))
