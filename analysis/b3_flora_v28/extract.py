from read import *
import pandas as pd
from pathlib import Path
import hashlib
d=pd.read_csv('other.csv')
g=pd.read_csv('geo.csv').set_index('taxon_name')
nh=pd.read_csv('nhm.csv',low_memory=False)
rows=[]
def add(s,c,t,src,ref,path,why):
 m=d[d.accepted_species==s]
 if not m.floral_symmetry.notna().all():print("No symmetry",s);return
 assert len(m)>0 and m.n.max()<3 and not m.floral_form.notna().any()
 assert m.floral_symmetry.notna().all() and not set(m.flower_primary_color.dropna())-{c}
 if s not in g.index:print('ambiguous',s);return
 assert g.at[s,'native'] in ['JAM','HAW']
 for _,r in m.iterrows():
    if r.code!='J':assert {'O':'O`ahu','M':'Moloka`i'}[r.code] in read(path).split('endemic to ')[1].split('.')[0]
    rows.append([r.code,s,g.at[s,'id'],c,t,r.floral_symmetry,1+int(pd.isna(r.flower_primary_color)),why,src,ref,hashlib.sha256(Path(path).read_bytes()).hexdigest()])
for path in sorted(glob.glob('*.htm')):
 s=path[:-4].replace('_',' ');a,b=s.split()
 src='https://naturalhistory2.si.edu/botany/hawaiianflora/speciesdescr.cfm?genus='+a+'&species='+b
 x=read(path);u=x[x.rfind('corolla '):]
 if a=='Cyrtandra' and u.startswith('corolla white,') and b!='sandwicensis':
    if 'tube narrowly funnelform' in u[:95]:t='funnel_trumpet'
    elif re.search('tube (sub)?cylindrical',u[:95]):t='tubular'
    else:continue
    add(s,'white',t,src,'Flowers',path,'white corolla, explicit tube shape')
 if a=='Bidens' and 'rays yellow' in x and 'disk florets' in x:
    add(s,'yellow_orange','composite_head',src,'Flowers',path,'yellow rays and disk florets, symmetry at head scale')
 if s=='Canavalia galeata' and all(v in u for v in ['dark purple','standard','wing petals','keel petals']):
    add(s,'blue_purple','papilionaceous',src,'Flowers',path,'purple corolla with standard, wings and keel')
for s,line,term,c,t in [('Lonchocarpus patens',5641,'rose-colour','red_pink','papilionaceous'),('Rondeletia impressa',1900,'cylindrical','yellow_orange','tubular'),('Rondeletia hirsuta',1926,'funnel-shaped','yellow_orange','funnel_trumpet'),('Rondeletia clarendonensis',1973,'funnel-shaped','white','funnel_trumpet'),('Rondeletia ligulata',2018,'crimson','red_pink|yellow_orange','funnel_trumpet'),('Rondeletia hirta',2050,'funnel-shaped','yellow_orange','funnel_trumpet')]:
 v='04' if line>5000 else '07'
 ident='floraofjamaicaco'+v+'fawc'+('uoft' if v=='07' else '')
 path='04.txt' if v=='04' else '07.u.txt'
 raw=open(path).readlines()
 seg=' '.join(''.join(raw[line-3:line+7]).split()).replace('- ','-')
 assert term in seg and (('standard' in seg and 'wings' in seg and 'keel' in seg) if v=='04' else ('funnel-shaped' if t=='funnel_trumpet' else 'cylindrical') in seg),seg
 add(s,c,t,'https://archive.org/details/'+ident,'Flora of Jamaica vol '+v+' OCR line '+str(line),path,term)
a=pd.DataFrame(rows,columns='island species id colour form ledger_symmetry fields_added evidence URL locator sha256'.split())
assert not a.duplicated(['island','id']).any()
print(a.groupby(['island','form']).size(),len(a),a.id.nunique(),a.fields_added.sum())
print(nh[nh.taxon.isin(a.species)][['taxon','flower shape']])
a.to_csv('evidence.csv',index=False)
