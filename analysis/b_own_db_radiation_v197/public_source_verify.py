"""Reacquire exact public sources and independently verify eligible counts."""
import io,hashlib,requests,pandas as pd,numpy as np,tarfile,re
def get(u,sha=None):
    r=requests.get(u,timeout=(15,90),headers={'User-Agent':'IslandB research verification'});r.raise_for_status();b=r.content
    if sha:assert hashlib.sha256(b).hexdigest()==sha
    return b
def name(x):
    v=str(x).replace('_',' ').strip()
    return v if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',v) and v.split()[1] not in ['sp','spp','cf','aff','indet','unknown'] else None
b=get('https://ndownloader.figshare.com/files/28041726','38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a')
d=pd.read_csv(io.BytesIO(b),encoding='latin1');assert len(d)==1528
a=np.array([x['auto.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')]);o=np.array([x['open.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0);assert ok.sum()==1504
d['species']=d['genus.species'].map(name);x=d[ok&d.alien.eq('native')].dropna(subset=['species','study']);assert len(x)==1437 and x.species.nunique()==1101
b=get('https://codeload.github.com/idiv-biodiversity/pollen-limitation-data-descriptor/tar.gz/abbe193770981b2c61713e75a0f01e004bdded8e')
with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
    x=[t.extractfile(f).read() for f in t.getmembers() if f.isfile() and f.name.rsplit('/',1)[-1]=='GloPL.csv']
    b=next(b for b in x if hashlib.sha256(b).hexdigest()=='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de')
d=pd.read_csv(io.BytesIO(b),encoding='latin1',low_memory=False);assert len(d)==2969
a=np.array([v['Natural_X_'+v['PL_Effect_Size_Type1']] for v in d.to_dict('records')],dtype=float);o=np.array([v['Sup_X_'+v['PL_Effect_Size_Type1']] for v in d.to_dict('records')],dtype=float)
ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0)&d['PL_Effect_Size_Type2'].eq('Sup').to_numpy()
d['species']=d.Species_accepted_names.map(name);x=d[ok].dropna(subset=['species']);assert len(x)==1994 and x.species.nunique()==658
print('PASS exact source hashes and eligibility counts; no owner joins attempted')
