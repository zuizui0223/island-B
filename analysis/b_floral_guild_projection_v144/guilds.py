"""Pinned GloBI v0.9: documented plant visitor portfolios, not pollination effectiveness."""
from collections import Counter
import hashlib
import pandas as pd
import numpy as np
PIN='095e57398420d1e0746e61233c796beedcfb8e03bd0c6a732aa17ae62043bd17'
RO={'http://purl.obolibrary.org/obo/RO_0002455':('source','target','pollination'),'http://purl.obolibrary.org/obo/RO_0002456':('target','source','pollination'),'http://purl.obolibrary.org/obo/RO_0002622':('source','target','visit'),'http://purl.obolibrary.org/obo/RO_0002623':('target','source','visit')}
BEE={'Andrenidae','Apidae','Colletidae','Halictidae','Megachilidae','Melittidae','Stenotritidae'}
CH=['bombus','nonbombus','lepidoptera','diptera','birds']
RAW=[p+'Taxon'+f+'Name' for p in ['source','target'] for f in ['Genus','Species','Family','Order','Class','Kingdom']]+['interactionTypeId','referenceDoi','referenceCitation','referenceUrl','sourceDOI','sourceArchiveURI','sourceNamespace','sourceCitation']
def val(x):return ' '.join(str(x).split()) if x is not None and not pd.isna(x) else ''
def ref(r):
    doi=val(r.get('referenceDoi')).lower().removeprefix('https://doi.org/').removeprefix('http://doi.org/').removeprefix('doi:')
    return 'doi:'+doi if doi else 'citation:'+val(r['referenceCitation']).lower() if val(r['referenceCitation']) else 'url:'+val(r['referenceUrl']) if val(r['referenceUrl']) else ''
def provider(r):
    return val(r['sourceArchiveURI']) or val(r['sourceDOI']) or (val(r['sourceNamespace'])+'|'+val(r['sourceCitation']) if val(r['sourceNamespace']) and val(r['sourceCitation']) else '')
def channel(r,v):
    if val(r[v+'TaxonGenusName'])=='Bombus':return 'bombus'
    if val(r[v+'TaxonFamilyName']) in BEE:return 'nonbombus'
    o=val(r[v+'TaxonOrderName']);cl=val(r[v+'TaxonClassName'])
    return 'lepidoptera' if o=='Lepidoptera' else 'diptera' if o=='Diptera' else 'birds' if cl=='Aves' else ''
def collect(path,aliases,eligible):
    h=hashlib.sha256()
    with open(path,'rb') as fp:
        for b in iter(lambda:fp.read(1<<20),b''):h.update(b)
    assert h.hexdigest()==PIN
    rows=set();audit=Counter()
    for x in pd.read_csv(path,sep='\t',compression='gzip',usecols=RAW,dtype=str,chunksize=200000):
        audit['raw']+=len(x)
        for r in x[x.interactionTypeId.isin(RO)].to_dict('records'):
            audit['flower']+=1
            v,p,kind=RO[r['interactionTypeId']]
            if val(r[p+'TaxonKingdomName'])!='Plantae' or not val(r[v+'TaxonSpeciesName']):continue
            s=aliases.get(val(r[p+'TaxonSpeciesName']).lower())
            if s not in eligible:continue
            ch=channel(r,v);rr=ref(r);pr=provider(r)
            if ch and rr and pr:rows.add((s,ch,rr,pr,kind))
    z=pd.DataFrame(list(rows),columns=['sp','ch','ref','provider','kind'])
    assert audit['raw']==24577183
    print('GLOBI_AUDIT',dict(audit,rows=len(z),species=z.sp.nunique(),references=z.ref.nunique(),providers=z.provider.nunique()),flush=True)
    return z
def metrics(z):
    # Each distinct bibliographic reference contributes total weight one per plant.
    x=z[['sp','ch','ref']].drop_duplicates()
    if x.empty:return pd.DataFrame(columns=['bombus_share','nonbombus_share','breadth','nrefs'])
    x['w']=1/x.groupby(['sp','ref']).ch.transform('size')
    q=x.groupby(['sp','ch']).w.sum().unstack(fill_value=0).reindex(columns=CH,fill_value=0)
    n=x.groupby('sp').ref.nunique();q=q.div(q.sum(axis=1),axis=0)
    return pd.DataFrame({'bombus_share':q.bombus,'nonbombus_share':q.nonbombus,'breadth':1/(q*q).sum(axis=1),'nrefs':n}).loc[n.ge(3)]
def panels(z):
    # Drop all duplicated reference identities spanning providers; then largest provider sensitivity.
    n=z.groupby('ref').provider.nunique();u=z[z.ref.isin(n[n.eq(1)].index)]
    if u.empty:return {}
    top=u[['sp','ch','ref','provider']].drop_duplicates().provider.value_counts().index[0]
    return {'all':metrics(u),'omit_top':metrics(u[u.provider.ne(top)]),'pollination_claims':metrics(u[u.kind.eq('pollination')])}
if __name__=='__main__':
    a=pd.DataFrame({'sp':['a']*4,'ref':['1','1','2','3'],'ch':['bombus','birds','birds','birds']})
    m=metrics(a)
    assert np.isclose(m.loc['a','bombus_share'],1/6) and m.loc['a','nrefs']==3
    print('guild reference weighting PASS')
