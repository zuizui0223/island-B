"""Source receipts, exact source names and exact GSHHG containment. Owner-local only."""
import argparse,hashlib,io,json,pathlib,sys,zipfile,re,tempfile,subprocess,collections
import pandas as pd,numpy as np
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v148')]
from seal import decrypt
from globi_source import ident,guild,reference,provider
K=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
def unseal(path,key):
    with zipfile.ZipFile(path) as a:
        rec=json.loads(a.read('receipt.json'));assert rec['status']=='acquired'
        raw=a.read('source.sealed');assert hashlib.sha256(raw).hexdigest()==rec['sealed_sha256']
    z=zipfile.ZipFile(io.BytesIO(decrypt(raw,key)))
    for f in rec['files']:assert hashlib.sha256(z.read(f['name'])).hexdigest()==f['sha256']
    return z,rec
def species(s):
    n=' '.join(str(s).replace('_',' ').split())
    return n if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',n) and n.split()[1] not in ('sp','spp','indet','unknown','cf','aff') else None
def flower_guild(v,o,f,c=''):
    return guild({'vTaxonGenusName':v.split()[0],'vTaxonOrderName':str(o).title(),'vTaxonFamilyName':str(f).title(),'vTaxonClassName':str(c).title()},'v')
def make(p,v,g,study,prov,rel):
    if not p or not v:return None
    return (p.split()[0],ident('plant',p),ident('visitor',v),g,study,prov,rel)
def noori(z):
    rows=set();local=set();audit=collections.Counter()
    cols=['bee_species','bee_family','interactionTypeName','plant_species','plant_level','latitude','longitude','ref','referenceCitation','referenceDoi','referenceUrl','sourceArchiveURI','sourceDOI','sourceCitation']
    for d in pd.read_csv(z.open('GloBI_Bee_Plant_Interactions.csv'),usecols=cols,dtype=str,keep_default_na=False,encoding_errors='replace',chunksize=80000):
        audit['source_rows']+=len(d)
        d=d[d.interactionTypeName.isin(['visitsflowersof','pollinates'])&d.plant_level.eq('species_level')]
        audit['explicit_positive_species_level_rows']+=len(d)
        for x in d.to_dict('records'):
            p=species(x['plant_species']);v=species(x['bee_species'])
            if not p or not v:continue
            ref=reference(x);prov=x.get('sourceArchiveURI') or x.get('sourceDOI') or x.get('sourceCitation') or x.get('ref')
            if not ref or not prov:continue
            g=flower_guild(v,'Hymenoptera',x['bee_family'])
            # Same underlying GloBI source family; DOI/citation retained, no independent source count inference.
            rec=make(p,v,g,ident('reference',ref),ident('provider',prov),'flower')
            rows.add(rec)
            try:lat,lon=float(x['latitude']),float(x['longitude'])
            except ValueError:continue
            if -90<=lat<=90 and -180<=lon<=180 and (lat!=0 or lon!=0):local.add((lat,lon,*rec))
    return pd.DataFrame(sorted(local),columns=['latitude','longitude']+K),pd.DataFrame(sorted(rows),columns=K),dict(audit)
def fontaine(z):
    d=pd.read_csv(z.open('network interaction data.txt'),sep='\t',encoding='latin1',dtype=str,keep_default_na=False);rows=[]
    for x in d[d.identification_tot.eq('ok')].itertuples(index=False):
        p=species(x.plantgenus+' '+x.plantspecies);v=species(x.pollinatorgenus+' '+x.pollinatorspecies)
        if not p or not v:continue
        g=flower_guild(v,x.pollinatororder,x.pollinatorfamily,'Aves' if x.pollinatororder in ('Apodiformes','Passeriformes') else '')
        rec=make(p,v,g,ident('study','Fontaine|'+x.id_network_aggreg),ident('provider','Fontaine2022'),'flower')
        rows.append((*rec,x.id_network,x.id_network_aggreg))
    q=pd.DataFrame(rows,columns=K+['network_id','aggreg_id']).drop_duplicates()
    return q,{'source_rows':len(d),'source_networks':d.id_network.nunique(),'source_aggregates':d.id_network_aggreg.nunique(),'identified_both':int(d.identification_tot.eq('ok').sum()),'strict_species_rows':len(q)}
def points(d,gpkg):
    if d.empty:return d.assign(island_id=pd.Series(dtype=str)).drop(columns=['latitude','longitude'])
    c=d[['latitude','longitude']].drop_duplicates().reset_index(drop=True);c['location_key']=c.index
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'points.csv';m=pathlib.Path(tmp)/'matched.csv';c.to_csv(p,index=False)
        subprocess.run(['/usr/bin/python3',str(ROOT/'b_own_db_radiation_v155'/'fast_points.py'),'--gpkg',gpkg,'--source',str(p),'--output',str(m)],check=True)
        c=c.merge(pd.read_csv(m,dtype={'island_id':str}),on='location_key',validate='one_to_one').drop(columns='location_key')
    return d.merge(c,on=['latitude','longitude'],validate='many_to_one').drop(columns=['latitude','longitude'])
def measured_traits(z):
    import rdata
    data=rdata.read_rda(io.BytesIO(z.read('data/pollimetry_dataset.rdata')))['pollimetry_dataset']
    data=data[['Species','Spec.wgt','IT','BL']].copy();data['species']=data.Species.map(species)
    for k in ['Spec.wgt','IT','BL']:data[k]=pd.to_numeric(data[k],errors='coerce').where(lambda x:x>0)
    d=data.dropna(subset=['species']).groupby('species')[['Spec.wgt','IT','BL']].median()
    # Numerical measured values only; no allometric model estimates.
    d.columns=['mass','itd','body_length'];d['visitor_key']=[ident('visitor',x) for x in d.index]
    tongue=rdata.read_rda(io.BytesIO(z.read('data/tongue_dataset.rdata')))['tongue_dataset']
    tongue['species']=[species(str(g)+' '+str(s)) for g,s in zip(tongue.genus,tongue.species)]
    tongue['tongue']=pd.to_numeric(tongue.mean_tongue_length_mm,errors='coerce').where(lambda x:x>0)
    tt=tongue.dropna(subset=['species']).groupby('species').tongue.median()
    d=d.join(tt,how='outer');d['visitor_key']=[ident('visitor',x) for x in d.index]
    return d[['visitor_key','mass','itd','body_length','tongue']].reset_index(drop=True)
def global_globi(path,key):
    with zipfile.ZipFile(path) as z:
        rec=json.loads(z.read('receipt.json'));raw=z.read('species_claims.sealed')
        assert rec['complete_scan'] and rec['source_rows']['raw_rows']==24577183 and hashlib.sha256(raw).hexdigest()==rec['sealed_sha256']
    with zipfile.ZipFile(io.BytesIO(decrypt(raw,key))) as z:d=pd.read_csv(z.open('species_claims.csv'),keep_default_na=False)
    assert len(d)==rec['distinct_cited_claims']
    d['relation']='flower'
    return d[K].drop_duplicates(),rec
def main(a):
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),None)
    dest=pathlib.Path(a.out);dest.mkdir(parents=True,exist_ok=True);rr={}
    z,rec=unseal(a.noori,key);n,ng,au=noori(z);n0=points(n,a.gpkg)
    rr['noori']={'receipt':rec,'counts':au,'global_positive_claims':len(ng),'located_positive_claims':len(n),'island_claims':len(n0),'islands':int(n0.island_id.nunique())}
    n0.to_csv(dest/'noori_local.csv.gz',index=False);ng.to_csv(dest/'noori_global.csv.gz',index=False)
    print('noori',rr['noori']['counts'],len(n0),n0.island_id.nunique(),flush=True)
    z,rec=unseal(a.fontaine,key);d,au=fontaine(z);d.to_csv(dest/'fontaine_positive.csv.gz',index=False)
    rr['fontaine']={'receipt':rec,'counts':au,'site_coordinates_in_original_table':False}
    z,rec=unseal(a.pollimetry,key);d=measured_traits(z);d.to_csv(dest/'visitor_traits.csv.gz',index=False)
    rr['pollimetry']={'receipt':rec,'trait_species_counts':{k:int(d[k].notna().sum()) for k in ['mass','itd','body_length','tongue']},'joint_mass_itd':int(d[['mass','itd']].notna().all(axis=1).sum())}
    print('traits',rr['pollimetry']['trait_species_counts'],flush=True)
    d,rec=global_globi(a.globi_global,key);d.to_csv(dest/'globi_global.csv.gz',index=False);rr['globi_global']={'receipt':rec,'claim_rows':len(d)}
    (dest/'parse_receipt.json').write_text(json.dumps(rr,indent=2,default=lambda x:x.item()))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['key','gpkg','noori','fontaine','pollimetry','globi-global','out']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
