"""GloBI-only nonfocal regional potential visitor-guild FD; no geographical transfer claim."""
import argparse,hashlib,io,json,pathlib,zipfile
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
from cryptography.hazmat.primitives import serialization
from restore_pairs import labels,ident,decrypt
def main(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        el=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',low_memory=False)
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,_,_=labels(p/'chapter1_status_flora.csv.gz',eligible);n=s[s.origin_status.eq('native')][['island_id','species','genus']]
    a=n[['species','genus']].drop_duplicates().copy();a['plant_key']=a.species.map(lambda x:ident('plant',x))
    with zipfile.ZipFile(p/'v158_species_links.zip') as z:
        rec=json.loads(z.read('receipt.json'));e=z.read('species_claims.sealed')
        assert hashlib.sha256(e).hexdigest()==rec['sealed_sha256'] and rec['complete_scan'] and rec['source_rows']['raw_rows']==24577183
    key=serialization.load_pem_private_key((p/'key.pem').read_bytes(),None)
    with zipfile.ZipFile(io.BytesIO(decrypt(e,key))) as z:d=pd.read_csv(z.open('species_claims.csv'),keep_default_na=False)
    assert len(d)==rec['distinct_cited_claims']
    d=d.merge(a,on='plant_key',validate='many_to_one');d=d[d.plant_genus.eq(d.genus)]
    v=d[d.guild.ne('unresolved')].groupby('visitor_key').guild.agg(lambda x:x.iloc[0] if x.nunique()==1 else 'unresolved')
    d['guild']=d.visitor_key.map(v).fillna('unresolved')
    d=d[['species','genus','visitor_key','guild','study']].drop_duplicates()
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    pairs=pd.read_csv(p/'v175_pairs.csv.gz');res=[]
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
        rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        r=n.assign(region=n.island_id.map(rm))[['region','species','genus']].drop_duplicates()
        r=r[r.region.isin(pairs.region)].merge(d,on=['species','genus'],validate='many_to_many')
        keys=pairs[pairs.protocol.eq('range'+str(dist))][['region','genus']].drop_duplicates()
        for ri,z in r.groupby('region'):
            for g in keys.loc[keys.region.eq(ri),'genus']:
                q=z[z.genus.ne(g)];links=q[['species','visitor_key','guild']].drop_duplicates()
                cl=links[links.guild.ne('unresolved')];vv=cl[['visitor_key','guild']].drop_duplicates()
                if len(links)<10 or links.species.nunique()<2 or len(vv)<5 or len(cl)<.5*len(links):continue
                cat=vv.guild.value_counts().to_numpy();nv=len(vv);fd=1-(cat*(cat-1)).sum()/(nv*(nv-1))
                res.append(dict(region=ri,genus=g,FD=fd,FD_links=np.log1p(len(links)),FD_plants=np.log1p(links.species.nunique()),FD_classified=len(cl)/len(links),FD_studies=np.log1p(q.study.nunique())))
    ctx=pd.DataFrame(res);pairs=pairs.drop(columns=[x for x in ctx.columns if x not in ['region','genus'] and x in pairs]).merge(ctx,on=['region','genus'],how='left',validate='many_to_one')
    pairs.to_csv(p/'v175_pairs.csv.gz',index=False)
    receipt=json.loads((p/'v175_receipt.json').read_text())
    receipt['FD_scope']='GloBI-only globally reported positive visitor links projected onto regional native flora, exclude focal genus, conflicting guild unresolved; no claim of local realization or pollination effectiveness.'
    for prot,z in pairs.groupby('protocol'):
        receipt['panels'][prot]['FD_rows']=int(z.FD.count());receipt['panels'][prot]['FD_disjoint']=int(z.loc[z.FD.notna(),'disjoint'].sum())
    (p/'v175_receipt.json').write_text(json.dumps(receipt,indent=2));print('FD covered',pairs.FD.count(),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
