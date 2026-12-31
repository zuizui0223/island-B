"""Disentangle regional pair climate disparity and occupied-island climatic opportunity."""
import argparse,json,pathlib,zipfile
from types import SimpleNamespace
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
from restore_pairs import labels,load_centroids,convert,union_centroids
def main(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        el=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',low_memory=False)
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    _,k,_=labels(p/'chapter1_status_flora.csv.gz',eligible)
    a=SimpleNamespace(key=p/'key.pem',sealed_zip=p/'v157_centroid_sealed.zip',recovery_zip=p/'v157_centroid_recovery.zip')
    panels,_,_=load_centroids(a,k);c0,m0=panels[500];c1,m1=panels[1000];c0=c0[c0.n_cells.ge(3)];c1=convert(c1[c1.n_cells.ge(3)],m1,m0)
    cent=union_centroids(c0,c1);env=m0['env']
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    ras=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str});ras=ras[ras.climate_polygon_fraction.ge(.6)].copy()
    fields=['bio1_mean','bio4_mean','bio12_mean','bio15_mean'];gfields=['island_'+x for x in env];rfields=['residual_'+x for x in env]
    for e,b,g in zip(env,fields,gfields):ras[g]=(ras[b]-m0['mean'][e])/m0['sd'][e]
    d=cent.merge(ras[['island_id']+gfields],on='island_id',validate='many_to_one').dropna(subset=gfields)
    for e,g,r in zip(env,gfields,rfields):d[r]=d[e]-d[g]
    # All three endpoints use exactly the same species-island actual centroids.
    pairs=pd.read_csv(p/'v175_pairs.csv.gz');cols=env+gfields+rfields
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    for name in ['availability_actual','availability_island_mean','availability_residual']:pairs[name]=np.nan
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        z=d.assign(region=d.island_id.map(rm)).groupby(['region','species'])[cols].mean()
        for i,r in pairs[pairs.protocol.eq('range'+str(dist))].iterrows():
            a,b=r.pair_key.split('|');u=(r.region,a);v=(r.region,b)
            if u not in z.index or v not in z.index:continue
            dif=(z.loc[u]-z.loc[v]).to_numpy(float)**2
            for j,name in enumerate(['availability_actual','availability_island_mean','availability_residual']):pairs.loc[i,name]=dif[j*4:(j+1)*4].mean()
    # Merge only new columns onto current FD-enriched carrier (if it finished during computation).
    current=pd.read_csv(p/'v175_pairs.csv.gz');assert current[['protocol','region','pair_key']].equals(pairs[['protocol','region','pair_key']])
    for name in ['availability_actual','availability_island_mean','availability_residual']:current[name]=pairs[name]
    current.to_csv(p/'v175_pairs.csv.gz',index=False)
    receipt=json.loads((p/'v175_receipt.json').read_text());receipt['availability_scope']='Exact own species-island climate centroids, island polygon climate coverage >=60%; subtract occupied-island mean (same measurement-island subset), then average across islands/species. Residual disparity not fundamental niche.'
    for prot,q in current.groupby('protocol'):
        for name in ['availability_actual','availability_island_mean','availability_residual']:
            z=q[q[name].notna()];receipt['panels'][prot]['axes'][name]={'rows':len(z),'disjoint':int(z.disjoint.sum()),'regions':z.region.nunique(),'unique_pairs':z.pair_key.nunique()}
    (p/'v175_receipt.json').write_text(json.dumps(receipt,indent=2));print('availability',current.availability_actual.count(),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
