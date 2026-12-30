"""Exploratory focal context with one or more exact measured species; explicit coverage."""
import argparse,pathlib,json
from region_context import rank_sources,np,pd,linkage,fcluster,pdist,K
def main(p):
    q=rank_sources(p);n=pd.read_csv(p/'v161_carrier/native.csv.gz',dtype={'island_id':str});geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    r=pd.read_csv(p/'v172_ranges/recon.csv.gz',usecols=K+['protocol']);r=r[r.protocol.isin(['range250','range500'])]
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    rec={}
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        keys=r[r.protocol.eq('range250' if dist==250 else 'range500')][K].drop_duplicates();z=n.assign(island_id=n.island_id.map(rm));z=z[z.island_id.isin(keys.island_id)][K+['species']].drop_duplicates()
        tot=z.groupby(K).size().rename('total').reset_index()
        d=z.merge(q[['species','assurance_rank_all','AF_supplied','both_supplied','SFL_supplied']],on='species',validate='many_to_one')
        h=d.groupby(K).agg(assurance_rank_all=('assurance_rank_all','mean'),rank_n=('species','size'),rank_all_AF_supplied=('AF_supplied','mean'),rank_all_both_supplied=('both_supplied','mean'),rank_all_SFL_supplied=('SFL_supplied','mean')).reset_index()
        h=h.merge(tot,on=K,validate='one_to_one');h['rank_all_focal_coverage']=h.rank_n/h.pop('total');h['rank_all_log_species']=np.log1p(h.pop('rank_n'));h=keys.merge(h,on=K,validate='one_to_one')
        h.to_csv(p/'v173_context'/f'rank_focal_single_{dist}.csv.gz',index=False);rec[str(dist)]={'rows':len(h),'regions':int(h.island_id.nunique()),'genera':int(h.genus.nunique()),'mean_measured_fraction':float(h.rank_all_focal_coverage.mean())}
    (p/'v173_context/focal_single_receipt.json').write_text(json.dumps(rec,indent=2));print(rec)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);a=p.parse_args();main(a.private)
