"""Unique regional species/positive pairs; no averaging duplicated island contexts."""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v168'),str(ROOT/'b_own_db_radiation_v166')]
import context as c
from breeding_sources import rodger,context as rank_context
from original_sources import PIN
from fast_global import context_fast
K=['island_id','genus']
COL=['plant_genus','plant_key','visitor_key','guild','study','provider']
def rank_sources(p):
    with zipfile.ZipFile(p/'v168-breeding-source.zip') as z:x=z.read('s3_ncomms13313-s2.xlsx')
    assert hashlib.sha256(x).hexdigest()==PIN
    d=pd.read_excel(io.BytesIO(x),sheet_name='Razanajatovo_etal_data');d['species']=d.Species.str.replace('_',' ',regex=False).str.strip();assert d.species.nunique()==1752
    fs=[]
    for col,tag in [('Autofertility_index_FS','FS'),('Autofertility_index_SFL','SFL')]:
        d[col]=pd.to_numeric(d[col],errors='coerce');z=d.dropna(subset=[col,'Data_source','species']);assert z[col].between(0,1).all()
        q=z.groupby(['species','Data_source'],as_index=False)[col].median().groupby('species',as_index=False)[col].median().rename(columns={col:'af_'+tag})
        q['r_'+tag]=q['af_'+tag].rank(method='average',pct=True);fs.append(q)
    rd,_=rodger(p);rd['r_rodger']=rd[c.AUTO].rank(method='average',pct=True)
    a=fs[0].merge(fs[1],on='species',how='outer',validate='one_to_one');a['r_AF_combined']=a[['r_FS','r_SFL']].mean(axis=1)
    q=a.merge(rd,on='species',how='outer',validate='one_to_one');q['assurance_rank_all']=q[['r_AF_combined','r_rodger']].mean(axis=1)
    q['AF_supplied']=q.r_AF_combined.notna().astype(float);q['both_supplied']=(q.r_AF_combined.notna()&q.r_rodger.notna()).astype(float);q['SFL_supplied']=q.r_SFL.notna().astype(float)
    return q
def focal_assurance(n,keys,q):
    z=n.merge(q[['species','assurance_rank_all','AF_supplied','both_supplied','SFL_supplied']],on='species',validate='many_to_one')
    h=z.groupby(K).agg(assurance_rank_all=('assurance_rank_all','mean'),rank_n=('species','size'),rank_all_AF_supplied=('AF_supplied','mean'),rank_all_both_supplied=('both_supplied','mean'),rank_all_SFL_supplied=('SFL_supplied','mean')).reset_index()
    h=h[h.rank_n.ge(2)];h['rank_all_log_species']=np.log1p(h.pop('rank_n'))
    return keys.merge(h,on=K,validate='one_to_one')
def focal_fd(raw,keys,project,native):
    # Within the focal genus: at least 2 observed plant species, 10 links,
    # 5 classified partner species, >=50% classified links. No zero imputation.
    if project:
        raw=native[['island_id','plant_key','genus']].rename(columns={'genus':'plant_genus'}).merge(raw,on=['plant_genus','plant_key'],validate='many_to_many')
    e=c.guild_union(raw,True)
    rows=[]
    claims=raw.groupby(['island_id','plant_genus']).study.nunique()
    for (i,g),z in e.groupby(['island_id','plant_genus']):
        known=z[z.guild.notna()];v=known[['visitor_key','guild']].drop_duplicates();n=len(z);np0=z.plant_key.nunique()
        if n<10 or np0<2 or len(v)<5 or len(known)<.5*n:continue
        cat=v.guild.value_counts().to_numpy();nv=len(v)
        rows.append((i,g,1-(cat*(cat-1)).sum()/(nv*(nv-1)),np.log1p(n),np.log1p(np0),len(known)/n,np.log1p(claims.loc[(i,g)]),np.log1p(z.visitor_key.nunique())))
    return keys.merge(pd.DataFrame(rows,columns=K+[c.FD]+c.FD_E),on=K,validate='one_to_one')
def terrain(geo,ras,dist):
    d=geo.merge(ras,on='island_id',how='left',validate='one_to_one');rec=[]
    for i,z in d.groupby('region'):
        row={'island_id':f'{dist}:{i}'}
        for f in ['frag250','frag500','frag250_4']:
            ok=z[f].notna()&z.dem_area_km2.notna()&z.dem_area_km2.gt(0)
            row[f+'_regional']=float(np.average(z.loc[ok,f],weights=z.loc[ok,'dem_area_km2'])) if z.loc[ok,'dem_area_km2'].sum()/z.area_km2.sum()>=.6 else np.nan
        rec.append(row)
    return pd.DataFrame(rec)
def main(p):
    out=p/'v173_context';out.mkdir(exist_ok=True)
    native=c.a.net.read(p/'v161_carrier/native.csv.gz');native=native[['island_id','species','genus','plant_key']].drop_duplicates();assert not native.duplicated(['island_id','species']).any()
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    ras=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str},usecols=['island_id','dem_area_km2','frag250','frag500','frag250_4'])
    tree_rows=pd.read_csv(p/'v172_ranges/recon.csv.gz',usecols=K+['protocol','within_fragment','n_islands']);tree_rows=tree_rows[tree_rows.protocol.isin(['range250','range500'])]
    rank=rank_sources(p)
    s=p/'v161_sources';pool=pd.concat([c.a.net.read(s/f)[COL] for f in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True).drop_duplicates()
    loc=pd.concat([c.a.net.older(p,k)[['island_id']+COL] for k in ['flower','eu','wol']]+[c.a.net.read(s/'noori_local.csv.gz')[['island_id']+COL]],ignore_index=True)
    # Reuse the original v166 source union, including recovered local network studies.
    gpkg=str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    gm=pd.concat([loc[['visitor_key','guild']],pool[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['','unresolved'])];gm=gm[~gm.visitor_key.duplicated(keep=False)];registry=dict(zip(gm.visitor_key,gm.guild))
    c.receipt(p/'v164_sources');c.receipt(p/'v165_sources')
    old,glob,_=c.previous_emln(p,registry);nw,_=c.additional_network(p/'v164_sources',gpkg,registry);ee,_=c.emln(p/'v164_sources',gpkg,registry);further,au=c.networks(p,gpkg,registry)
    loc=pd.concat([loc,old[['island_id']+COL],nw[['island_id']+COL],ee[['island_id']+COL],further[['island_id']+COL]],ignore_index=True).drop_duplicates()
    direct=c.a.net.native_context(loc,native)
    fullpool=pd.concat([pool,glob[COL],loc[COL]],ignore_index=True).drop_duplicates()
    print('network source rows',len(pool),len(fullpool),'local native',len(direct),flush=True)
    la,aa,_=c.a.auto_data(p,native)
    src,new,_=c.assay(p/'v164_sources',gpkg)
    match=new.merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    na,aliasa,aliasp,bounded,au_assay=c.local_assays(p,native,gpkg)
    localauto=pd.concat([la,match,na,aliasa],ignore_index=True)[['island_id','species','genus','study',c.AUTO]].drop_duplicates()
    print('assay source',len(rank),'local quantitative rows',len(localauto),flush=True)
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    receipt={'source':{'rank_species':len(rank),'global_core_positive_claims':len(pool),'global_expanded_positive_claims':len(fullpool),'local_native_claims':len(direct),'local_auto_claims':len(localauto),'local_additional_network_audit':au,'local_assay_audit':au_assay},'thresholds':{}}
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        keys=tree_rows[tree_rows.protocol.eq('range250' if dist==250 else 'range500')][K].drop_duplicates().reset_index(drop=True);region=set(keys.island_id)
        n=native.assign(island_id=native.island_id.map(rm));n=n[n.island_id.isin(region)].drop_duplicates()
        # Distinct species in region, exact plant IDs and genera.
        assert not n.duplicated(['island_id','species']).any()
        fdloc=direct.assign(island_id=direct.island_id.map(rm));fdloc=fdloc[fdloc.island_id.isin(region)].drop_duplicates()
        aut=localauto.assign(island_id=localauto.island_id.map(rm));aut=aut[aut.island_id.isin(region)]
        z={}
        z['rank_nonfocal'],_=rank_context(n,keys,rank,'assurance_rank_all','rank_all',['AF_supplied','both_supplied','SFL_supplied'])
        z['FS_nonfocal'],_=rank_context(n,keys,rank.dropna(subset=['af_FS']),'af_FS','af_FS')
        z['rank_focal']=focal_assurance(n,keys,rank)
        z['local_auto']=c.amounts(aut,keys,c.AUTO,'auto')
        z['FD_global'],_=context_fast(fullpool,n,keys)
        z['FD_core'],_=context_fast(pool,n,keys)
        z['FD_local'],_=c.fd_context(fdloc,keys,n,False)
        z['FD_focal']=focal_fd(fullpool,keys,True,n)
        z['FD_local_focal']=focal_fd(fdloc,keys,False,n)
        t=terrain(geo,ras,dist)
        chk=tree_rows.merge(t,on='island_id');chk=chk.dropna(subset=['within_fragment','frag250_regional']);assert np.allclose(chk.within_fragment,chk.frag250_regional)
        t.to_csv(out/f'terrain_{dist}.csv.gz',index=False)
        rec={'regions':len(region),'regional_native_species_rows':len(n),'regional_local_distinct_pairs':int(fdloc[['island_id','plant_key','visitor_key']].drop_duplicates().shape[0]),'contexts':{}}
        for name,q in z.items():
            q.to_csv(out/f'{name}_{dist}.csv.gz',index=False);rec['contexts'][name]={'rows':len(q),'regions':int(q.island_id.nunique()),'genera':int(q.genus.nunique())}
        receipt['thresholds'][str(dist)]=rec;print(dist,rec,flush=True);(out/'receipt.json').write_text(json.dumps(receipt,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);a=p.parse_args();main(a.private)
