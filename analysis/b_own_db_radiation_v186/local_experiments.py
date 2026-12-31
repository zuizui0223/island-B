"""Exact polygon + native species join; experiments and network independent source/year.
No assignment of non-island populations or inference of autonomous selfing from bagged hand crosses.
"""
import pathlib,argparse,json,hashlib
import pandas as pd,numpy as np,geopandas as gp
def run(p,o):
    n=pd.read_csv(p/'v185_portfolios.csv.gz',low_memory=False)
    n=n[n.scope.eq('visitation')].copy()
    # Average observed network portfolios within plant/island (not independent plant-study replication).
    cols=['degree','background_FD','focal_FD','same_guild_backup','worst_guild_retention','half_identity_guild_retention','excess_same_guild_backup','excess_worst_guild_retention','bg_visitors','bg_plants','focal_classified','area','outer_gap','nearest_island','abs_lat','relief','fragment','climate_heterogeneity']
    z=n.groupby(['island_id','species','genus','block'])[cols].mean().reset_index()
    z['network_count']=n.groupby(['island_id','species']).study.nunique().reindex(pd.MultiIndex.from_frame(z[['island_id','species']])).to_numpy()
    geo=gp.read_file(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')[['island_id','geometry']].to_crs(4326)
    assert geo.island_id.is_unique
    geo=geo[geo.island_id.isin(z.island_id)]
    def assign(d,lat,lon):
        d=d.copy();d['species']=d.species.str.replace('_',' ',regex=False).str.strip()
        d[lat]=pd.to_numeric(d[lat],errors='coerce');d[lon]=pd.to_numeric(d[lon],errors='coerce')
        d=d[d[lat].between(-90,90)&d[lon].between(-180,180)&d.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].copy()
        points=gp.GeoDataFrame(d,geometry=gp.points_from_xy(d[lon],d[lat]),crs=4326)
        a=gp.sjoin(points,geo,how='inner',predicate='within')
        a=a[~a.index.duplicated(keep=False)].drop(columns=['geometry','index_right'])
        return pd.DataFrame(a)
    out=[];s={}
    for source in ['GloPL','Rodger']:
        f=p/'v176_sources/v163'/('GloPL.csv' if source=='GloPL' else 'S3_pc_publish.csv')
        d=pd.read_csv(f,encoding='latin1',low_memory=False)
        if source=='GloPL':
            d=d.rename(columns={'Species_accepted_names':'species'})
            d['study']=d.Author.astype(str)+'|'+d.Year.astype(str)
            d=assign(d,'Latitude','Longitude')
            arms=[('open_vs_hand_open','Natural_X_FS','Sup_X_FS'),('open_vs_hand_bagged','Natural_X_FS','Bagout_X_FS')]
        else:
            d=d.rename(columns={'genus.species':'species'})
            d=assign(d,'latitude','longitude')
            arms=[('autonomous_vs_open','auto.fs.x','open.fs.x')]
        s[source]={'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'on_network_islands':len(d),'on_network_species':d.species.nunique(),'arms':{}}
        for label,x,y in arms:
            a=d.copy();a[x]=pd.to_numeric(a[x],errors='coerce');a[y]=pd.to_numeric(a[y],errors='coerce')
            a=a[a[x].between(0,1)&a[y].between(0,1)].copy()
            a['difference']=a[x]-a[y];a['ratio']=(a[x]/a[y]).where(a[y]>0);a['numerator']=a[x];a['denominator']=a[y]
            m=a.merge(z,on=['island_id','species'],how='inner',validate='many_to_one')
            # Keep study-level medians before plant/island medians; no duplication by network.
            b=m.groupby(['island_id','species','study'])[['difference','ratio','numerator','denominator']].median().groupby(['island_id','species']).median().reset_index().merge(z,on=['island_id','species'],validate='one_to_one')
            b['source']=source;b['endpoint']=label;out.append(b)
            s[source]['arms'][label]={'valid_local_experiment_rows':len(a),'matched_rows':len(m),'study_count':m.study.nunique(),'plant_islands':len(b),'plants':b.species.nunique(),'islands':b.island_id.nunique(),'blocks':b.block.nunique(),'median_difference':float(b.difference.median()) if len(b) else None,'median_numerator':float(b.numerator.median()) if len(b) else None,'median_denominator':float(b.denominator.median()) if len(b) else None}
    a=pd.concat(out,ignore_index=True);a.to_csv(p/'v186_local_experiments.csv.gz',index=False)
    (o/'local_support.json').write_text(json.dumps(s,indent=2))
    print(json.dumps(s,indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();run(v.private,v.out)
