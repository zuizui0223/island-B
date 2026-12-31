"""Nonfocal island-wide observed visitor pool; need not observe >=2 visitors per plant.
All outcomes and own-DB native roster are fixed from v188. No inferred absences.
"""
import argparse,pathlib,json,gzip,sys
import numpy as np,pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v188'),str(HERE.parent/'b_own_db_radiation_v187')]
from expand import native,ident,registry,source,portfolio,context,K
from fit import fit,GEO

def load_network(p,n,refresh=False):
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    def load(f):
        d=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return d[d.plant_genus.eq(d.genus)]
    g=load(p/'recovered_176/v176_network/global.csv.gz')
    l=load(p/'recovered_183/v183_network/local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
    extra,sr=source(p,n,l)
    l=pd.concat([l,extra[l.columns]],ignore_index=True)
    if refresh:
        q=load(p/'v189_source/new_local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
        cols=['island_id','plant_key','visitor_key']
        m=q.merge(l[cols].drop_duplicates(),on=cols,how='left',indicator=True)
        new=m[m._merge.eq('left_only')].drop(columns='_merge')
        sr={'v188':sr,'new_release_native_pairs':len(q[cols].drop_duplicates()),'new_release_additional_native_pairs':len(new[cols].drop_duplicates()),'new_release_islands_with_new_native_pairs':new.island_id.nunique(),'new_release_islands_not_previously_matched':len(set(new.island_id)-set(l.island_id))}
        l=pd.concat([l,new[l.columns]],ignore_index=True)
    reg=registry(g,l)
    return l,reg,sr

def pool_context(n,l,reg):
    """Distinct visitor identity set of all other genera, with optional
    equal-genus weighting of observed within-genus guild composition.
    Each unique identity gets one taxonomic vote in pooled Simpson FD.
    Counts are finite samples of observed partners, not observed absences.
    """
    l=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved'))
    keys=['visitor_key','guild'];res=[]
    for i,z in l.groupby('island_id',sort=False):
        nz=n[n.island_id.eq(i)]
        full=z[keys+['genus']].drop_duplicates()
        v=full[keys].drop_duplicates()
        freq=full.groupby('visitor_key').genus.nunique()
        fullc=v[v.guild.ne('unresolved')].guild.value_counts()
        if fullc.empty:continue
        cplants=z[z.guild.ne('unresolved')][['genus','species']].drop_duplicates()
        clinks=z[z.guild.ne('unresolved')][['genus','species','visitor_key']].drop_duplicates()
        studies=z[['study','genus']].drop_duplicates()
        stfreq=studies.groupby('study').genus.nunique()
        cg=full[full.guild.ne('unresolved')].groupby(['genus','guild']).size().unstack(fill_value=0)
        # Each genus distribution sums to one independent of its number of links.
        gg=cg.div(cg.sum(axis=1),axis=0);gs=gg.sum()
        # Precompute exclusive visitor and study sets by genus. For focal
        # genera with no recorded edges the whole observed pool is unchanged.
        ex=full[full.visitor_key.map(freq).eq(1)]
        exc_total=ex.groupby('genus').size()
        exc_cat=ex[ex.guild.ne('unresolved')].groupby(['genus','guild']).size().unstack(fill_value=0)
        exc_study=studies[studies.study.map(stfreq).eq(1)].groupby('genus').size()
        pc=cplants.groupby('genus').size();lc=clinks.groupby('genus').size()
        ix=nz.groupby('genus').size().index
        total=len(v)-exc_total.reindex(ix,fill_value=0).to_numpy()
        cat=fullc.to_numpy()[None,:]-exc_cat.reindex(index=ix,columns=fullc.index,fill_value=0).to_numpy()
        k=cat.sum(axis=1);nplant=len(cplants)-pc.reindex(ix,fill_value=0).to_numpy()
        ngen=len(pc)-ix.isin(pc.index).astype(int);nlinks=len(clinks)-lc.reindex(ix,fill_value=0).to_numpy()
        other_native=len(nz)-nz.groupby('genus').size().reindex(ix).to_numpy()
        other_studies=len(stfreq)-exc_study.reindex(ix,fill_value=0).to_numpy()
        q=gs.to_numpy()[None,:]-gg.reindex(ix,fill_value=0).to_numpy()
        good=(k>=2)&(total>0)&(other_native>0)&(ngen>0)
        den=np.maximum(k*(k-1),1)
        zres=pd.DataFrame(dict(island_id=i,genus=ix,visitors=k,total_visitors=total,plants=nplant,genera=ngen,links=nlinks,studies=other_studies,native_other=other_native,
                           pool_simp=(cat*(cat-1)).sum(axis=1)/den,pool_equal_simp=((q/np.maximum(ngen,1)[:,None])**2).sum(axis=1),pool_dominance=cat.max(axis=1)/np.maximum(k,1),
                           pool_classified=k/np.maximum(total,1),pool_coverage=nplant/np.maximum(other_native,1),
                           pool_log_visitors=np.log1p(k),pool_log_links=np.log1p(nlinks),pool_log_genera=np.log1p(ngen),pool_log_studies=np.log1p(other_studies)))
        res.append(zres[good])
    return pd.concat(res,ignore_index=True)

def run(p,o,refresh=False):
    n=native(p);l,reg,sr=load_network(p,n,refresh)
    ctx=pool_context(n,l,reg)
    print('observed native islands',l.island_id.nunique(),'pools',len(ctx),'islands',ctx.island_id.nunique(),flush=True)
    d=pd.read_csv(p/'v188_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    if refresh:
        newp=portfolio(l,reg);newc=context(n,newp,10,5)
        d=d.drop(columns=[c for c in d if c.startswith('local_')]).merge(newc,on=K,how='left',validate='many_to_one')
        d['local_concentration']=1-d.local_retention
    # v188 stored the 3/2 context. For strict shared source comparisons,
    # require original 10 other multi-partner plant profiles / 5 genera.
    d['strict_local']=d.local_nprofiles.ge(np.log1p(10)-1e-10)&d.local_ngenera.ge(np.log1p(5)-1e-10)
    d=d.merge(ctx,on=K,how='left',validate='many_to_one')
    d.to_csv(p/'v189_macro.csv.gz',index=False)
    receipt={'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_rows':len(n),'native_local_islands':l.island_id.nunique(),'native_positive_pairs':len(l[['island_id','plant_key','visitor_key']].drop_duplicates()),'source':sr,'refresh':refresh,'thresholds':{}}
    models={};mom={}
    def add(key,w,y,terms,inter=None,focus=None):
        r,m=fit(w,y,terms,inter,focus or [])
        models[key]=r
        if m is not None:mom[key]=m
    for label,np_,ng,nv,nl in [('strict',10,5,10,20),('moderate',5,3,8,10)]:
        # Thresholds on observed classified pool and coverage, not response.
        w=d[d.plants.ge(np_)&d.genera.ge(ng)&d.visitors.ge(nv)&d.links.ge(nl)&d.pool_classified.ge(.5)]
        receipt['thresholds'][label]={'context_rows':len(w[K].drop_duplicates()),'islands':w.island_id.nunique(),'panels':{}}
        for panel,z in w.groupby('panel'):
            if panel not in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:continue
            y=['endemic_log']+(['climate_log'] if panel!='full' else [])+(['floral'] if panel.endswith('augmented') else [])+(['split_density','BM','OU'] if panel=='dated' else [])
            controls=GEO+['pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            reduced=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            x='pool_simp'
            z=z.dropna(subset=controls+y+[x])
            receipt['thresholds'][label]['panels'][panel]={'rows':len(z),'islands':z.island_id.nunique(),'blocks':z.block.nunique()}
            P=f'{label}/{panel}/'
            add(P+'base',z,y,controls+[x],focus=[x,'outer_gap','nearest_island','fragment','climate_heterogeneity'])
            add(P+'reduced',z,y,reduced+[x],focus=[x,'outer_gap','nearest_island','fragment','climate_heterogeneity'])
            add(P+'size_adjusted',z,y,controls+['log_n',x],focus=[x])
            for q in ['outer_gap','nearest_island','fragment','climate_heterogeneity']:
                add(P+'interaction_'+q,z,y,controls+[x],(x,q),focus=[x,q,x+':'+q])
                add(P+'reduced_interaction_'+q,z,y,reduced+[x],(x,q),focus=[x,q,x+':'+q])
            add(P+'assurance',z,y,controls+[x,'assurance','assurance_n'],(x,'assurance'),focus=[x,'assurance',x+':assurance'])
            # Same assurance carrier across specifications; do not use missing
            # reproductive observations as low assurance.
            az=z.dropna(subset=['assurance','assurance_n'])
            add(P+'reduced_assurance',az,y,reduced+[x,'assurance','assurance_n'],(x,'assurance'),focus=[x,'assurance',x+':assurance'])
            add(P+'size_assurance',az,y,controls+['log_n',x,'assurance','assurance_n'],(x,'assurance'),focus=[x,'assurance',x+':assurance'])
            add(P+'equal_genus',z,y,controls+['pool_equal_simp'],focus=['pool_equal_simp'])
            add(P+'dominance',z,y,controls+['pool_dominance'],focus=['pool_dominance'])
            zz=z[z.strict_local].copy()
            joint=controls+['local_log_degree','local_coverage','local_classified','local_nprofiles']
            zz=zz.dropna(subset=joint+y+[x,'local_concentration'])
            add(P+'shared_pool',zz,y,joint+[x],focus=[x])
            add(P+'shared_portfolio',zz,y,joint+['local_concentration'],focus=['local_concentration'])
            add(P+'shared_joint',zz,y,joint+[x,'local_concentration'],focus=[x,'local_concentration'])
            print(label,panel,receipt['thresholds'][label]['panels'][panel],flush=True)
    o.mkdir(parents=True,exist_ok=True);default=lambda x:x.item()
    (o/'support.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=default))
    (o/'models.json').write_text(json.dumps({'attempted':len(models),'fitted':len(mom),'models':models},indent=2,allow_nan=False,default=default))
    raw=gzip.compress(json.dumps(mom,default=default,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for f in o.glob('moments.gz.part*'):f.unlink()
    for i in range(0,len(raw),45000):(o/f'moments.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--refresh',action='store_true');v=a.parse_args();run(v.private,v.out,v.refresh)
