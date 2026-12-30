"""Present-day occupancy-clade partitions, NOT reconstructed colonization histories."""
import argparse,collections,json,pathlib,sys
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
import carrier as c
r=c.r;K=c.K
from partition_core import descendant_counts,partition
def membership(t,native,known,allowed,total,strict_species):
    native=native[native.species.isin(allowed)].copy();native['tip']=native.species.map(t.byname)
    known=known[known.species.isin(allowed)].copy();known['tip']=known.species.map(t.byname)
    strict=known[known.is_endemic.eq(1)&known.species.isin(strict_species)]
    strict_by={i:d.tip.tolist() for i,d in strict.groupby('island_id',sort=False)}
    rec=[]
    for i,d in native.groupby('island_id',sort=False):
        roots=partition(t,d.tip,total)
        sids=strict_by.get(i,[]);sroots=partition(t,sids,total) if sids else {}
        rec.extend((i,int(u),roots[u],sroots.get(u,-1)) for u in d.tip)
    m=pd.DataFrame(rec,columns=['island_id','tip','unit','strict_unit'])
    z=known.merge(m,on=['island_id','tip'],validate='one_to_one');assert len(z)==len(known)
    return z
def counts(z,tree,known_n):
    d=z.groupby(K).agg(n_species=('species','size'),endemic_n_matched=('is_endemic','sum'),units=('unit','nunique')).reset_index()
    d['surplus']=d.n_species-d.units
    e=z[z.strict_unit.ge(0)].groupby(K).agg(strict_n=('tip','size'),strict_units=('strict_unit','nunique')).reset_index()
    d=d.merge(e,on=K,how='left',validate='one_to_one')
    d[['strict_n','strict_units']]=d[['strict_n','strict_units']].fillna(0).astype(int)
    d['strict_surplus']=d.strict_n-d.strict_units
    d['endemic_remainder']=d.endemic_n_matched-d.strict_surplus
    d=d.merge(known_n,on=K,validate='one_to_one');d['tree_coverage']=d.n_species/d.all_known
    assert (d.surplus>=d.strict_surplus).all() and (d.strict_surplus>=0).all() and (d.endemic_remainder>=0).all()
    return d
def record(z,d,t):
    u=z.groupby(['island_id','genus','unit']).size()
    e=z[z.strict_unit.ge(0)].groupby(['island_id','genus','strict_unit']).size()
    return {'known_tree_rows':len(z),'islands':int(z.island_id.nunique()),'species':int(z.species.nunique()),
            'units':int(d.units.sum()),'surplus':int(d.surplus.sum()),'strict_species_rows':int(d.strict_n.sum()),
            'strict_units':int(d.strict_units.sum()),'strict_surplus':int(d.strict_surplus.sum()),
            'multi_tip_units':int((u>=2).sum()),'strict_multi_tip_units':int((e>=2).sum()),
            'strict_multi_tip_islands':int(e[e>=2].reset_index().island_id.nunique()),
            'strict_ge3_units':int((e>=3).sum()),'strict_ge3_islands':int(e[e>=3].reset_index().island_id.nunique())}
def climate(t,z,cent,env,op,roster):
    q=cent.merge(z[K+['species','unit','strict_unit','tip']],on=K+['species'],validate='one_to_one').merge(roster[K],on=K,validate='many_to_one')
    rec=[]
    for (i,g),d in q.groupby(K,sort=False):
        n=len(d);a=d[env].to_numpy(float);p=np.triu_indices(n,1);dist=np.sum((a[p[0]]-a[p[1]])**2,axis=1)
        unit=d.unit.to_numpy();same=unit[p[0]]==unit[p[1]];nwithin=int(same.sum());nt=len(dist);nb=nt-nwithin
        D=float(dist.mean());wi=float(dist[same].sum()/nt);be=float(dist[~same].sum()/nt);assert np.isclose(D,wi+be)
        # Allocation share excess relative to random grouping with fixed unit sizes.
        # Conditional pair means only if both pair types present.
        out={'island_id':i,'genus':g,'n_check':n,'endemic_check':int(d.is_endemic.sum()),
             'coordinate_units':int(d.unit.nunique()),'coordinate_surplus':int(n-d.unit.nunique()),
             'climate_absolute':np.log1p(D),'climate_relative':np.log1p(D/(2*op[i])),
             'within_contribution':np.log1p(wi),'between_contribution':np.log1p(be),
             'within_relative':np.log1p(wi/(2*op[i])),'between_relative':np.log1p(be/(2*op[i])),
             'raw_D':D,'raw_within':wi,'raw_between':be,'pairs':nt,'within_pairs':nwithin,'between_pairs':nb}
        if nwithin and nb:
            dp=float(dist[same].mean());dq=float(dist[~same].mean())
            ids=d.tip.to_list();pat=t.matrix(ids)[0][p]
            out.update(within_mean=np.log1p(dp),between_mean=np.log1p(dq),
                within_patristic=float(np.mean(pat[same])),between_patristic=float(np.mean(pat[~same])),
                within_share_excess=float(wi/D-nwithin/nt) if D>0 else 0.)
        rec.append(out)
    return pd.DataFrame(rec)
def main(p):
    a=c.paths(p)
    latest,_=c.mod.latest.load(a.latest);trees,_=r.load(p/'v160_trees.zip');old=trees['GBOTB.tre']
    n=pd.read_csv(p/'v161_carrier/native.csv.gz',usecols=K+['species'],dtype={'island_id':str});k=pd.read_csv(p/'v161_carrier/known.csv.gz',dtype={'island_id':str})
    assert not n.duplicated(K+['species']).any() and not k.duplicated(K+['species']).any()
    occ=n.groupby('species').island_id.nunique();strict=set(occ[occ.eq(1)].index)
    den=k.groupby(K).size().rename('all_known').reset_index()
    shared=set(latest.byname)&set(old.byname)
    own=set(n.species)&set(latest.byname)
    specs=[('full_2026',latest,set(latest.byname),latest.ntips),
           ('own_pruned_2026',latest,own,descendant_counts(latest,own)),
           ('shared_2026',latest,shared,descendant_counts(latest,shared)),
           ('shared_2018',old,shared,descendant_counts(old,shared))]
    dest=p/'v170_partition';dest.mkdir(exist_ok=True);rec={'tree_2026':latest.taxonomy_audit,'tree_2018':old.taxonomy_audit,'shared_global_species':len(shared),'panels':{}}
    for name,t,allowed,total in specs:
        m=membership(t,n,k,allowed,total,strict);d=counts(m,t,den)
        d.to_csv(dest/(name+'_counts.csv.gz'),index=False)
        rec['panels'][name]=record(m,d,t)
        print(name,rec['panels'][name],flush=True)
        if name=='full_2026':mfull=m
    # Rebuild exact v167 matched coordinate roster from verified raw centroids.
    panels,_,_=r.load_centroids(a,k);cent,meta=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    op,_=r.ra.opportunity(a,meta['sd']);op=op.set_index('island_id').raster_V
    for axis in ['coordinate_only','reported_guild','height_max','seed_mass_mean']:
        d=pd.read_csv(p/'v167_history'/(axis+'.csv.gz'),dtype={'island_id':str})
        if axis=='coordinate_only':base=cent
        else:
            # v167 trait matched roster exactly as history.py.
            if axis=='reported_guild':
                if 'guild' not in locals():
                    _,_,_,T,_=r.f.load_public_own(a);guild=T['reported'][['pollination_guild']]
                base=cent.merge(guild,left_on='species',right_index=True,how='left',validate='many_to_one').dropna(subset=['pollination_guild'])
            else:
                if 'D' not in locals():D,_,_=r.gift.source(a,k)
                base=cent.merge(D[axis][['value']],left_on='species',right_index=True,how='inner',validate='many_to_one')
        q=climate(latest,mfull,base,meta['env'],op,d)
        q=q.merge(d[K+['n_species','endemic_n_matched','climate_disparity','climate_rel_disparity']],on=K,validate='one_to_one')
        assert len(q)==len(d) and q.n_check.eq(q.n_species).all() and q.endemic_check.eq(q.endemic_n_matched).all()
        assert np.allclose(q.climate_absolute,q.climate_disparity,atol=1e-9) and np.allclose(q.climate_relative,q.climate_rel_disparity,atol=1e-9)
        q=q.drop(columns=['n_species','endemic_n_matched','climate_disparity','climate_rel_disparity'])
        q.to_csv(dest/(axis+'_climate.csv.gz'),index=False)
        rec['panels'][axis]={'keys':len(q),'islands':int(q.island_id.nunique()),'species_island_rows':int(q.n_check.sum()),'within_pair_groups':int(q.within_pairs.gt(0).sum()),'both_pair_groups':int((q.within_pairs.gt(0)&q.between_pairs.gt(0)).sum()),'both_pair_islands':int(q[q.within_pairs.gt(0)&q.between_pairs.gt(0)].island_id.nunique()),'within_pairs':int(q.within_pairs.sum()),'between_pairs':int(q.between_pairs.sum())}
        print(axis,rec['panels'][axis],flush=True)
    (dest/'receipt.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True,type=pathlib.Path);main(p.parse_args().private)
