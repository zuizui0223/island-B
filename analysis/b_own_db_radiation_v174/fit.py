"""Compare overlapping vs disjoint daughter ranges; retain same-species niche contrasts."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
def imp(name,file):
    spec=importlib.util.spec_from_file_location(name,file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
r=imp('v173',ROOT/'b_own_db_radiation_v173/fit.py');co=imp('v173_compact',ROOT/'b_own_db_radiation_v173/compact.py')
# Same hierarchy as v173, but test geographic gap moderation explicitly too.
r.PRIMARY=r.PRIMARY+['A_x_gap','D_x_gap']
r.BASE_TARGETS=r.BASE_TARGETS+['inner_gap','outer_gap','within_climate','A_x_gap','D_x_gap']
O='overlap_rate';B='disjoint_rate';M='movement_rate';C='overlap_balance'
SS='strict_same_rate';BD='retained_disjoint_rate';SC='same_ancestral_rate'
def ready(p,kind):
    q=r.r.ready(pd.read_csv(p/'v174'/kind/'recon.csv.gz'))
    for y,s in [(O,'overlap_split'),(B,'disjoint_split'),(SC,'same_ancestral'),(SS,'strict_single_same'),(BD,'disjoint_retained')]:
        q[y]=np.log1p(q[s].clip(lower=0)/q.local_time/.01)
    q[C]=np.log((q.overlap_split+.5)/(q.disjoint_split+.5))
    q['overlap_balance005']=np.log((q.overlap_split+.05)/(q.disjoint_split+.05))
    q['same_strict_opportunity']=np.log1p(q.strict_single_same.clip(lower=0)/(q.local_time-q.multi_time).where(lambda x:x>1e-8)/.01)
    q['disjoint_retained_opportunity']=np.log1p(q.disjoint_retained.clip(lower=0)/q.multi_time.where(lambda x:x>1e-8)/.01)
    q['log_local_time']=np.log(q.local_time);q['log_binary']=np.log1p(q.binary_split)
    return q

def main(p,out):
    res={'scope':'Exact binary-node classification on fixed v172 dated multifactor occupancy reconstructions. Local parent, both local daughter endpoints; shared at least one island vs no shared island; same-ancestor retained overlap and strict identical single island; disjoint retained is separate ancestral island retention on both daughter endpoints. Not observation of actual speciation site, dispersal, gene flow or cladogenetic mechanism. Shared and disjoint exhaustive only on binary nodes, polytomies unclassified. Expected counts / posterior lineage time; same and multi-occupancy opportunity sensitivity. v173 assay/guild source contexts. Standardized contrasts across same cases. Whole-region blocks and genus clusters. Relative contrast alone not a proof of promotion.','replay':{k:json.loads((p/'v174'/k/'receipt.json').read_text()) for k in ['ranges','matched','functional']},'panels':[]}
    def add(axis,typ,q,dist,mode,y,pairs,extra=(),frag='frag250',cv=False):
        q,eff=r.context(p,q,dist,mode)
        if frag!='frag250':
            t=pd.read_csv(p/'v173_context'/f'terrain_{dist}.csv.gz');q=q.merge(t[['island_id',frag+'_regional']],on='island_id',validate='many_to_one');q[r.F]=q[frag+'_regional']
        try:f=r.model(q,r.G+eff+list(extra),y,pairs,cv)
        except AssertionError as e:
            if str(e):raise
            f={'status':'degenerate scale','support':r.v.support(r.v.clean(q,r.G+eff+list(extra)+[r.A,r.D]+y))}
        res['panels'].append({'axis':axis,'protocol':typ,'source_scope':mode,'fragment':frag,'fit':f})
        print(axis,typ,mode,frag,f['status'],f['support'],flush=True)
    Y=[O,B,M,C];P=[(O,B),(O,M),(B,M)]
    for axis,q in ready(p,'ranges').groupby('protocol'):
        dist=500 if axis=='range500' else 250
        add(axis,'partition_primary',q,dist,'regional',Y,P,cv=axis in ['range250','range500'])
        # v173 fruit-set signal must survive the two-way partition and model assumptions.
        add(axis,'partition_FS',q,dist,'FS',Y,P)
        if axis not in ['range250','range500']:continue
        for mode in ['legacy','core','local_FD','focal_single','focal','local_both']:
            add(axis,'source_sensitivity',q,dist,mode,Y,P)
        for mode in ['regional','FS']:
            add(axis,'ancestral_retention',q,dist,mode,[SC,BD,M],[(SC,BD),(SC,M),(BD,M)])
            add(axis,'strict_ancestral_single',q,dist,mode,[SS,BD,M],[(SS,BD),(SS,M),(BD,M)])
            add(axis,'ancestral_opportunity',q,dist,mode,['same_strict_opportunity','disjoint_retained_opportunity'],[('same_strict_opportunity','disjoint_retained_opportunity')])
            add(axis,'composition_small_pseudocount',q,dist,mode,['overlap_balance005',O,B],[(O,B)])
            add(axis,'count_conditioned',q,dist,mode,Y,P,['log_n_species','log_local_time'])
            add(axis,'remote',q[q.outer_gap.ge(np.log1p(300))],dist,mode,Y,P)
            add(axis,'multi_island_observed',q[q.occupied_islands.gt(1)],dist,mode,Y,P)
            for frag in ['frag500','frag250_4']:add(axis,'terrain_sensitivity',q,dist,mode,Y,P,frag=frag)
    for axis,q in ready(p,'matched').groupby('protocol'):
        dist=int(axis.split('_')[-1]);fn=q.axis.iloc[0]!='coordinate_only'
        x=['coordinate_coverage','crown_age']+(['trait_coverage','log_trait_refs'] if fn else [])
        N=['climate_BM','climate_OU10']+(['functional_BM','functional_OU10'] if fn else [])
        y=[O,B]+N;pairs=[(O,B)]+[(a,b) for a in [O,B] for b in N]
        for mode in ['regional','FS']:
            add(axis,'matched_niche',q,dist,mode,y,pairs,x)
            if not fn:
                add(axis,'strict_matched_niche',q,dist,mode,[SS,BD]+N,[(SS,BD)]+[(a,b) for a in [SS,BD] for b in N],x)
                add(axis,'relative_climate_niche',q,dist,mode,[O,B,'climate_relative_BM','climate_relative_OU10'],[(O,B)]+[(a,b) for a in [O,B] for b in ['climate_relative_BM','climate_relative_OU10']],x)
    for axis,q in ready(p,'functional').groupby('protocol'):
        dist=int(axis.split('_')[-1]);N=['functional_BM','functional_OU10'];x=['trait_coverage','crown_age','log_trait_refs']
        for mode in ['regional','FS']:
            add(axis,'matched_functional',q,dist,mode,[O,B]+N,[(O,B)]+[(a,b) for a in [O,B] for b in N],x)
    out.write_text(json.dumps(co.compact(res),allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);b=a.parse_args();main(b.private,b.output)
