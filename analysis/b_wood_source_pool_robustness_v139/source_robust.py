"""v139 source-pool sensitivity of paired wood and taxonomic reassembly."""
import argparse,sys
from pathlib import Path
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_macro_stage_wood_lineages_v136'),str(ROOT/'b_macro_wood_reassembly_v135'),str(ROOT/'b_all_unit_wood_source_matching_v134'),str(ROOT/'b_dated_wood_origin_v120')]
from stages import parts,regional
from macro import MIN,summary,freeze,build
from prepare import J
SCENARIOS=[
 ('original',3,False,False),('include_overlap',3,True,False),
 ('mainland_range',3,False,True),('include_overlap_mainland_range',3,True,True),
 ('nearest1_overlap_mainland_range',1,True,True),('nearest2_overlap_mainland_range',2,True,True)]
def analyze(d,s,arch,label):
    C=d['c'];q=d['q'][['genus','family']].copy();q['wood']=d['wd']
    q=q.loc[d['K'].reindex(q.index).fillna(False)].dropna()
    # Mainland-only range uses global continental WGSRPD level-3 grouped units.
    cnt=C.groupby('sp').k.nunique();cnt_global=d['d'].groupby('sp').k.nunique()
    src=arch.assign(u=arch.index.to_series().replace(J))
    src={u:z.sort_values('area').src.iloc[-1].split('|') for u,z in src.groupby('u')}
    rc={r:set(g.sp) for r,g in C.groupby('l2')}
    out=[];cover=[]
    for u,z in s.groupby('u'):
        if pd.isna(d['reg'].get(u)) or u not in src:continue
        island=set(z.sp);base={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end])}
        def frame(ids):return q.loc[q.index.intersection(pd.Index(sorted(ids)))]
        F0={k:frame(v) for k,v in base.items()}
        for scenario,n,overlap,mainrange in SCENARIOS:
            donors=src[u][:n];spp=set().union(*(rc.get(r,set()) for r in donors))
            # Original source identity must match v120 build.
            if scenario=='original':assert spp==set(d['pool'][u].sp)
            if not overlap:spp-=island
            c=frame(spp);wide=(cnt if mainrange else cnt_global).reindex(c.index).gt(1)
            F={**F0,'C':c,'N':c[~wide],'W':c[wide]}
            cover.append(dict(roster=label,unit=u,region=str(d['reg'][u]),scenario=scenario,donors='|'.join(donors),source_overlap=len(spp&island),**{k:len(v) for k,v in F.items()}))
            if any(len(F[k])<MIN[k] for k in MIN):continue
            for clade in ['genus','family']:
                a=parts(F['C'],F['A'],clade);e=parts(F['A'],F['E'],clade);r=parts(F['W'],F['N'],clade)
                for name,v in [('arrival',a),('endemic',e),('range',r),('endemic_adjusted',e-r),('stage_diff_adjusted',e-r-a)]:
                    for metric,value in v.items():
                        out.append(dict(roster=label,scenario=scenario,marker=clade+'_composition',unit=u,region=str(d['reg'][u]),km=d['at'].km.get(u),area=d['at'].area.get(u),metric=name+'_'+metric,value=100*value))
    return out,cover
def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);rs=freeze(d,out);arch=pd.read_pickle(a.pre+'_arch.pkl')
    R=[];C=[]
    for ro,s in rs.items():
        r,c=analyze(d,s,arch,ro);R+=r;C+=c
    f=pd.DataFrame(R);pd.DataFrame(C).to_csv(out/'SOURCE_COVERAGE.csv',index=False)
    if f.empty:print('SUPPORT_STOP');return
    f.to_csv(out/'UNIT_SOURCE_SENSITIVITY.csv',index=False)
    # For matched support all six designs must score the same unit; no selecting favourable pools.
    counts=f.groupby(['roster','unit']).scenario.nunique();ok=set(counts[counts.eq(len(SCENARIOS))].index)
    common=f.loc[[(r,u) in ok for r,u in zip(f.roster,f.unit)]].copy()
    print('MATCHED_SUPPORT',common.groupby('roster').unit.nunique().to_dict(),flush=True)
    for tag,g in [('all',f),('matched',common)]:
        if g.empty:continue
        tab=summary(g);tab.to_csv(out/(tag+'_SUMMARY.csv'),index=False)
        z=tab[(tab.roster=='WCVP')&(tab.marker=='genus_composition')&tab.metric.isin(['arrival_wood','arrival_between','arrival_within','endemic_adjusted_wood','endemic_adjusted_between','endemic_adjusted_within','stage_diff_adjusted_between'])]
        print(tag,z.to_string(index=False),flush=True)
    if len(common):
        z=common[(common.marker=='genus_composition')&common.metric.isin(['arrival_between','endemic_adjusted_between','stage_diff_adjusted_between'])]
        rr,gg=regional(z);rr.to_csv(out/'REGIONAL_MATCHED.csv',index=False);gg.to_csv(out/'WITHIN_REGION_MATCHED.csv',index=False)
    print('Historical colonization not observed; donor rosters sensitivity only.',flush=True)
if __name__=='__main__':main()
