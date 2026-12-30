"""Audit loss of documented endemic vs other native species from trait matching.
Counts only, no private species or islands released. Same coordinate-eligible
genus-island set, before trait completeness and min-congener filtering.
"""
import argparse,json,pathlib
import pandas as pd
from joint_replay import load_centroids,f,j,v,KEYS
def counts(d,field):
    z=d.assign(evidence=d[field].notna())
    out={}
    for flag,label in [(1,'endemic'),(0,'other_native')]:
        x=z[z.is_endemic.eq(flag)]
        out[label]={'coordinate_species_island_rows':len(x),'trait_observed_rows':int(x.evidence.sum()),'trait_coverage':float(x.evidence.mean()) if len(x) else None}
    return out
def main(a):
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)]
    q,sp=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE;ys=['endemic','raw','excess']
    q=v.clean(q,ys,xs);assert len(q)==1858
    base=cent.merge(q[KEYS],on=KEYS,validate='many_to_one');assert len(base)==10132 and base.is_endemic.sum()==622
    out={'scope':'Identical fitted coordinate-only genus-island carrier at 500m, >=3 cells per species, >=3 congeners. Trait ascertainment is audited by known endemic status before filtering by trait completeness. Repeated species across islands are species-island rows, not unique species. Descriptive coverage only; not a probability sampling estimate.','coordinate_model_rows':len(q),'coordinate_species_island_rows':len(base),'coordinate_endemic_rows':int(base.is_endemic.sum()),'traits':{}}
    for mode in ['reported','strict']:
        z=base.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        out['traits'][mode]={k:counts(z,k) for k in j.FIELDS}
    pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out['traits']['reported']['pollination_guild']))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed-zip','recovery-zip','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
