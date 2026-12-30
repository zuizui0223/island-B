"""Owner-local v160.1 rate carrier, unchanged climate, traits, dated tree and species."""
import argparse,pathlib,sys,json,hashlib
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'b_own_db_radiation_v160'))
import latest
import rates as r
from globi_source import ident
SPECS=['coordinate_only','height_max','seed_mass_mean','SLA_mean']
def main(a):
    t,rec=latest.load(a.latest);s,known,c,T,g=r.f.load_public_own(a)
    panels,_,_=r.load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,m['env'],c,(),3);q=r.f.attach(q,g,s,T['reported'])
    xs=[k for z in r.v.GROUPS.values() for k in z]+r.v.BASE
    q=r.v.clean(q,['endemic','raw','excess'],xs);assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    base=cent.merge(q[r.KEYS],on=r.KEYS,validate='many_to_one')
    ctx=q[r.KEYS+['block','group']+[x for x in xs if x!='mean_log_cells']].copy()
    op,_=r.ra.opportunity(a,m['sd']);D,aud,_=r.gift.source(a,known)
    dest=pathlib.Path(a.out);dest.mkdir(parents=True,exist_ok=True)
    native=s[s.origin_status.eq('native')][['island_id','species','genus']].copy()
    native['plant_key']=[ident('plant',n) for n in native.species];native.to_csv(dest/'native.csv.gz',index=False)
    known[['island_id','species','genus','is_endemic']].to_csv(dest/'known.csv.gz',index=False)
    out={'scope':'Private owner-local dated v160.1 rate carrier, not published; no outcomes recalibrated to interaction coverage','tree_sha256':latest.TREE,'panels':[]}
    for axis in SPECS:
        tr=None if axis=='coordinate_only' else D[axis].copy()
        if tr is not None:tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
        d,st,au=r.build(t,base,set(t.byname),axis,tr,ctx,op,m['env'],xs)
        xx=xs+['tree_coverage']+(['trait_coverage','log_trait_refs'] if tr is not None else [])
        xx=[k for k in xx if d[k].nunique()>1]
        oo=['climate','climate_relative']+(['functional'] if tr is not None else [])
        yy=['endemic','split_density']+[o+'_'+m for o in oo for m in ['BM','OU10']]
        d=r.v.clean(d,yy,xx)
        d.drop(columns=['stat_key']).to_csv(dest/(axis+'.csv.gz'),index=False)
        out['panels'].append({'axis':axis,'x':xx,'y':yy,'support':{'rows':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'blocks':int(d.block.nunique()),'species_island_rows':int(d.n_species.sum()),'endemic_species_island_rows':int(d.endemic_n_matched.sum())}})
        print(axis,out['panels'][-1]['support'],flush=True)
    # Strict candidate clade table from identical rule, for support only; no clade
    # origin or colonization age inferred. No global rate regression under gates.
    import collections
    e=known[known.is_endemic.eq(1)&known.species.isin(t.byname)].copy();e=e[e.species.map(native.groupby('species').island_id.nunique()).eq(1)]
    rows=[]
    for (i,g0),d in e.groupby(r.KEYS,sort=False):
        if len(d)<3:continue
        counts=collections.Counter()
        for nm in d.species:counts.update(t.ancestors(t.byname[nm]))
        viable={u for u,c0 in counts.items() if c0>=3 and c0==t.ntips[u]}
        for u in viable:
            if any(k in viable for k in t.ancestors(u)[1:]):continue
            n=int(t.ntips[u]);L=float(t.sub_length[u]);age=t.root_age-t.depth[u]
            if age<=.01 or L<=0 or t.nonbinary[u]>0:continue
            rows.append((i,g0,n,age,L,(n-2)/L))
    a0=pd.DataFrame(rows,columns=['island_id','genus','tips','crown_age','exposure','conditional_yule'])
    assert len(a0)==295 and a0.island_id.nunique()==19
    a0.to_csv(dest/'strict_clades.csv.gz',index=False)
    (dest/'receipt.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','gift','latest','out']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
