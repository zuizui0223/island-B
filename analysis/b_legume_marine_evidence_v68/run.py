import argparse, importlib.util, json, sys
from pathlib import Path
import pandas as pd
import numpy as np
import pyreadr
from Bio import Phylo
p67=Path(__file__).resolve().parents[1]/'b_legume_taxonomy_v67'/'run.py'
spec=importlib.util.spec_from_file_location('v67',p67)
v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66; v65=v66.v65

def resolved(s,mapping):
    d=s.copy()
    d['acc']=v67.norm(d.reported_name).map(mapping)
    pairs=d[['acc','flag']].dropna().drop_duplicates()
    conflict=set(pairs.loc[pairs.acc.duplicated(keep=False),'acc'])
    known=pairs[~pairs.acc.isin(conflict)].set_index('acc').flag
    return d,known,conflict

def support(z,known):
    t=z.assign(flag=z.index.map(known))
    k=t[t.flag.notna()]; r=k[k.subfamily.notna()]; f=r[r.bil.notna()]
    def counts(s):
        h=s[s.flag.eq(1)]
        return dict(n=len(s),positive=len(h),negative=int(s.flag.eq(0).sum()),positive_genera=h.genus.nunique(),subfamilies=s.subfamily.nunique(),bilateral=int(s.bil.eq(1).sum()),radial=int(s.bil.eq(0).sum()))
    a,b,c=map(counts,[k,r,f])
    rg=b['n']>=150 and b['positive']>=20 and b['positive_genera']>=10 and b['subfamilies']>=3 and b['negative']>0
    fg=c['n']>=100 and c['positive']>=15 and c['positive_genera']>=8 and c['bilateral']>=15 and c['radial']>=15 and c['negative']>0
    return a,b,c,bool(rg),bool(fg)

def main():
    p=argparse.ArgumentParser()
    for x in ['native','geography','islands','symmetry','dispersal','tree','wcvp','evidence','output']:p.add_argument('--'+x,type=Path,required=True)
    a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
    ev=pd.read_csv(a.evidence)
    assert ev.flag.isin([0,1]).all()
    assert not ev.duplicated(['source_id','reported_name','endpoint']).any()
    assert ev.loc[ev.endpoint.eq('float30')&ev.flag.eq(1),'min_days'].ge(30).all()
    assert ev.loc[ev.endpoint.eq('short_float'),'flag'].eq(1).all()
    assert ev.loc[ev.endpoint.eq('float30')&ev.flag.eq(0)&ev.max_days.notna(),'max_days'].le(14).all()
    names=pyreadr.read_r(str(a.wcvp)); mapping=v67.registry(names[next(iter(names))]);del names
    j,_=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    w,_=v67.reconcile(pd.read_csv(a.symmetry,low_memory=False),'accepted_species','raw_symmetry',mapping,{'BiSymmetry','RadSymmetry'})
    jm=j.set_index('Accepted_Name').Seed_Dispersal_Category
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    n=alln.drop_duplicates(['island_id','acc']).groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(n.rename('N'))
    geo=geo[geo.analysis_regime.eq('tropical')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    aliases=alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(geo.index)].copy()
    o=aliases.drop_duplicates(['island_id','acc'])
    bil=v65.trait_by_acc(aliases,w.set_index('accepted_species').raw_symmetry).map({'BiSymmetry':1.,'RadSymmetry':0.})
    tree=Phylo.read(a.tree,'newick'); v66.match_tree=v67.enhanced_match(mapping); matches=v66.match_tree(tree,aliases)
    z,geo,o=v66.remote_scores(o,geo,alln[alln.island_id.isin(geo.index)])
    z=z[z.records.ge(3)&z.blocks.ge(2)].copy()
    z['bil']=z.index.map(bil);z['genus']=z.index.str.split().str[0];z['subfamily']=[matches[x][3] if x in matches else None for x in z.index]
    print('FROZEN_ROSTER',len(z),'tree',z.subfamily.notna().sum(),flush=True)
    assert len(z)==637, 'v67 roster changed'
    sets={'float30_all':ev[ev.endpoint.eq('float30')],'float30_without_Guppy':ev[ev.endpoint.eq('float30')&ev.source_id.ne('Guppy1906')]}
    for ep in ['viable_float30','salt_survival30','marine_experiment','short_float']:sets[ep]=ev[ev.endpoint.eq(ep)]
    for src in ev.source_id.unique():
        q=ev[ev.source_id.eq(src)&ev.endpoint.eq('float30')]
        if len(q):sets['float30_'+src]=q
    rows=[]; decisions={}; cross=[]; links=[]
    for name,s in sets.items():
        d,known,conf=resolved(s,mapping)
        d['conflict']=d.acc.isin(conf);d['panel']=name
        links.append(d[['panel','source_id','reported_name','endpoint','flag','acc','conflict']])
        eligible,tree_r,tree_f,rg,fg=support(z,known)
        for stage,stats in [('eligible',eligible),('tree_R',tree_r),('tree_F',tree_f)]: rows.append(dict(panel=name,stage=stage,**stats))
        decisions[name]=dict(source_rows=len(s),mapped_rows=int(d.acc.notna().sum()),mapped_species=int(d.acc.nunique()),conflicts=len(conf),known_species=len(known),R_support=rg,F_support=fg)
        overlap=pd.DataFrame({'empirical':known,'Jin':known.index.map(jm)},index=known.index)
        overlap=overlap[overlap.index.isin(z.index)]
        for (emp,jin),q in overlap.assign(Jin=overlap.Jin.fillna('Unknown')).groupby(['empirical','Jin']):
            cross.append(dict(panel=name,empirical=int(emp),jin=jin,n=len(q)))
        if rg or fg:
            # v66 model only when the corresponding support threshold can be met.
            work=a.output.parent/'harmonized';work.mkdir(exist_ok=True)
            sm=work/'sym.csv';m=work/(name+'.csv');w.to_csv(sm,index=False)
            known.rename_axis('Accepted_Name').map({1:'Hydrochory',0:'Other'}).rename('Seed_Dispersal_Category').to_csv(m)
            sys.argv=['v66','--native',str(a.native),'--geography',str(a.geography),'--islands',str(a.islands),'--symmetry',str(sm),'--dispersal',str(m),'--tree',str(a.tree),'--output',str(a.output/name)]
            v66.main()
    out=pd.DataFrame(rows);out.to_csv(a.output/'SUPPORT.csv',index=False)
    pd.DataFrame(cross).to_csv(a.output/'JIN_OVERLAP.csv',index=False)
    pd.concat(links).to_csv(a.output/'PUBLIC_TAXON_CROSSWALK.csv',index=False)
    (a.output/'DECISION.json').write_text(json.dumps(decisions,indent=2))
    print('SUPPORT\n'+out.to_string(index=False))
    print('DECISIONS '+json.dumps(decisions))
    print('OVERLAP\n'+pd.DataFrame(cross).to_string(index=False))
if __name__=='__main__':main()
