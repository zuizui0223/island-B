"""Reuse v69 target definition exactly, with no response modeling on inadequate support."""
import argparse, importlib.util
from pathlib import Path
import pandas as pd, numpy as np, pyreadr
from Bio import Phylo
here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('root',type=Path)
a=p.parse_args();root=a.root
spec=importlib.util.spec_from_file_location('v67',here.parent/'b_legume_taxonomy_v67'/'run.py');v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66;v65=v66.v65
names=pyreadr.read_r(str(root/'wcvp/data/wcvp_names.rda'));mapping=v67.registry(names[next(iter(names))]);del names
alln=pd.read_pickle(root/'native.pkl');alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
n=alln.drop_duplicates(['island_id','acc']).groupby('island_id').acc.nunique()
geo=pd.read_csv(root/'islands.csv',usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
geo=geo.join(pd.read_csv(root/'geo.csv',usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(n.rename('N'))
geo=geo[geo.analysis_regime.eq('tropical')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
aliases=alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(geo.index)].copy()
o=aliases.drop_duplicates(['island_id','acc'])
tree=Phylo.read(root/'tree.tre','newick');matches=v67.enhanced_match(mapping)(tree,aliases)
z,geo,o=v66.remote_scores(o,geo,alln[alln.island_id.isin(geo.index)])
z=z[z.records.ge(3)&z.blocks.ge(2)].copy()
assert len(z)==637,len(z)
z['genus']=z.index.str.split().str[0];z['tree']=z.index.isin(matches)
diag=z.groupby('genus').agg(eligible_species=('score','size'),tree_species=('tree','sum')).reset_index()
diag.to_csv(root/'results/TROPICAL_GENUS_COVERAGE.csv',index=False)
for source in ['exposure','expanded']:
    rr=pd.read_csv(root/f'results/{source}/OBSERVED_FABACEAE_COVERAGE.csv')
    d=rr.groupby('genus').agg(observed_plants=('plant','nunique'),observed_webs=('web','nunique'),eligible_rows=('eligible','sum')).reset_index().merge(diag,on='genus',how='left')
    d.to_csv(root/f'results/{source}/TROPICAL_OVERLAP.csv',index=False)
    print('TROPICAL_TARGET_OVERLAP',source,'eligible_species',len(z),'tree',z.tree.sum(),'observed_genera',len(d),'overlap',d.eligible_species.notna().sum(),flush=True)
    print(d.to_string(index=False),flush=True)
    f=pd.read_csv(root/f'results/{source}/bilateral/FD_GENUS.csv')
    f=f[f['mode'].eq('all')&f.webs.ge(5)&f.sources.ge(3)&f.species.ge(2)].copy()
    f['genus']=f.genus.str.capitalize()
    f=f.merge(diag,on='genus').query('tree_species>=2')
    print('PGLS_GATES',source,len(f),'minimum 10',flush=True)
    if len(f)>=10:print('PGLS_READY',source,flush=True)
    (root/f'results/{source}/PGLS_READY.txt').write_text(str(int(len(f)>=10)))
