"""v69: see PROTOCOL.md. Reuses v66 island assembly without running its tests."""
import sys,tempfile,argparse
from pathlib import Path
import numpy as np,pandas as pd,pyreadr
sys.path.insert(0,str(Path(__file__).parents[1]/'b_legume_bees_v66'));import run as v66
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','bees','wcvp','symmetry','traits','output']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args();box={}
def grab(d):box['d']=d;return pd.DataFrame({'x':[0]})
v66.analyse=grab;tmp=tempfile.mktemp();sys.argv=['x','--native',str(A.native),'--geography',str(A.geography),'--islands',str(A.islands),'--bees',str(A.bees),'--output',tmp];v66.main();d=box['d']
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')&o.acc.notna()&o.island_id.isin(d.index)].drop_duplicates(['island_id','acc']);n=o.groupby('island_id').size();L=o[o.wfam.eq('Fabaceae')].copy();L['genus']=L.acc.str.split().str[0]
w=pyreadr.read_r(str(A.wcvp)+'/data/wcvp_names.rda');w=w[list(w)[0]];w=w[w.taxon_status.eq('Accepted')&w.taxon_rank.eq('Species')].drop_duplicates('taxon_name').set_index('taxon_name').lifeform_description.astype(str).str.lower()
f=L.acc.map(w).fillna('');L['life']=np.select([f.str.contains('annual')&~f.str.contains('perennial|shrub|tree|liana'),f.str.contains('shrub|tree|liana'),f.str.contains('perennial|bienn|tuber|rhizom|climb')],['annual','woody','perennial'],'unknown')
s=pd.read_csv(A.symmetry,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species').raw_symmetry
look=lambda m:L.accepted_species.map(m).fillna(L.acc.map(m));L['flower']=look(s).map({'BiSymmetry':'bilateral','RadSymmetry':'radial'}).fillna('unknown')
t=pd.read_csv(A.traits,low_memory=False);t=t[t.trait_name.eq('self_incompatibility')&t.multistate.astype(str).eq('False')].drop_duplicates('accepted_species').set_index('accepted_species').normalized_value
b=look(t);L['breeding']=b.where(b.isin(['SC','SI']),'unknown');rows=[]
for reg in ['northern_midlatitude','tropical']:
    q=d[d.analysis_regime.eq(reg)&d['all'].ge(1)].copy();q['l_large']=np.log2(q.large+1);q['l_other']=np.log2(q['all']-q.large+1);l=L[L.island_id.isin(q.index)]
    tot=v66.fit(q,'legume','l_large',['l_other']);rows.append(dict(region=reg,split='total',part='all legumes',mean=q.legume.mean(),**tot))
    for sp in ['life','flower','breeding','genus']:
        parts=l[sp].value_counts().index if sp!='genus' else l.genus.value_counts().index[:12];acc=0
        for p in parts:
            q['y']=(100*l[l[sp].eq(p)].groupby('island_id').size().reindex(q.index).fillna(0)/n.reindex(q.index));r=v66.fit(q,'y','l_large',['l_other']);acc+=r['estimate'];rows.append(dict(region=reg,split=sp,part=p,mean=q.y.mean(),**r))
        if sp!='genus':assert abs(acc-tot['estimate'])<1e-6
    k=l[l.life.ne('unknown')].groupby('island_id').life.agg(['size',lambda x:100*x.eq('annual').mean()]);k.columns=['k','annual_share'];z=q.join(k,how='inner');z=z[z.k>=5];rows.append(dict(region=reg,split='TEST',part='annual share of legumes',mean=z.annual_share.mean(),**v66.fit(z,'annual_share','l_large',['l_other'])))
R=pd.DataFrame(rows);R.round(4).to_csv(A.output,index=False);print('V69RESULT');print(R[['region','split','part','islands','blocks','mean','estimate','lower','upper','loo_min','loo_max']].round(2).to_csv(index=False))
