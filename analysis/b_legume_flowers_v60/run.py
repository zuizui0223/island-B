"""v60: species-level sea dispersal, and flower colour/symmetry of native tropical legumes along isolation."""
import argparse,re
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','symmetry','traits','dispersal','drift-source','output-dir']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args();PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
DRIFT=set(re.search(r'DRIFT=set\("([^"]+)"',A.drift_source.read_text()).group(1).split())
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].copy()
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
geo=m.join(c,how='inner').dropna();geo=geo[geo.area_km2.gt(0)&geo.analysis_regime.eq('tropical')]
N=o.groupby('island_id').acc.nunique();geo=geo.join(N.rename('N'));geo=geo[geo.N>=50]
geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
o=o[o.island_id.isin(geo.index)];o['g']=o.acc.str.split().str[0]
j=pd.read_csv(A.dispersal,low_memory=False);j=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna()
t=pd.read_csv(A.traits,low_memory=False);t=t[t.trait_name.eq('flower_primary_color')&t.multistate.astype(str).eq('False')].drop_duplicates('accepted_species').set_index('accepted_species').normalized_value
w=pd.read_csv(A.symmetry,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species').raw_symmetry
look=lambda s:o.accepted_species.map(s).fillna(o.acc.map(s))
o['disp']=o.acc.map(j);o['col']=look(t);o['sym']=look(w);o['leg']=o.wfam.eq('Fabaceae');o['drift']=o.g.isin(DRIFT)
o=o.drop_duplicates(['island_id','acc'])
flag=lambda x,v:x.eq(v).where(x.notna()).astype(float)
o['yellow']=flag(o.col,'yellow_orange');o['white']=flag(o.col,'white');o['bil']=flag(o.sym,'BiSymmetry');o['hydro']=flag(o.disp,'Hydrochory')
rows=[]
def isl(name,x,y,minn=5):
    x=x.dropna(subset=[y]);k=x.groupby('island_id')[y].agg(['mean','size']);d=geo.join(k,how='inner');d=d[d['size']>=minn]
    if d['mean'].nunique()<3 or len(d)<40:return
    v=['li','la','ln']+PCS;X=sm.add_constant((d[v]-d[v].mean())/d[v].std(ddof=0));g=pd.factorize(d.spatial_block)[0]
    r=sm.GLM(d['mean'],X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':g});lo,hi=r.conf_int().loc['li']
    q=pd.qcut(d.distance_to_continent_km.rank(method='first'),4,labels=False);z=100*d['mean'].groupby(q).mean()
    rows.append([name,y,len(d),g.max()+1,d['size'].median(),r.params.li,lo,hi,z[0],z[3]])
L=o[o.leg]
isl('legumes, published species-level dispersal',L,'hydro')
isl('  same, hand-coded drift genera removed',L[~L.drift],'hydro')
for y in ['yellow','white','bil']:
    isl('legumes',L,y);isl('  non-drift legumes only',L[~L.drift],y);isl('  drift legumes only',L[L.drift],y,3)
    isl('non-legumes',o[~o.leg],y,20);isl('all native species',o,y,20)
R=pd.DataFrame(rows,columns='group outcome islands blocks median_scored log_odds lower upper nearest_pct farthest_pct'.split());R.round(4).to_csv(A.output_dir/'ISLAND.csv',index=False);print(R.round(2).to_string(index=False))
# species pool: genus is the resampling unit; genus-equal weighting removes the pull of large genera
S=L.drop_duplicates('acc');rng=np.random.default_rng(60);out=[]
def pool(name,s,key,y):
    s=s.dropna(subset=[y,key]);gm=s.groupby(['g',key])[y].agg(['mean','size']).reset_index()
    def f(z,wt):
        a,b=z[z[key].eq(1)],z[z[key].eq(0)]
        if a.empty or b.empty:return np.nan
        return 100*(np.average(a['mean'],weights=a['size'] if wt else None)-np.average(b['mean'],weights=b['size'] if wt else None))
    G=gm.g.unique();ix={g:np.flatnonzero(gm.g.eq(g)) for g in G}
    B=np.array([[f(z,1),f(z,0)] for z in (gm.iloc[np.concatenate([ix[g] for g in rng.choice(G,len(G))])] for _ in range(2000))])
    for k,wt in enumerate(['species-weighted','genus-equal']):out.append([name,y,wt,int(gm[gm[key].eq(1)]['size'].sum()),int(gm[gm[key].eq(1)].g.nunique()),int(gm[gm[key].eq(0)]['size'].sum()),int(gm[gm[key].eq(0)].g.nunique()),f(gm,1-k),*np.nanpercentile(B[:,k],[2.5,97.5])])
S=S.assign(d=S.drift.astype(float))
for y in ['yellow','white','bil']:
    pool('drift genera minus other',S,'d',y);pool('published hydrochory minus other',S,'hydro',y)
    pool('drift minus other, bilateral only',S[S.bil.eq(1)],'d',y) if y!='bil' else None
P=pd.DataFrame(out,columns='contrast outcome weighting n_sp_sea n_gen_sea n_sp_other n_gen_other diff_pp lower upper'.split());P.round(3).to_csv(A.output_dir/'SPECIES_POOL.csv',index=False);print(P.round(1).to_string(index=False))
print('yellow non-drift genera',S[S.yellow.eq(1)&~S.drift].g.value_counts().head(12).to_dict())
