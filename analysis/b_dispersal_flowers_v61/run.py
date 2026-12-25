"""v61: see PROTOCOL.md."""
import argparse,re
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','symmetry','traits','dispersal','v58-source','output-dir']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args();PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
src=A.v58_source.read_text();WF=set(re.search(r'WIND_FAMILIES=set\("""(.*?)"""',src,re.S).group(1).split());WG=set(re.search(r'WIND_GENERA=set\("(.*?)"',src).group(1).split())
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].drop_duplicates(['island_id','acc']).copy()
N=o.groupby('island_id').acc.nunique()
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
geo=m.join(c,how='inner').dropna().join(N.rename('N'));geo=geo[geo.area_km2.gt(0)&geo.analysis_regime.eq('tropical')&(geo.N>=50)]
geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
o=o[o.island_id.isin(geo.index)];o['g']=o.acc.str.split().str[0]
o=o[~o.wfam.isin(WF|{'Fabaceae'})&~o.g.isin(WG)]
j=pd.read_csv(A.dispersal,low_memory=False);one=lambda x:x.iloc[0] if x.nunique()==1 else None
js=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(one).dropna();jg=j.assign(g=j.Accepted_Name.str.split().str[0]).groupby('g').Seed_Dispersal_Category.agg(one).dropna()
t=pd.read_csv(A.traits,low_memory=False);t=t[t.trait_name.eq('flower_primary_color')&t.multistate.astype(str).eq('False')].drop_duplicates('accepted_species').set_index('accepted_species').normalized_value
w=pd.read_csv(A.symmetry,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species').raw_symmetry
look=lambda s:o.accepted_species.map(s).fillna(o.acc.map(s));flag=lambda x,v:x.eq(v).where(x.notna()).astype(float)
col,sym=look(t),look(w);o['bilateral']=flag(sym,'BiSymmetry');o['yellow']=flag(col,'yellow_orange');o['white']=flag(col,'white')
o['mode']=o.acc.map(js);o['mode_g']=o['mode'].fillna(o.g.map(jg))
isl=[];wi=[]
def island(name,d0):
    k=d0.groupby('island_id').v.agg(['mean','size']);d=geo.join(k,how='inner');d=d[d['size']>=5]
    v=['li','la','ln']+PCS;X=sm.add_constant((d[v]-d[v].mean())/d[v].std(ddof=0));g=pd.factorize(d.spatial_block)[0]
    r=sm.GLM(d['mean'],X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':g});lo,hi=r.conf_int().loc['li']
    q=pd.qcut(d.distance_to_continent_km.rank(method='first'),4,labels=False);z=100*d['mean'].groupby(q).mean();isl.append([name,len(d),g.max()+1,d['size'].median(),r.params.li,lo,hi,z[0],z[3]])
rng=np.random.default_rng(61)
def within(name,s,key,y):
    s=s.dropna(subset=[y,key]);k=s.groupby(['wfam',key])[y].agg(['mean','size']).unstack(key).dropna()
    if k.empty:return
    d=(k['mean'][1.]-k['mean'][0.]).to_numpy()*100;n1,n0=k['size'][1.].to_numpy(),k['size'][0.].to_numpy();W=n1*n0/(n1+n0)
    ix=rng.integers(0,len(d),(4000,len(d)));b=(d[ix]*W[ix]).sum(1)/W[ix].sum(1);lo,hi=np.percentile(b,[1.25,98.75])
    wi.append([name,y,len(d),int(n1.sum()),int(n0.sum()),(d*W).sum()/W.sum(),lo,hi]);return k
S=o.drop_duplicates('acc')
for lab,mc in [('species mode','mode'),('species or genus mode','mode_g')]:
    for md in ['Hydrochory','Zoochory']:
        o['v']=flag(o[mc],md);island(f'{md}, {lab}',o.dropna(subset=['v']))
        s=S.assign(k=flag(S[mc],md))
        for y in ['bilateral','yellow','white']:
            k=within(f'{md}, {lab}',s,'k',y)
            if lab=='species mode' and md=='Hydrochory' and y=='bilateral':K=k
# flora-level: replace each species' flower state by the mean of its mode
for y in ['bilateral','yellow']:
    e=S.dropna(subset=['mode',y]).groupby('mode')[y].mean();o['v']=o['mode'].map(e);x=o.dropna(subset=['v']);island(f'expected {y} from mode alone',x)
    o['v']=o[y];island(f'observed {y}',o.dropna(subset=['v']))
I=pd.DataFrame(isl,columns='test islands blocks median_scored log_odds lower upper nearest_pct farthest_pct'.split());P=pd.DataFrame(wi,columns='dispersal outcome families n_mode n_other diff_pp lower975 upper975'.split())
I.round(4).to_csv(A.output_dir/'ISLAND.csv',index=False);P.round(3).to_csv(A.output_dir/'WITHIN_FAMILY.csv',index=False)
print(I.round(2).to_string(index=False));print(P.round(1).to_string(index=False));print(K['size'].sort_values(1.,ascending=False).head(12))
h=S[S['mode'].eq('Hydrochory')];print('hydro species',len(h),h.wfam.value_counts().head(15).to_dict())
