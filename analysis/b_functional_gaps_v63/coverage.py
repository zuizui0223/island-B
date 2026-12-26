"""v63 stage 1: count native species with complete numeric traits per island. No trait values are summarised."""
import argparse,re
from pathlib import Path
import pandas as pd
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','output']:ap.add_argument('--'+x,type=Path,required=True)
ap.add_argument('--diaz',type=Path,help='species mean trait table, xlsx or csv');ap.add_argument('--flower',type=Path,help='csv: accepted_species,length_mm')
A=ap.parse_args()
KEY={'height':r'^plant height','seed':r'^(diaspore|seed) mass','leaf_area':r'^leaf area','lma':r'^(lma|leaf mass per area)'}
SETS={'S2':['height','seed'],'S4':['height','seed','leaf_area','lma'],'F1':['flower'],'F3':['height','seed','flower']}
def has(frame,name,col):   # species with a positive numeric value
    v=pd.to_numeric(frame[col],errors='coerce');return set(frame.loc[v>0,name].astype(str).str.strip())
S={}
if A.diaz:
    d=pd.read_excel(A.diaz) if A.diaz.suffix.lower().startswith('.xls') else pd.read_csv(A.diaz,low_memory=False)
    name=[c for c in d if re.match(r'^species name',str(c),re.I)];assert name,'no species name column: %s'%list(d)
    for k,p in KEY.items():
        c=[c for c in d if re.match(p,str(c).strip(),re.I) and not re.search(r'\bn\.?o?\b|number|count',str(c),re.I)]
        assert len(c)==1,f'{k}: need one column, found {c}';S[k]=has(d,name[0],c[0])
if A.flower:S['flower']=has(pd.read_csv(A.flower),'accepted_species','length_mm')
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].drop_duplicates(['island_id','acc'])
for k,v in S.items():o[k]=o.acc.isin(v)|o.accepted_species.isin(v)
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']).drop_duplicates('island_id').set_index('island_id')
g=m.join(c,how='inner').dropna();rows=[];GATE={'northern_midlatitude':(100,20),'tropical':(40,15)}
for s,t in SETS.items():
    if not set(t)<=set(S):continue
    k=o[t].all(axis=1).groupby(o.island_id).agg(['sum','size']);k['cov']=k['sum']/k['size'];d=g.join(k,how='inner')
    for r,(ni,nb) in GATE.items():
        x=d[d.analysis_regime.eq(r)&(d['size']>=50)];u=x[(x['sum']>=50)&(x['cov']>=.5)];q=pd.qcut(x.distance_to_continent_km.rank(method='first'),4,labels=False);z=x['cov'].groupby(q).median()
        rows.append([s,r,len(x),(x['sum']>=50).sum(),len(u),u.spatial_block.nunique(),100*x['cov'].median(),100*z[0],100*z[3],len(u)>=ni and u.spatial_block.nunique()>=nb])
R=pd.DataFrame(rows,columns='set region islands_50_native islands_50_scored usable usable_blocks median_coverage_pct nearest_pct farthest_pct gate_pass'.split());R.round(2).to_csv(A.output,index=False);print(R.round(1).to_string(index=False))
