"""v63 stage 2 support: islands, pools and coverage. Outcome-blind."""
import argparse,json,pickle,re
from pathlib import Path
import numpy as np,pandas as pd,pyreadr
from shapely.geometry import shape,Point
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','diaz','wcvp','wgsrpd','output','support']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args()
ISLAND_L3=set("""AZO BAL BER CNY COR CVI CYP FAR FOR GRB GRC_X ICE IRE JAP JNS KRI KUR MDR NFL SAR SIC SEL SVA TAI HAI OGA KZN NNS SAK MAL BOR JAW SUM SUL PHI NWG MOL LSI CKI XMS SRL MDV LDV AND NCB BAH CUB DOM HAI_X JAM LEE PUE TCI VNA WIN CAY SWC ARU NLA TRT GAL HAW MRN CRL MRS WAK NZN NZS TAS FIJ SAM TON VAN SOL BIS NWC NFK LHN CTM KEG SGE FAL TDC ASC STH SEY MAU REU ROD MDG COM ALD CGS MCI AMS CPP_X GGI SOC SCI TUA TUB MRQ COO EAS JNF DSV GNL ALU MXI HMD MAQ BOU PIT LIN PHX GIL NUE TOK TUV WAL HBI NRU CRI PCI VCT PAL ROC SCZ SVA MCS HOW TVL KER""".split())
D=pd.read_excel(A.diaz);T={'height':'Plant height (m)','seed':'Diaspore mass (mg)','leaf_area':'Leaf area (mm2)','lma':'LMA (g/m2)'}
nm=D['Species name standardized against TPL'].astype(str).str.strip();tr=pd.DataFrame({k:pd.to_numeric(D[v],errors='coerce') for k,v in T.items()}).set_index(nm);tr=tr.where(tr>0)
rec=pd.DataFrame({k:pd.to_numeric(D[v.rsplit(' (',1)[0]+' (n.o.)'],errors='coerce') for k,v in T.items()}).set_index(nm)
R=str(A.wcvp)+'/data/';n=pyreadr.read_r(R+'wcvp_names.rda');n=n[list(n)[0]];n=n[n.taxon_rank.eq('Species')&n.accepted_plant_name_id.notna()]
acc=n[n.taxon_status.eq('Accepted')];an=acc.drop_duplicates('plant_name_id').set_index('plant_name_id').taxon_name
a1=acc.drop_duplicates('taxon_name',keep=False).set_index('taxon_name').accepted_plant_name_id
s=n[~n.taxon_name.isin(acc.taxon_name)].groupby('taxon_name').accepted_plant_name_id.agg(['nunique','first']);s=s[s['nunique'].eq(1)]['first']
u=tr.index.to_series();pid=u.map(a1).fillna(u.map(s));name=pid.map(an);k=name.notna().to_numpy()
exact=(name==u).to_numpy()
tr=tr[k].assign(sp=name[k].to_numpy(),e=exact[k]).sort_values('e',ascending=False).drop_duplicates('sp').set_index('sp').drop(columns='e')
rec=rec[k].assign(sp=name[k].to_numpy(),e=exact[k]).sort_values('e',ascending=False).drop_duplicates('sp').set_index('sp').drop(columns='e')
d=pyreadr.read_r(R+'wcvp_distributions.rda');d=d[list(d)[0]];f=lambda c:d[c].astype(float).eq(0)
d=d[f('introduced')&f('extinct')&f('location_doubtful')].dropna(subset=['area_code_l3']);d['sp']=d.plant_name_id.map(an);d=d.dropna(subset=['sp']).drop_duplicates(['sp','area_code_l3'])
flora=d.groupby('area_code_l3').sp.agg(set);rng=d.groupby('sp').area_code_l3.nunique()
F=json.load(open(str(A.wgsrpd)+'/geojson/level3.geojson'))['features'];C=[(x['properties']['LEVEL3_COD'],shape(x['geometry']).buffer(0)) for x in F];C=[(c,g) for c,g in C if c not in ISLAND_L3 and c in flora.index]
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].drop_duplicates(['island_id','acc'])
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
g=pd.read_csv(A.geography).drop_duplicates('island_id').set_index('island_id')[['distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4']]
m=m.join(g,how='inner').dropna();m=m[m.analysis_regime.eq('northern_midlatitude')]
S=o[o.island_id.isin(m.index)].groupby('island_id').acc.agg(set);S=S[S.map(len)>=50];m=m.loc[S.index]
def near(x,y):
    q=Point(x,y);v=sorted((min(q.distance(z),Point(x-360,y).distance(z),Point(x+360,y).distance(z)),c) for c,z in C);return [c for _,c in v[:5]]
m['near']=[near(x,y) for x,y in zip(m.island_longitude,m.island_latitude)];m['area1']=m.near.str[0]
rows=[];keep={}
cache={}
def pool(codes):
    if codes not in cache:cache[codes]=set().union(*[flora[c] for c in codes])
    return cache[codes]
for ss,cols in [('S4',list(T)),('S2',['height','seed'])]:
    full=set(tr.index[tr[cols].notna().all(axis=1)])
    for pp in ['P5','P1']:
        ok=[]
        for i,r in m.iterrows():
            a=S[i];x=a&full
            if len(x)<50 or len(x)/len(a)<.5:continue
            p=pool(tuple(sorted(r.near)) if pp=='P5' else (r.area1,));y=p&full;ci,cp=len(x)/len(a),len(y)/len(p)
            if len(y)>=100 and max(ci,cp)/min(ci,cp)<=1.25:ok.append((i,ci,cp))
        z=m.loc[[q[0] for q in ok]];rows.append([ss,pp,len(ok),z.spatial_block.nunique(),z.area1.nunique(),np.median([q[1] for q in ok]) if ok else None,np.median([q[2] for q in ok]) if ok else None,len(ok)>=100 and z.spatial_block.nunique()>=20]);keep[ss,pp]=ok
Q=pd.DataFrame(rows,columns='set pool islands blocks nearest_areas island_coverage pool_coverage pass'.split());Q.round(3).to_csv(A.support,index=False);print(Q.round(2).to_string(index=False))
print('nearest areas',m.area1.value_counts().head(20).to_dict())
pickle.dump(dict(traits=tr,rec=rec,rng=rng,flora=flora,meta=m,sets=S,keep=keep,support=Q),open(A.output,'wb'))
