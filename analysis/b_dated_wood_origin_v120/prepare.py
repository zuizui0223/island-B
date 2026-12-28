"""Reconstruct public roster and return ephemeral WCVP/GIFT tables."""
import json
import numpy as np
import pandas as pd
from shapely.geometry import shape, Point
from shapely.ops import nearest_points
from shapely.affinity import translate
from pathlib import Path

J={**{k:'NZ' for k in ('NZN','NZS','CTM','ATP','KER')},**{k:'MASC' for k in ('MAU','REU','ROD')},**{k:'OGASA' for k in ('OGA','KZN','MCS')}}
GY=set('Pinaceae Cupressaceae Taxaceae Podocarpaceae Araucariaceae Cycadaceae Zamiaceae Ginkgoaceae Gnetaceae Ephedraceae Welwitschiaceae Sciadopityaceae'.split())
def canon(s):
    return ' '.join(str(s).replace('_',' ').split()).lower()
def hav(a,b,c,d):
    a,b,c,d=np.radians([a,b,c,d]);return float(12742*np.arcsin(np.sqrt(np.clip(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2,0,1))))
def build(args):
    d=pd.read_pickle(args.pre+'_wd.pkl');A=pd.read_pickle(args.pre+'_arch.pkl')
    d=d[~d.family.isin(GY)].copy()
    d['sp']=d.taxon_name.map(canon);d=d[d.sp.str.count(' ').eq(1)]
    # Exclude conflicting accepted IDs for a normalized binomial.
    d=d[d.sp.map(d.groupby('sp').plant_name_id.nunique()).eq(1)].copy()
    d['k']=d.area_code_l3.replace(J)
    nu=d.groupby('sp').k.nunique();home=d.groupby('sp').k.first()
    q=d.drop_duplicates('sp').set_index('sp')
    L=q.lifeform_description.fillna('').str.lower()
    wd=pd.Series(np.where(L.str.contains('tree|shrub')&~L.str.contains('subshrub'),1.,np.where(L.ne('')&~L.str.contains('tree|shrub|liana|climb'),0.,np.nan)),index=q.index)
    strict=wd.where(wd.eq(1)|L.str.contains('herb'))
    geo=pd.read_csv(args.geo).drop_duplicates('entity_ID');s=pd.read_csv(args.isl).drop_duplicates();s['sp']=s.work_species.map(canon)
    for col in ('latitude','longitude','age_MA'):geo[col]=pd.to_numeric(geo[col],errors='coerce')
    features=json.load(open(args.wgs))['features']
    polys={str({k.upper():v for k,v in f['properties'].items()}['LEVEL3_COD']):shape(f['geometry']).buffer(0).simplify(.025) for f in features}
    # No forced mapping to island polygons: nearest among all units, then reject continental assignment.
    def locate(row):
        if not np.isfinite(row.latitude) or not np.isfinite(row.longitude):return None,np.nan
        pts=[Point(row.longitude+x,row.latitude) for x in (-360,0,360)]
        best=(float('inf'),None)
        for k,g in polys.items():
            if g.is_empty:continue
            p=min(pts,key=g.distance)
            a,b=nearest_points(p,g)
            h=hav(a.y,a.x,b.y,b.x)
            if h<best[0]:best=(h,k)
        return best[1],best[0]
    vals=[locate(row) for row in geo.itertuples()]
    geo['l3']=[v[0] for v in vals];geo['join_km']=[v[1] for v in vals]
    geo['u']=geo.l3.replace(J)
    eligible=geo[geo.l3.isin(A.index)&geo.join_km.le(150)].copy()
    atoll=set(s.sp[s.entity_ID.isin(geo.entity_ID[geo.geology.eq('atoll')])])
    s=s.merge(eligible[['entity_ID','u']],on='entity_ID')
    eligible_rows=len(s)
    s=s[s.sp.isin(q.index)].drop_duplicates(['u','sp']).copy()
    s['end']=s.sp.map(nu).eq(1)&s.sp.map(home).eq(s.u)
    # Endemic means native to one grouped WGSRPD unit in WCVP.
    c=d[d.cont].copy();c['wide']=c.sp.map(nu).gt(1)
    a=A.assign(u=A.index.to_series().replace(J))
    src={u:set(z.sort_values('area').src.iloc[-1].split('|')) for u,z in a.groupby('u')}
    pool={u:c[c.l2.isin(src[u])].drop_duplicates('sp') for u in s.u.unique()}
    at=a.groupby('u').agg(km=('km','min'),area=('area','sum'))
    reg=d[d.area_code_l3.isin(A.index)].groupby('k').l2.first()
    ages=eligible.groupby('u').age_MA.agg(['max','count','size'])
    ages=ages['max'].where(ages['count'].eq(ages['size'])&ages['max'].gt(0))
    sf=q.family.isin('Amaranthaceae Plumbaginaceae Aizoaceae Frankeniaceae Rhizophoraceae Zosteraceae Cymodoceaceae Ruppiaceae Posidoniaceae'.split())
    wet=L.str.contains('hydro|helo')|q.family.isin('Potamogetonaceae Hydrocharitaceae Nymphaeaceae Typhaceae Juncaginaceae Alismataceae Haloragaceae'.split())
    K=~(q.index.isin(atoll)|q['mode'].eq('Hydrochory')|sf|wet)
    gm=wd.reindex(c.sp.unique()).dropna().groupby(q.genus).agg(['mean','size'])
    audit=dict(public_oceanic_entities=len(geo),mapped_island_entities=len(eligible),matched_archipelagos=int(s.u.nunique()),native_rows_before_wcvp=eligible_rows,native_species_archipelago_rows=len(s),exact_212_count=bool(len(geo)==212),roster_identity='not demonstrated: reconstructed public-data panel',geometry_join_cap_km=150,continental_species=int(c.sp.nunique()),complete_geological_age_archipelagos=int(ages.notna().sum()))
    return dict(d=d,s=s,c=c,q=q,wd=wd,strict=strict,K=K,pool=pool,at=at,reg=reg,ages=ages,gm=gm,audit=audit)
