"""v58: legume share and bilateral-flower share along island isolation (exploratory).

Public inputs live in zuizui0223/island (see README). With --status, records are first
restricted to origin_status == native; that file is private, keep it and row data local.
Only regional aggregates are written.
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm

WIND_FAMILIES=set("""Poaceae Cyperaceae Juncaceae Restionaceae Typhaceae Betulaceae Fagaceae Juglandaceae Myricaceae
Casuarinaceae Urticaceae Cannabaceae Ulmaceae Moraceae Amaranthaceae Chenopodiaceae Potamogetonaceae Zosteraceae
Cymodoceaceae Posidoniaceae Ruppiaceae Haloragaceae Ceratophyllaceae Juncaginaceae Centrolepidaceae Joinvilleaceae
Flagellariaceae Nothofagaceae Platanaceae""".split())
WIND_GENERA=set("Plantago Rumex Artemisia Ambrosia Xanthium Mercurialis Acalypha Ricinus Thalictrum Callitriche Littorella Hippuris Macaranga Mallotus Coprosma Dodonaea Fraxinus Empetrum".split())
PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
REGIONS=['northern_high_latitude','northern_midlatitude','tropical','southern_extratropical']

def load(args):
    o=pd.read_csv(args.occurrence,usecols=['island_id','species']).drop_duplicates()
    if args.status:
        s=pd.read_csv(args.status,usecols=['island_id','accepted_species',args.status_column]).drop_duplicates()
        s=s[s[args.status_column].eq('native')]
        o=s[['island_id','accepted_species']].rename(columns={'accepted_species':'species'}).drop_duplicates()
    w=pd.read_csv(args.symmetry,low_memory=False)
    fam=w.drop_duplicates('genus').set_index('genus').family
    w=w[w.raw_symmetry.isin(['BiSymmetry','RadSymmetry'])].assign(z=lambda x:x.raw_symmetry.eq('BiSymmetry').astype(float))
    sp=w.groupby('accepted_species').z.mean(); sp=sp[sp.isin([0,1])]
    g=w.groupby('genus').z.mean(); g=g[g.isin([0,1])]
    o['genus']=o.species.str.split().str[0]; o['family']=o.genus.map(fam); o=o.dropna(subset=['family'])
    o['z']=o.species.map(sp).fillna(o.genus.map(g))
    o['wind']=o.family.isin(WIND_FAMILIES)|o.genus.isin(WIND_GENERA)
    o['legume']=o.family.eq('Fabaceae')
    m=pd.read_csv(args.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    c=pd.read_csv(args.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
    return o,m.join(c,how='inner')

def shares(o):
    """Island-level fractions; every denominator is species, never records."""
    k=o.groupby('island_id'); out=pd.DataFrame({'n':k.size(),'legume_all':k.legume.mean()})
    a=o[~o.wind]; out['n_animal']=a.groupby('island_id').size(); out['legume_animal']=a.groupby('island_id').legume.mean()
    t=a.dropna(subset=['z']).copy(); K=t.groupby('island_id'); out['n_scored']=K.size()
    t['bl']=t.z*t.legume; t['bo']=t.z*(~t.legume); t['orchid']=t.z*t.family.eq('Orchidaceae'); t['mint']=t.z*t.family.isin(['Lamiaceae','Orobanchaceae','Plantaginaceae','Scrophulariaceae','Verbenaceae','Acanthaceae'])
    t['aster']=t.z*t.family.eq('Asteraceae'); t['other']=t.bo-t.orchid-t.mint-t.aster
    for new,col in [('bilateral','z'),('bilateral_legume','bl'),('bilateral_nonlegume','bo'),('bilateral_orchid','orchid'),('bilateral_lamiales','mint'),('bilateral_aster','aster'),('bilateral_rest','other')]:
        out[new]=t.groupby('island_id')[col].mean()
    n=t[~t.legume]; out['bilateral_among_nonlegumes']=n.groupby('island_id').z.mean()
    return out

def fit(s,y):
    """Percentage-point change per 1 SD log10 isolation; region intercepts, block-clustered."""
    s=s.dropna(subset=[y]+PCS).copy()
    v=['li','la','ln']+PCS
    X=(s[v]-s[v].mean())/s[v].std(ddof=0)
    if s.analysis_regime.nunique()>1: X=X.join(pd.get_dummies(s.analysis_regime,drop_first=True).astype(float))
    X=sm.add_constant(X)
    g=pd.factorize(s.spatial_block)[0]
    r=sm.OLS(100*s[y],X).fit(cov_type='cluster',cov_kwds={'groups':g},use_t=True)
    lo,hi=r.conf_int().loc['li']
    return dict(islands=len(s),blocks=int(g.max()+1),mean_pct=100*s[y].mean(),estimate_pp=r.params['li'],lower=lo,upper=hi)

def main(args):
    o,geo=load(args); d=geo.join(shares(o),how='inner')
    d=d[(d.n_scored>=args.min_species)&(d.area_km2>0)&d.distance_to_continent_km.ge(0)]
    d['li']=np.log10(d.distance_to_continent_km+1); d['la']=np.log10(d.area_km2); d['ln']=np.log10(d.n)
    ys=[c for c in d if c.startswith(('legume','bilateral'))]; rows=[]
    for reg in ['pooled']+REGIONS:
        s=d if reg=='pooled' else d[d.analysis_regime.eq(reg)]
        if len(s)<40 or s.spatial_block.nunique()<10: continue
        q=pd.qcut(s.distance_to_continent_km.rank(method='first'),4,labels=False)
        for y in ys:
            m=100*s[y].groupby(q).mean()
            rows.append(dict(region=reg,outcome=y,**fit(s,y),nearest_quarter=m[0],farthest_quarter=m[3]))
    r=pd.DataFrame(rows); p=r.set_index(['region','outcome']).estimate_pp
    for reg in r.region.unique():   # legume + non-legume contributions must add to the total
        assert abs(p[reg,'bilateral']-p[reg,'bilateral_legume']-p[reg,'bilateral_nonlegume'])<1e-8
    r.round(5).to_csv(args.output,index=False); print(r.round(2).to_string(index=False))

if __name__=='__main__':
    a=argparse.ArgumentParser()
    for x in ['occurrence','symmetry','geography','islands','output']: a.add_argument('--'+x,type=Path,required=True)
    a.add_argument('--status',type=Path); a.add_argument('--status-column',default='origin_status'); a.add_argument('--min-species',type=int,default=30)
    main(a.parse_args())
