"""Extract archived estimates only; run with owner result files in private_inputs."""
from pathlib import Path
import csv, gzip, json
ROOT=Path(__file__).resolve().parents[2]
DEST=Path(__file__).resolve().parent
def read(p, key='results'):
    with gzip.open(ROOT/'private_inputs'/p, 'rt') as f: return json.load(f)[key]
rows=[]
def take(fig, panel, version, models, model, predictor, outcomes, family='coefficients'):
    m=models[model]; assert m['status']=='fit', (model,m['status'])
    support=m['support']; co=m[family][predictor]
    for key,label in outcomes:
        c=co[key]; b,g=c['block'],c['genus']
        rows.append(dict(figure=fig,panel=panel,version=version,model=model,predictor=predictor,outcome=key,label=label,beta=c['beta'],arch_lo=b[0],arch_hi=b[1],genus_lo=g[0],genus_hi=g[1],units=support.get('rows',support.get('units')),islands=support['islands'],archipelagos=support['blocks']))
a=read('restore_v211/v211_owner/geometry_results.json.gz')
for pred,panel in [('frag250','Terrain fragmentation'),('climate_heterogeneity','Climate heterogeneity'),('outer_gap','External isolation'),('nearest_island','Nearest-island distance')]:
    take(1,panel,211,a,'oceanic/log_strict/climate_res/frag250',pred,[('log_strict','Strict endemic richness'),('climate_res','Climate separation'),('log_strict_minus_climate_res','Endemic minus climate')])
b=read('restore_v212/v212_owner/direct_relative_results.json.gz')
take(2,'a. Fragmentation: same species',212,b,'m2/all/climate_res/fit','fragment',[('log_strict','Strict endemic richness'),('climate_res','Climate separation'),('guild','Visitor guild separation'),('log_strict_minus_climate_res','Endemic minus climate'),('log_strict_minus_guild','Endemic minus guild')])
c=read('v216_owner/macro216.json.gz')
for scale,status,panel in [('within','strict_geo','b. Nonfocal FD: within island'),('between','disjoint_geo','c. Nonfocal FD: between islands')]:
    take(2,panel,216,c,f'expanded/m2/all/{scale}/{status}/color_symmetry/full','fd',[(status,'Both strictly endemic' if scale=='within' else 'Range disjunction'),('color_symmetry','Flower color / symmetry'),('guild','Visitor guild separation'),(status+'_minus_guild','Geographic minus guild')])
d=read('v228_owner/result228.json.gz','models')
for fit,out in [('reduced',[('clim_res_BM','Climate BM contrast'),('guild_BM','Observed guild BM contrast')]),('opportunity',[('guild_excess_BM','Guild excess over opportunity')])]:
    take(2,'d. Nonfocal FD: oceanic within island',228,d,f'pooled/GBOTB/near20/oceanic/within/degree2/BM/{fit}','fd',out,'coef')
e=read('v230_owner/result230.json.gz','models')
for scale,panel in [('within','a. Within island: strict endemics'),('between','b. Between islands: separate endemics')]:
    outcomes=[('guild_tv','Broad guild turnover'),('within','Within-guild trait disparity'),('within_excess','Trait disparity above null')]
    if scale=='between':outcomes.append(('delta_guild_tv_within','Guild minus trait disparity'))
    take(3,panel,230,e,f'pooled/body_wing/all/near20/{scale}/degree2/endemic','geo_status',outcomes,'coef')
# Ensure every difference is computed on the same response carrier, not a difference of CIs.
for panel in {r['panel'] for r in rows if r['figure']==1}:
    p=[r for r in rows if r['figure']==1 and r['panel']==panel]
    assert abs(p[0]['beta']-p[1]['beta']-p[2]['beta'])<1e-9
for r in rows:
    assert r['arch_lo']<=r['beta']<=r['arch_hi'] and r['genus_lo']<=r['beta']<=r['genus_hi']
with (DEST/'figure_data.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
print(f'{len(rows)} archived effect estimates extracted')
