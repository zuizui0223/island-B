"""v59: native legume decline and a within-legume nodulation contrast along isolation."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
# Cercidoideae, Detarioideae, Dialioideae, Duparquetioideae, then non-nodulating Caesalpinioideae and early Papilionoideae
NON=set("""Bauhinia Phanera Lysiphyllum Schnella Cheniella Piliostigma Gigasiphon Cercis Tylosema Brenierea
Cynometra Intsia Hymenaea Sindora Crudia Afzelia Saraca Macrolobium Prioria Copaifera Tamarindus Peltogyne Brownea Anthonotha Neoapaloxylon Endertia Brachystegia Daniellia Leucostegane Barnebydendron Guibourtia Eperua Lysidice Detarium Scorodophloeus Baikiaea Berlinia Brodriguesia Brandzeia
Dialium Koompassia Baudouinia Storckiella Labichea Petalostylis Uittienia Kalappia Eligmocarpus Poeppigia Mendoravia Duparquetia
Senna Cassia Guilandina Caesalpinia Mezoneuron Biancaea Ticanto Libidibia Tara Erythrostemon Denisophytum Cenostigma Coulteria Moullava Pterolobium Hoffmannseggia Paubrasilia Haematoxylum Stuhlmannia Peltophorum Parkinsonia Schizolobium Delonix Colvillea Bussea Batesia Arcoa Tetrapterocarpon Gleditsia Gymnocladus Ceratonia Adenanthera
Cladrastis Styphnolobium Nissolia Vatairea Luetzelburgia Dipteryx Taralea Exostyles Zollernia""".split())
UNSURE=set("Mora Parkia Zapoteca Sympetalandra Tachigali Campsiandra Dimorphandra Humboldtia Pentaclethra Myroxylon Myrospermum Myrocarpus Vouacapoua Platysepalum Barbieria Grazielodendron Harpullia Talisia Salomonia Callichlamys".split())
DRIFT=set("Guilandina Caesalpinia Mezoneuron Intsia Cynometra Adenanthera Canavalia Mucuna Sophora Erythrina Vigna Derris Pongamia Dendrolobium Entada Abrus Inocarpus Ormocarpum Dalbergia Macropsychanthus Strongylodon".split())
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','output']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args()
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].drop_duplicates(['island_id','acc']).copy()
o['g']=o.acc.str.split().str[0];o['leg']=o.wfam.eq('Fabaceae')
o['cls']=np.where(~o.leg,'',np.where(o.g.isin(UNSURE),'unsure',np.where(o.g.isin(NON),'non','nod')))
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
geo=m.join(c,how='inner').dropna();geo=geo[geo.area_km2>0]
def table(x):
    k=x.groupby('island_id');t=pd.DataFrame({'N':k.size(),'leg':k.leg.sum(),'nod':x.cls.eq('nod').groupby(x.island_id).sum(),'non':x.cls.eq('non').groupby(x.island_id).sum()})
    d=geo.join(t,how='inner');d['li']=np.log10(d.distance_to_continent_km+1);d['la']=np.log10(d.area_km2);d['ln']=np.log10(d.N);return d
def fit(d,y,fam):
    v=['li','la','ln']+PCS;X=(d[v]-d[v].mean())/d[v].std(ddof=0)
    if d.analysis_regime.nunique()>1:X=X.join(pd.get_dummies(d.analysis_regime,drop_first=True).astype(float))
    X=sm.add_constant(X);g=pd.factorize(d.spatial_block)[0]
    M=sm.GLM(y,X,family=sm.families.Binomial()) if fam=='logit' else sm.OLS(100*y,X)
    r=M.fit(cov_type='cluster',cov_kwds={'groups':g});lo,hi=r.conf_int().loc['li'];return r.params.li,lo,hi,len(d),g.max()+1
out=[]
def add(name,reg,d,y,fam):
    e=fit(d,y,fam);out.append([name,reg,'log-odds' if fam=='logit' else 'pp',*e[3:],100*y.mean(),*e[:3]])
d=table(o);d=d[d.N>=50]
for reg in ['pooled','northern_high_latitude','northern_midlatitude','tropical','southern_extratropical']:
    s=d if reg=='pooled' else d[d.analysis_regime.eq(reg)];add('legume share of all native species',reg,s,s.leg/s.N,'ols')
t=d[d.analysis_regime.eq('tropical')]
for k in ['nod','non']:add(k+' legume share of flora','tropical',t,t[k]/t.N,'logit')
def within(name,x,min_leg=5,N=50):
    s=table(x);s=s[(s.N>=N)&s.analysis_regime.eq('tropical')&(s.nod+s['non']>=min_leg)];add(name,'tropical',s,s['non']/(s.nod+s['non']),'logit');return s
s=within('PRIMARY non-nodulating share within legumes',o)
within('10+ legumes',o,10)
within('sea-drifted genera removed',o[~(o.leg&o.g.isin(DRIFT))])
within('Senna removed',o[~o.g.eq('Senna')])
# post-result follow-up: sea-drifted genera (genus list fixed above, before any v59 estimate)
o['drift']=o.leg&o.g.isin(DRIFT)
f=t.join(o[o.leg].groupby('island_id').drift.agg(['sum','size']));f=f[f['size'].ge(5)]
add('POST-RESULT sea-drifted share within legumes','tropical',f,f['sum']/f['size'],'logit')
f=t.join(o.groupby('island_id').drift.sum()).fillna({'drift':0})
add('POST-RESULT sea-drifted legume share of flora','tropical',f,f.drift/f.N,'logit')
add('POST-RESULT other legume share of flora','tropical',f,(f.leg-f.drift)/f.N,'logit')
r=pd.DataFrame(out,columns='test region unit islands blocks mean_pct estimate lower upper'.split());r.round(4).to_csv(A.output,index=False);print(r.round(3).to_string(index=False))
q=pd.qcut(s.distance_to_continent_km.rank(method='first'),4,labels=False);print('median km',s.distance_to_continent_km.groupby(q).median().round().tolist(),'non share',(100*(s['non']/(s.nod+s['non'])).groupby(q).mean()).round(1).tolist(),'n nod',s.nod.groupby(q).mean().round(1).tolist(),'n non',s['non'].groupby(q).mean().round(1).tolist())
print('far quarter genera nod',o[o.cls.eq('nod')&o.island_id.isin(q[q==3].index)].g.value_counts().head(10).to_dict(),'non',o[o.cls.eq('non')&o.island_id.isin(q[q==3].index)].g.value_counts().head(8).to_dict())
