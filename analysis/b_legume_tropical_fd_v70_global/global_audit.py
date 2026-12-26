"""Outcome-blind global archive support, with no assumed geography."""
import re,sys
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v70'))
from exposure import norm,readcsv,tidy,size_table
p=Path(sys.argv[1]);out=p/'results';out.mkdir(exist_ok=True)
q=pd.read_csv(p/'network_interactions.txt',sep='\t',encoding='latin1',dtype=str)
assert {'id_network','id_network_aggreg','pollinatorfamily','pollinatorgenus','pollinatorspecies','plantfamily','plantgenus','plantspecies','identification_tot'}<=set(q.columns)
def binomial(g,s):
    g=norm(g);s=norm(s)
    return pd.Series([v if str(v).startswith(str(k)+' ') else str(k)+' '+str(v) for k,v in zip(g,s)],index=g.index,dtype='string')
q['plant']=binomial(q.plantgenus,q.plantspecies);q['bee']=binomial(q.pollinatorgenus,q.pollinatorspecies)
q=q[q.pollinatorfamily.str.casefold().isin({'apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'})].copy()
b=readcsv(p/'bbtd.csv');b.columns=[tidy(c) for c in b.columns]
b['name']=norm(b.genus)+' '+norm(b.specificepithet)
b['itd']=pd.to_numeric(b.intertegulardistanceworkers,errors='coerce').combine_first(pd.to_numeric(b.intertegulardistancefemales,errors='coerce'))
b=b[b.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&b.itd.gt(0)&b.itd.lt(30)&b.intertegulardistancereferences.notna()&~norm(b.intertegulardistancereferences).isin(['','no information','unknown','na','nan'])]
b=b[['name','itd']].drop_duplicates();b=b[~b.name.duplicated(keep=False)].set_index('name').itd
bbtd=b.copy(); b=b.combine_first(size_table(p));print('GLOBAL_MEASURED_SIZE_UNION',len(b),flush=True)
q['size']=q.bee.isin(b.index);q['size_bbtd']=q.bee.isin(bbtd.index)
q['fab']=q.plantfamily.str.casefold().eq('fabaceae')
q['target']=q.plantgenus.str.casefold().isin({'derris','aeschynomene','chamaecrista','canavalia','vigna','acacia','senna','crotalaria','inga','cynometra','ormosia','grona','clitoria','stylosanthes','macropsychanthus','sesbania','sindora','vachellia','centrosema','mimosa','brachypterum','entada','saraca','uraria','indigofera'})
print('GLOBAL_BEE_ROWS',len(q),'local_webs',q.id_network.nunique(),'aggregated_webs',q.id_network_aggreg.nunique(),'Fabaceae_rows',q.fab.sum(),flush=True)
rows=[]
for (aid,w),d in q.groupby(['id_network_aggreg','id_network']):
    all_bees=d.bee.nunique();n=d[d['size']].bee.nunique();f=d[d.fab]
    rows.append(dict(aggregate_id=aid,web=w,bee_taxa=all_bees,bbtd_matched=d[d.size_bbtd].bee.nunique(),union_matched=n,coverage=n/max(all_bees,1),plant_taxa=d.plant.nunique(),fabaceae_plant_taxa=f.plant.nunique(),fabaceae_genera=f.plantgenus.nunique(),target_genera=f[f.target].plantgenus.nunique(),target_genus_names='|'.join(sorted(set(f[f.target].plantgenus.dropna()))),network_size_gate=n>=5 and n/max(all_bees,1)>=.7 and d.plant.nunique()>=5))
v=pd.DataFrame(rows);v.to_csv(out/'GLOBAL_WEB_SUPPORT_UNLOCATED.csv',index=False)
v[v.target_genera.gt(0)].sort_values('coverage',ascending=False).head(20).to_csv(out/'TOP_TARGET_COVERAGE.csv',index=False)
print('TOP_TARGET_COVERAGE\n'+v[v.target_genera.gt(0)].sort_values('coverage',ascending=False).head(20).to_string(index=False),flush=True)
w=set(v[v.target_genera.gt(0)].web)
missing=q[q.id_network.isin(w)&~q['size']].copy()
missing=missing[missing.bee.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&~missing.bee.str.contains(r'\b(?:sp|aff|cf|indet|unknown)\b',regex=True,na=False)]
m=missing.groupby('bee').agg(webs=('id_network','nunique'),aggregate_sources=('id_network_aggreg','nunique'),rows=('plant','size')).sort_values(['webs','aggregate_sources'],ascending=False)
m.to_csv(out/'MISSING_BEE_ITD_PRIORITY.csv')
print('MISSING_BEE_ITD',len(m),flush=True);print(m.head(25).to_string(),flush=True)
print('GLOBAL_WEB_SUPPORT',len(v),'any_fab',int(v.fabaceae_genera.gt(0).sum()),'target',int(v.target_genera.gt(0).sum()),'target_and_size_gate',int((v.target_genera.gt(0)&v.network_size_gate).sum()),flush=True)
z=v[v.target_genera.gt(0)].groupby('aggregate_id').agg(webs=('web','nunique'),pass_size=('network_size_gate','sum'),target_genera=('target_genus_names',lambda x:'|'.join(sorted(set('|'.join(x).split('|')))))).reset_index()
z.to_csv(out/'TARGET_AGGREGATE_IDS.csv',index=False);print('TARGET_AGGREGATE_IDS\n'+z.to_string(index=False)[:16000],flush=True)
# No source locality is supplied by the interaction file. Explicitly stop before geography-dependent estimation.
print('GEOGRAPHY_GATE: pending source PDF mapping and original-site verification; no admitted tropical webs inferred from taxa.',flush=True)
