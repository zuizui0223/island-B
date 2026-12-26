"""Outcome-blind global archive support, with no assumed geography."""
import re,sys
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v70'))
from exposure import norm,readcsv,tidy
p=Path(sys.argv[1]);out=p/'results';out.mkdir(exist_ok=True)
q=pd.read_csv(p/'network_interactions.txt',sep='\t',encoding='latin1',dtype=str)
assert {'id_network','id_network_aggreg','pollinatorfamily','pollinatorgenus','pollinatorspecies','plantfamily','plantgenus','plantspecies','identification_tot'}<=set(q.columns)
def binomial(g,s):
    g=norm(g);s=norm(s)
    return (g+' '+s).where(~s.str.contains(' ',na=False),s)
q['plant']=binomial(q.plantgenus,q.plantspecies);q['bee']=binomial(q.pollinatorgenus,q.pollinatorspecies)
q=q[q.pollinatorfamily.str.casefold().isin({'apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'})].copy()
b=readcsv(p/'bbtd.csv');b.columns=[tidy(c) for c in b.columns]
b['name']=norm(b.genus)+' '+norm(b.specificepithet)
b['itd']=pd.to_numeric(b.intertegulardistanceworkers,errors='coerce').combine_first(pd.to_numeric(b.intertegulardistancefemales,errors='coerce'))
b=b[b.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&b.itd.gt(0)&b.itd.lt(30)&b.intertegulardistancereferences.notna()&~norm(b.intertegulardistancereferences).isin(['','no information','unknown','na','nan'])]
b=b[['name','itd']].drop_duplicates();b=b[~b.name.duplicated(keep=False)].set_index('name').itd
q['size']=q.bee.isin(b.index)
q['fab']=q.plantfamily.str.casefold().eq('fabaceae')
q['target']=q.plantgenus.str.casefold().isin({'derris','aeschynomene','chamaecrista','canavalia','vigna','acacia','senna','crotalaria','inga','cynometra','ormosia','grona','clitoria','stylosanthes','macropsychanthus','sesbania','sindora','vachellia','centrosema','mimosa','brachypterum','entada','saraca','uraria','indigofera'})
print('GLOBAL_BEE_ROWS',len(q),'local_webs',q.id_network.nunique(),'aggregated_webs',q.id_network_aggreg.nunique(),'Fabaceae_rows',q.fab.sum(),flush=True)
rows=[]
for (aid,w),d in q.groupby(['id_network_aggreg','id_network']):
    all_bees=d.bee.nunique();n=d[d['size']].bee.nunique();f=d[d.fab]
    rows.append(dict(aggregate_id=aid,web=w,bee_taxa=all_bees,bbtd_matched=n,coverage=n/max(all_bees,1),plant_taxa=d.plant.nunique(),fabaceae_plant_taxa=f.plant.nunique(),fabaceae_genera=f.plantgenus.nunique(),target_genera=f[f.target].plantgenus.nunique(),target_genus_names='|'.join(sorted(set(f[f.target].plantgenus.dropna()))),network_size_gate=n>=5 and n/max(all_bees,1)>=.7 and d.plant.nunique()>=5))
v=pd.DataFrame(rows);v.to_csv(out/'GLOBAL_WEB_SUPPORT_UNLOCATED.csv',index=False)
print('GLOBAL_WEB_SUPPORT',len(v),'any_fab',int(v.fabaceae_genera.gt(0).sum()),'target',int(v.target_genera.gt(0).sum()),'target_and_size_gate',int((v.target_genera.gt(0)&v.network_size_gate).sum()),flush=True)
z=v[v.target_genera.gt(0)].groupby('aggregate_id').agg(webs=('web','nunique'),pass_size=('network_size_gate','sum'),target_genera=('target_genus_names',lambda x:'|'.join(sorted(set('|'.join(x).split('|')))))).reset_index()
z.to_csv(out/'TARGET_AGGREGATE_IDS.csv',index=False);print('TARGET_AGGREGATE_IDS\n'+z.to_string(index=False)[:16000],flush=True)
# No source locality is supplied by the interaction file. Explicitly stop before geography-dependent estimation.
print('GEOGRAPHY_GATE: pending source PDF mapping and original-site verification; no admitted tropical webs inferred from taxa.',flush=True)
