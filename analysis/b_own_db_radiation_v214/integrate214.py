"""Source-specific ecological evidence and deduplicated named whole-network edges.
Anonymous visitor identities are never shared across studies/islands.
Only positive observed visits, and exact native-flora joins."""
import pathlib,sys,json,re,zipfile,hashlib
import pandas as pd
from restore214 import P,O,K,native,ident
G={'bee':'non_bombus_bees','fly':'diptera','hoverfly':'diptera','beetle':'beetle','wasp':'nonbee_hymenoptera','butterfly':'lepidoptera','moth':'lepidoptera','Lep':'lepidoptera','bird':'flower_visiting_birds'}
NAMES=re.compile(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
def named(s):
 return bool(NAMES.fullmatch(s)) and s.split()[1] not in ('sp','spp','indet','unknown','cf','aff')
def unpack(z,s):
 return z.open(next(n for n in z.namelist() if n.endswith('/'+s) and '__MACOSX' not in n))
def run():
 n=native(P);l=pd.read_csv(O/'base_edges.csv.gz',keep_default_na=False);reg=json.loads((O/'base_registry.json').read_text())
 # Retain actual new whole-guild v213 release; never mix bee-only surveys.
 b=pd.read_csv(P/'restore_v213/whole_edges.csv.gz',keep_default_na=False)
 l=pd.concat([l,b[l.columns]],ignore_index=True).drop_duplicates(K)
 old=len(l)
 old_reg=pd.concat([pd.DataFrame(reg.items(),columns=['visitor_key','guild']),l[['visitor_key','guild']]]).drop_duplicates()
 old_reg=old_reg[old_reg.guild.ne('unresolved')];old_reg=old_reg[~old_reg.visitor_key.duplicated(keep=False)].set_index('visitor_key').guild.to_dict()
 geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').set_index('geo_entity').island_id
 places={'Mauritius':'Mauritius','Seychelles':'Mahe'}
 gal={'Fernandina':'Fernandina','Pinta':'Pinta','San_Cristobal':'San Cristóbal','Santa_Cruz':'Santa Cruz, Galapagos','Santiago':'Santiago, Galapagos'}
 # Mauritius and Mahé site point-in-GSHHG verified for all 8 sites.
 # Galapagos explicit island name matched; Pinta coordinate has a sign discrepancy and is NOT used.
 z=zipfile.ZipFile(P/'v214_retry/figshare_shared_file.zip')
 raw=pd.read_csv(unpack(z,'Raw_interaction_data_August06 correctedLGC.csv'),low_memory=False)
 d=raw[raw.Country.isin(['Mauritius','Seychelles','Ecuador(Galapagos)'])&raw.network_type.eq('All visitors')].copy()
 d['place']=[places.get(c,gal.get(s)) for c,s in zip(d.Country,d.Site)]
 d['island_id']=d.place.map(geo);assert d.island_id.notna().all()
 d['species']=d['Plant.stand'].fillna('').str.strip()
 d['label']=d.FV_Slname.fillna('').str.strip()
 d['guild']=d.Visitor_type.map(G).fillna('unresolved')
 d.loc[d.label.str.startswith('Bombus ')&d.Visitor_type.eq('bee'),'guild']='bombus'
 d=d[pd.to_numeric(d['Visitation.frequency.original'],errors='coerce').gt(0)&d.label.ne('')].copy()
 d['is_named']=d.label.map(named)
 d['visitor_key']=[ident('visitor',s) if flag else ident('Jefferys2026_local',i+'|'+study+'|'+s) for s,flag,i,study in zip(d.label,d.is_named,d.island_id,d.Study)]
 d['plant_key']=d.species.map(lambda s:ident('plant',s));d['study']=d.Study.map(lambda s:ident('reference','Jefferys2026:'+s));d['provider']=ident('provider','Jefferys2026')
 d['relation']='flower_visit';d['plant_genus']=d.species.str.split().str[0]
 q=d.merge(n,on=['island_id','species'],validate='many_to_one')
 orig=q.visitor_key.map(old_reg);conf=orig.notna()&q.guild.ne('unresolved')&q.guild.ne(orig)
 q.loc[conf,'guild']='unresolved';q.loc[orig.notna()&~conf,'guild']=orig
 disagree=q[['visitor_key','guild']].drop_duplicates();disagree=disagree[disagree.guild.ne('unresolved')];bad=set(disagree[disagree.visitor_key.duplicated(False)].visitor_key)
 q.loc[q.visitor_key.isin(bad),'guild']='unresolved'
 # Deduplicate named positives; source local codes kept separately, no cross-study species richness.
 namedq=q[q.is_named&q.guild.ne('unresolved')].drop_duplicates(K)
 adds=namedq.merge(l[K].assign(existing=True),on=K,how='left');adds=adds[adds.existing.isna()][l.columns]
 full=pd.concat([l,adds],ignore_index=True).drop_duplicates(K)
 regq=pd.concat([pd.DataFrame(old_reg.items(),columns=['visitor_key','guild']),full[['visitor_key','guild']]]).drop_duplicates()
 regq=regq[regq.guild.ne('unresolved')];regq=regq[~regq.visitor_key.duplicated(False)].set_index('visitor_key').guild.to_dict()
 full.to_csv(O/'named214.csv.gz',index=False);(O/'registry214.json').write_text(json.dumps(regq))
 # Source-local whole survey profiles including codes. Preserve separate study scope.
 loc=q[['island_id','species','genus','visitor_key','label','guild','study','is_named','Country','Netcode']].drop_duplicates()
 loc.to_csv(O/'tropical_local.csv.gz',index=False)
 adds.to_csv(O/'new_named214.csv.gz',index=False)
 # Ant-only data: keep only in receipt and separate owner table, not added to full-guild core.
 az=zipfile.ZipFile(P/'v214_sources2/galapagos_ants/source.zip');ant=[]
 for stem,place in [('fernandina','Fernandina'),('pinta','Pinta'),('san_cristobal','San Cristóbal'),('santa_cruz','Santa Cruz, Galapagos'),('santiago','Santiago, Galapagos')]:
  f=next(x for x in az.namelist() if x.endswith('/'+stem+'.csv'));a=pd.read_csv(az.open(f));print(stem,a.columns[:4].tolist(),a.shape,flush=True)
  for r in a.itertuples(index=False,name=None):
   for col,v in zip(a.columns[1:],r[1:]):
    try: pos=float(v)>0
    except (ValueError,TypeError):pos=False
    if pos:ant.append((geo.loc[place],str(r[0]).replace('_',' ').strip(),str(col),float(v)))
 ant=pd.DataFrame(ant,columns=['island_id','species','ant_label','visits'])
 ant_n=ant.merge(n,on=['island_id','species'],validate='many_to_one');ant_n.to_csv(O/'ant_only.csv.gz',index=False)
 receipt={'raw_rows':len(raw),'raw_networks':raw.Netcode.nunique(),'island_networks':int(raw[raw.Country.isin(places.keys()|{'Ecuador(Galapagos)'})].Netcode.nunique()),'positive_island_rows':len(d),'native_positive_rows':len(q),'native_profiles':len(q[['island_id','species']].drop_duplicates()),'native_named_edges':len(namedq),'new_named_edges':len(adds),'named_base_v213':old,'named_after':len(full),'named_islands':full.island_id.nunique(),'named_profiles':len(full[['island_id','species']].drop_duplicates()),'per_country':{},'ant_only_positive':len(ant),'ant_only_native_positive':len(ant_n),'ant_only_native_islands':ant_n.island_id.nunique()}
 for c,u in q.groupby('Country'):receipt['per_country'][c]={'networks':u.Netcode.nunique(),'native_positive_rows':len(u),'native_plant_island_profiles':len(u[['island_id','species']].drop_duplicates()),'unique_local_pairs':len(u[K].drop_duplicates()),'named':len(u[u.is_named][K].drop_duplicates()),'islands':u.island_id.nunique()}
 (O/'integration214.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2),flush=True)
if __name__=='__main__':run()
