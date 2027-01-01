"""Recover Hawaiian original observations and matched four-arm Mallorca experiment.
Reproductive treatment effects are source-local, not a global causal estimate."""
import pathlib,json,zipfile
import pandas as pd,numpy as np
from integrate202 import O,P,K,j,v,prev
E=P/'v202_extra'
PLAN={'ARGGLA':'Argemone glauca','BIDMEN':'Bidens menziesii','DUBLIN':'Dubautia linearis','HAPHAP':'Haplostachys haplostachya','SIDFAL':'Sida fallax','SILLAN':'Silene lanceolata','STEANG':'Stenogyne angustifolia','TETARE':'Tetramolopium arenarium'}
def hawaii():
 n,l,reg=prev.load()
 old=pd.read_csv(O/'primary_new_edges.csv.gz',keep_default_na=False)
 old=old[old.provider.ne(j.ident('provider','Aslan2019'))].copy()
 l=pd.concat([l,old]).drop_duplicates(K)
 f=pd.ExcelFile(next((E/'hawaii_2019').glob('*.xlsx')))
 t=pd.read_excel(f,'INSECT KEY');t['code']=t['Project code'].astype(str).str.strip();t['visitor']=j.names(t['Scientific name'].astype(str).str.strip())
 t=t[t.visitor.notna()&t['Project code'].notna()];assert not t.code.duplicated().any()
 lk=t.set_index('code').visitor.to_dict()
 # Explicit source key only, no uncertain cf., morphospecies, inferred synonyms.
 G={'APIMEL':'non_bombus_bees','LASIMP':'non_bombus_bees','PACNAS':'nonbee_hymenoptera','POLAUR':'nonbee_hymenoptera','VESPEN':'nonbee_hymenoptera','LINHUM':'nonbee_hymenoptera','PHEMEG':'nonbee_hymenoptera','TAPMEL':'nonbee_hymenoptera','LAMBOE':'lepidoptera','PIERAP':'lepidoptera','UDABLA':'lepidoptera','VANCAR':'lepidoptera','LUCSER':'diptera','COCSEP':'beetle','CURCOE':'beetle'}
 rows=[];obs=0
 for k,sp in PLAN.items():
  d=pd.read_excel(f,k);obs+=len(d)
  d['count']=pd.to_numeric(d['# flowers probed from top'],errors='coerce');d['visitor_code']=d['Focal individual visitor Spp'].astype(str).str.strip()
  d=d[d['count'].gt(0)].copy();d['species']=sp;d['visitor']=d.visitor_code.map(lk)
  d['guild']=d.visitor_code.map(G).fillna('unresolved')
  rows.append(d[['species','visitor_code','visitor','guild','count','Pollen visible on body?']])
 a=pd.concat(rows,ignore_index=True);a.to_csv(O/'hawaii_focal_probes.csv.gz',index=False)
 g=pd.read_csv(zipfile.ZipFile(P/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip',low_memory=False)
 x=g[g.geoname_id.eq(5855799)&g.country.eq('US')][['geoname_id','latitude','longitude']].drop_duplicates().rename(columns={'geoname_id':'point_id'})
 i=j.exact_points(x,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg').island_id.iloc[0]
 # island centroid for mapping, not site. Species source names as published.
 a['island_id']=i;a=a[a.visitor.notna()&a.guild.ne('unresolved')].copy()
 alias=pd.read_csv(P/'v191_aliases.csv').dropna(subset=['provided','resolved'])[['provided','resolved']].drop_duplicates();alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved
 native=set(n[n.island_id.eq(i)].species)
 a['accepted']=a.species.where(a.species.isin(native),a.species.map(alias).where(a.species.map(alias).isin(native)))
 b=a.drop(columns='species').rename(columns={'accepted':'species'}).dropna(subset=['species']).merge(n,on=['island_id','species'],validate='many_to_one')
 b['visitor_key']=b.visitor.map(lambda z:j.ident('visitor',z));b['plant_key']=b.species.map(lambda z:j.ident('plant',z));b['plant_genus']=b.genus
 # Conflicts remain excluded rather than override previous labels.
 oldg=b.visitor_key.map(reg);conflict=oldg.notna()&oldg.ne(b.guild);b=b[~conflict].copy()
 b['study']=j.ident('reference','10.5061/dryad.tm575v4');b['provider']=j.ident('provider','Aslan2019');b['relation']='flower'
 b=b[l.columns].drop_duplicates(K);b.to_csv(O/'hawaii_native_edges.csv.gz',index=False)
 q=b.merge(l[K],on=K,how='left',indicator=True);q=q[q._merge.eq('left_only')][l.columns].drop_duplicates(K)
 r=json.loads((O/'source_receipt.json').read_text());r['hawaii_2019']={'raw_rows':obs,'positive_focal_probe_rows':sum(len(z) for z in rows),'positive_named_classified_rows':len(a),'named_classified_pairs':len(a[['species','visitor']].drop_duplicates()),'native_pairs':len(b),'native_plants':b.species.nunique(),'new_pairs':len(q),'guild_conflict_rows':int(conflict.sum()),'positive_named_classified_probes':int(a['count'].sum())}
 r['ogasawara_novel_edges']=len(old);r['classifiable_novel_edges']=int(pd.concat([old,q]).drop_duplicates(K).guild.ne('unresolved').sum());r['primary_edges']=len(l)+len(q);r['new_islands']=pd.concat([l,q]).island_id.nunique();r['novel_edges']=len(old)+len(q)
 pd.concat([old,q]).drop_duplicates(K).to_csv(O/'primary_new_edges.csv.gz',index=False)
 (O/'source_receipt.json').write_text(json.dumps(r,indent=2));print(r['hawaii_2019'],flush=True)
def balearic():
 f=pd.ExcelFile(next((E/'balearic_2026').glob('*.xlsx')));d=pd.read_excel(f,'Fitness_FS')
 v=pd.read_excel(f,'Polis_VisitRate');print('visitor',v.shape,flush=True)
 for c in ('Total','Success'):d[c]=pd.to_numeric(d[c],errors='coerce')
 d=d[d.Total.gt(0)&d.Success.ge(0)&d.Success.le(d.Total)&d.Treatment.isin(['Control','Pollen','Tul','Muselina'])].copy()
 # Individual-level fruit-set; average within matched patch-year. Explicit arm
 # semantics from original script labels and paper: Pollen=supplementation,
 # Tul=pollinator exclusion, Muselina=autonomous self-pollination.
 d['fruitset']=d.Success/d.Total
 h=d.groupby(['Site','Year','Group2','Treatment']).agg(individuals=('Indv3','nunique'),mean=('fruitset','mean'),flowers=('Total','sum'),fruits=('Success','sum')).reset_index()
 a=h.pivot(index=['Site','Year','Group2'],columns='Treatment',values='mean').dropna()
 counts=h.pivot(index=['Site','Year','Group2'],columns='Treatment',values='individuals').reindex(a.index)
 a=a[(counts>=1).all(axis=1)].copy()
 a['auto_diff']=a.Muselina-a.Control;a['exclusion_diff']=a.Tul-a.Control;a['supplement_diff']=a.Pollen-a.Control
 a.to_csv(O/'mallorca_fourarm_patch.csv.gz')
 # Balanced by site x year; 4-arm shared patches. Relative indices are ratios
 # of site-year mean arm outcomes; no mix of Tul and Muselina.
 s=a.groupby(level=['Site','Year']).mean()
 stats={k:float(s[k].mean()) for k in ['Control','Pollen','Tul','Muselina','auto_diff','exclusion_diff','supplement_diff']}
 nsite=s.index.get_level_values('Site').nunique()
 # Bootstrap entire sites; repeated years are retained jointly.
 rng=np.random.default_rng(202);site=s.groupby(level='Site').mean();z=site[['auto_diff','exclusion_diff','supplement_diff']].to_numpy()
 boot=z[rng.integers(0,len(z),size=(6000,len(z)))].mean(axis=1)
 ci={c:[float(i) for i in np.quantile(boot[:,k],[.025,.975])] for k,c in enumerate(['auto_diff','exclusion_diff','supplement_diff'])}
 # Actual visit identities given only at broad taxonomic resolution in this file.
 r={'species':'Centaurium bianoris','range':'Mallorca, Eivissa and N Algeria, not single-island endemic','valid_fruitset_rows':len(d),'valid_treatment_counts':d.Treatment.value_counts().to_dict(),'matched_fourarm_patches':len(a),'site_years':len(s),'sites':int(nsite),'site_year_equal_means':stats,'site_cluster_bootstrap_site_equal_CI':ci,'autonomous_relative_to_open':stats['Muselina']/stats['Control'],'exclusion_relative_to_open':stats['Tul']/stats['Control'],'visitor_rows':len(v),'positive_visitor_rows':int(pd.to_numeric(v.Abund,errors='coerce').gt(0).sum()),'named_visitor_species':0,'visitor_source_labels':int(v.Polinator.nunique()),'not_macro_panel':True}
 (O/'mallorca_fourarm_receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':hawaii();balearic()
