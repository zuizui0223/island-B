"""Primary-source integration; only recorded positive associations, not specimen
co-occurrence. Razanajatovo et al. 2016 AF is excluded/crossed (capped at one);
fruit and seed counts are retained separately. Fill missing baseline taxa only."""
import pathlib,sys,json,zipfile
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v211'))
from integrate211 import expanded,P
from new_sources import j
from assurance import readtraits
S=P/'v212_sources';O=P/'v212_owner';O.mkdir(exist_ok=True)
n,l,reg=expanded()
raw=pd.read_excel(S/'raz2016_s3/PMC5095580.1_ncomms13313-s2.xlsx',sheet_name='Razanajatovo_etal_data')
assert len(raw)==1890 and raw.Species.nunique()==1752
raw['provided']=raw.Species.str.replace('_',' ',regex=False)
alias=pd.read_csv(P/'v191_aliases.csv')[['provided','resolved']].dropna().drop_duplicates();alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved
# Exact names first; only existing authoritative one-to-one owner aliases otherwise.
native=set(n.species);raw['species']=raw.provided.where(raw.provided.isin(native),raw.provided.map(alias).fillna(raw.provided))
cols={'Autofertility_index_FS':'af_fruit','Autofertility_index_SFL':'af_seed','Self-compatibility_index_FS':'sc_fruit','Self-compatibility_index_SFL':'sc_seed'}
q=raw.rename(columns=cols);q=q[['Data_source','provided','species']+list(cols.values())]
for k in cols.values():assert q[k].dropna().between(0,1).all()
q.to_csv(O/'razanajatovo_experiments.csv.gz',index=False)
val=q.groupby('species')[list(cols.values())].median()
val.to_csv(O/'raz_values.csv.gz')
# Fruit priority, seed fallback, species-level median within endpoint across sources.
raz=val.af_fruit.combine_first(val.af_seed).dropna()
old=readtraits()['combined_bag_cross'];new=raz[~raz.index.isin(old.index)]
comb=old.combine_first(raz);comb.rename('value').to_csv(O/'expanded_bag_cross.csv.gz')
raz.rename('value').to_csv(O/'raz_bag_cross.csv.gz')
val.af_fruit.dropna().rename('value').to_csv(O/'raz_fruit.csv.gz');val.af_seed.dropna().rename('value').to_csv(O/'raz_seed.csv.gz')
over=pd.concat([old.rename('old'),raz.rename('raz')],axis=1).dropna()
rec=dict(original_rows=len(raw),original_taxa=raw.Species.nunique(),endpoint_species={k:int(val[k].notna().sum()) for k in cols.values()},raz_af_species=len(raz),baseline_af_species=len(old),expanded_af_species=len(comb),novel_af_species=len(new),native_before=int(old.index.isin(native).sum()),native_after=int(comb.index.isin(native).sum()),native_new=int(new.index.isin(native).sum()),network_before=int(old.index.isin(set(l.species)).sum()) if 'species' in l else None,overlap=len(over),overlap_spearman=float(over.corr(method='spearman').iloc[0,1]),overlap_median_absolute_difference=float((over.old-over.raz).abs().median()),native_species_raz=int(raz.index.isin(native).sum()))
# Terceira 2023 exact IP archive association field: positive transect observations.
with zipfile.ZipFile(S/'terceira_ipt/dwca.zip') as z:
 occ=pd.read_csv(z.open('occurrence.txt'),sep='\t',low_memory=False);ev=pd.read_csv(z.open('event.txt'),sep='\t',low_memory=False)
 a=occ.merge(ev[['id','samplingProtocol','habitat','island']],on='id',validate='many_to_one')
q=a[a.samplingProtocol.eq('Transect observation')&a.associatedTaxa.fillna('').str.startswith('pollinator observed on ')].copy();assert q.island.eq('Terceira').all()
q['provided']=q.associatedTaxa.str.removeprefix('pollinator observed on ').str.strip();q['species']=q.provided.where(q.provided.isin(native),q.provided.map(alias).fillna(q.provided))
q['species']=j.names(q.species)
geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv');ii=geo.loc[geo.geo_entity.eq('Terceira'),'island_id'];assert len(ii)==1
q['island_id']=ii.iloc[0];q['label']=q.genus.fillna('')+' '+q.specificEpithet.fillna('sp');q['label']=q.label.str.strip();q['named']=j.names(q.label).notna();q['visitor_key']=q.label.map(lambda s:j.ident('visitor',s))
q['guild']=[j.guild(o,g,f,reg.get(v)) for o,g,f,v in zip(q.order,q.genus,q.family,q.visitor_key)]
q['source']='Boieiro2025_Terceira';q['survey']=q.source+':'+q.habitat
# Do not count genus-only labels separately if named conspecific possibilities exist
# in the same study habitat; retain only genus-only operational label where no
# named record in that genus was reported in the survey.
known=q[q.named][['survey','genus']].drop_duplicates().assign(has_named=True)
q=q.merge(known,on=['survey','genus'],how='left');q=q[q.named|q.has_named.ne(True)].drop(columns=['has_named','genus'])
q=q.merge(n,on=['island_id','species'],validate='many_to_one')
w=q[['island_id','species','label','guild','survey','source','named','genus']].drop_duplicates()
w.to_csv(O/'extra_survey_edges.csv.gz',index=False)
k=q[q.named&q.guild.ne('unresolved')].copy()
k['plant_key']=k.species.map(lambda s:j.ident('plant',s));k['plant_genus']=k.genus;k['study']=k.survey.map(lambda s:j.ident('reference',s));k['provider']=k.source.map(lambda s:j.ident('provider',s));k['relation']='flower_visit'
keys=['island_id','plant_key','visitor_key'];k=k.merge(l[keys].drop_duplicates().assign(existing=True),on=keys,how='left');k=k[k.existing.isna()][l.columns].drop_duplicates(keys)
k.to_csv(O/'extra_named_edges.csv.gz',index=False)
rec['terceira']={'archive_occurrences':len(occ),'events':len(ev),'explicit_transect_associations':int(a.associatedTaxa.fillna('').str.startswith('pollinator observed on ').sum()),'native_accepted_rows':len(q),'local_edges':len(w),'classified_local_edges':int(w.guild.ne('unresolved').sum()),'native_plant_profiles':w.species.nunique(),'novel_named':len(k),'new_core_edges':len(l)+len(k),'source_habitats':w.survey.nunique()}
(O/'integration_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
