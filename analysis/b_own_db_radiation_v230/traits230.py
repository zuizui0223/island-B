"""Exact visitor taxon keys; each measurement protocol kept identifiable.
EU bee tongue values are converted from ITD, explicitly excluded.
Brazilian estimated range and butterfly mobility category are not direct movement.
"""
from pathlib import Path
import sys,io,zipfile,re,json,hashlib
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');F=P/'v230_public';O=P/'v230_owner';O.mkdir(exist_ok=True)
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v226'))
from morph226 import loadtraits,vk
BE=['bombus','non_bombus_bees']
def nameok(s):return s.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+').fillna(False)
def finite(x):return pd.to_numeric(x,errors='coerce').where(lambda v:v.gt(0)&np.isfinite(v))
def range_mid(x):
 if pd.isna(x):return np.nan
 s=str(x).strip().replace('–','-').replace('—','-').replace(',','.')
 if re.fullmatch(r'\d+(?:\.\d+)?(?:\s*-\s*\d+(?:\.\d+)?)?',s):
  n=list(map(float,re.findall(r'\d+(?:\.\d+)?',s)));return np.mean(n) if min(n)>0 else np.nan
 return np.nan
def main():
 tr,old=loadtraits();out=[]
 def add(axis,guild,source,names,values,hashed=False,n=None):
  vals=finite(pd.Series(values).reset_index(drop=True));ss=pd.Series(names).reset_index(drop=True).astype(str).str.replace('_',' ',regex=False).str.strip();k=vals.notna() & (ss.str.fullmatch(r'[a-f0-9]{64}') if hashed else nameok(ss))
  q=pd.DataFrame({'key':ss[k] if hashed else ss[k].map(vk),'value':vals[k],'axis':axis,'group':guild,'source':source})
  q=q.groupby(['key','axis','group','source'],as_index=False).value.median();out.append(q)
 for ax,label,group in [('bee_itd','bee_itd','bee'),('bee_pollimetry_itd','bee_itd','bee'),('bee_tongue','bee_tongue','bee'),('hoverfly_proboscis','fly_proboscis','fly'),('hoverfly_itd','fly_itd','fly'),('hawkmoth_tongue','lep_proboscis','lep'),('bird_culmen','bird_bill','bird'),('bird_hwi','bird_hwi','bird')]:
  d=tr[ax];add(label,group,'prior_'+ax,list(d),np.exp(list(d.values())),True)
 # Original specimens, Brazil; female, no calculation from ITD for movement.
 b=pd.read_csv(F/'brazil_bee__Brazilian_bees_specimens_data.csv')
 q=b[b.Sex.str.strip().str.lower().eq('female')].copy();add('bee_itd','bee','Borges2020_female_specimens',q.Genus.str.strip()+' '+q['Specific epithet '].str.strip(),q.ITD)
 # EU raw data: ITD directly measured with sample n > 0; tongue is predicted from ITD.
 z=zipfile.ZipFile(next(F.glob('eupolltrait*zip')));f=next(x for x in z.namelist() if x.endswith('traits_raw_bees_hoverflies.xlsx'))
 d=pd.read_excel(io.BytesIO(z.read(f)),header=None);assert d.iloc[2,48]=='ITD_F_mm' and d.iloc[2,54]=='TongueLength_F_mm'
 e=d.iloc[3:].copy();bee=e[e[0].eq('Hymenoptera') & finite(e[49]).notna()];add('bee_itd','bee','EuPollTrait2026_female_measured',bee[4],bee[48])
 fly=e[e[0].eq('Diptera')];add('fly_length','fly','EuPollTrait2026_literature_bodylength',fly[4],fly[47].map(range_mid))
 # LepTraits literature measurements of wingspan. Wing size NOT body mass or flight distance.
 z=zipfile.ZipFile(next(F.glob('butterfly_wing*zip')));d=pd.read_csv(z.open(next(x for x in z.namelist() if x.endswith('/consensus.csv'))),low_memory=False)
 ws=pd.concat([finite(d.WS_L),finite(d.WS_U)],axis=1).mean(axis=1);f=pd.concat([finite(d.WS_L_Fem),finite(d.WS_U_Fem),finite(d.WS_L_Mal),finite(d.WS_U_Mal)],axis=1).mean(axis=1)
 add('lep_wingspan','lep','LepTraits2022_reported_wingspan',d.Species,ws.fillna(f))
 # Direct bird mass and culmen are not interchangeable with insect ITD/proboscis.
 x=pd.read_excel(next((P/'v226_traits').glob('AVONET*.xlsx')),sheet_name='AVONET1_BirdLife');x=x[x.Inference.eq('NO')&x['Total.individuals'].gt(0)]
 assert 'Mass' in x.columns;add('bird_mass','bird','AVONET_direct_mass',x.Species1,x.Mass)
 # Direct realised bee female movement. Typical and maximum kept separate; source publication equal weights.
 z=zipfile.ZipFile(next(F.glob('bee_movement*zip')));d=pd.read_excel(io.BytesIO(z.read('forage-data/bee-foraging-ranges.xlsx')),sheet_name='ranges-df')
 d=d[d['measure.type'].eq('Realised')&d.sex.eq('Female')&finite(d.distance).notna()].copy()
 for ax,k in [('bee_move_typical',['Mean','Median','Typical']),('bee_move_max',['Max'])]:
  q=d[d['range.type'].isin(k)].copy();q['log']=np.log(q.distance);s=q.groupby(['species','publication']).log.mean().groupby('species').median();add(ax,'bee','Kendall2022_realised_female',s.index,np.exp(s.values))
 # Raw categorical mobility categories, separately labelled; never compared as measured distance.
 m=pd.read_csv(F/'butterfly_disperse__Butterfly_data.csv')
 print('Butterfly mobility categories',m.Dispersal_tendency.value_counts().to_dict(),flush=True)
 # exact normalized ordinal only if clearly classified; sensitivity, not main.
 cls={'sedentary':1,'intermediate':2,'dispersive':3}
 add('lep_mobility_class','lep','Hausharter_literature_class',m.Species,m.Dispersal_tendency.str.lower().map(cls))
 add('fly_mobility_class','fly','EuPollTrait_expert_literature_flight_class',fly[4],fly[84].map({'low-mobility_species':1,'strong_fliers':2,'migratory_species':3}))
 a=pd.concat(out,ignore_index=True);a.to_csv(O/'trait_source230.csv.gz',index=False)
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');receipts={}
 for (ax,src),v in a.groupby(['axis','source']):
  mm=l[l.visitor_key.isin(v.key)];receipts[f'{ax}/{src}']={'species':v.key.nunique(),'matched_visitor_species':mm.visitor_key.nunique(),'matched_edges':len(mm),'islands':mm.island_id.nunique()}
 # Source-level medians across actual measurements; existing prior source types separate, no genus imputation.
 v=a.groupby(['axis','group','key'],as_index=False).value.median()
 # Empirical percentiles on same measurement axis. Distances are [0,1] within axis, not between axes.
 v['rank']=v.groupby('axis').value.rank(method='average',pct=True)
 v['log']=np.log(v.value)
 v.to_csv(O/'traits230.csv.gz',index=False)
 for (ax,grp),q in v.groupby(['axis','group']):
  w=l[l.visitor_key.isin(q.key)];receipts[ax]={'species':q.key.nunique(),'matched_visitor_species':w.visitor_key.nunique(),'matched_edges':len(w),'islands':w.island_id.nunique()}
 (O/'trait_receipt.json').write_text(json.dumps(receipts,indent=2));print(json.dumps(receipts,indent=2),flush=True)
if __name__=='__main__':main()
