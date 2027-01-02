"""Original reported interaction strengths; normalized within each plant and survey.
Weights may be counts or rates; never equivalent to per-visit pollen deposition.
Same quantitative evidence represented as equal distinct-visitor weight and as
reported interaction strength. Native ledger and actual island geometry only.
"""
from model225 import *
import zipfile,re
from point_join import exact_points
def guild(order,family,name):
 order=str(order).lower();family=str(family).lower()
 if str(name).startswith('Bombus '):return 'bombus'
 if order=='hymenoptera':
  if family in ['apidae','halictidae','megachilidae','colletidae','andrenidae','melittidae','stenotritidae','anthophoridae','apoidea','anthophila']:return 'non_bombus_bees'
  if family=='formicidae':return 'nonbee_hymenoptera'
  return 'nonbee_hymenoptera'
 for a,b in [('diptera','diptera'),('lepidoptera','lepidoptera'),('coleoptera','beetle'),('aves','flower_visiting_birds'),('passeriformes','flower_visiting_birds'),('apodiformes','flower_visiting_birds'),('chiroptera','flower_visiting_bats'),('squamata','flower_visiting_reptiles')]:
  if a==order or a==family:return b
 return None
def named(s):
 return bool(re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',str(s))) and str(s).split()[-1] not in ['sp','spp','indet','unknown','cf','aff']
def source(local=False):
 f=P/'v225_wol';cat=pd.read_csv(f/'networks.csv');cat=cat[cat.interaction_type.eq('Pollination')&cat.weighted.eq(1)].dropna(subset=['longitude','latitude']).copy()
 cat['point_id']=range(len(cat));cat=cat.merge(exact_points(cat[['point_id','longitude','latitude']],P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'),on='point_id',validate='one_to_one')
 geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').set_index('geo_entity').island_id
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');g,_=geo_data();GEO=g.set_index('island_id')
 n=n[n.island_id.isin(GEO.index)]
 cat=cat[cat.island_id.isin(GEO.index)]
 out=[];receipt={'wol_weighted_catalog':123,'wol_exact_island_networks':len(cat),'wol_islands':cat.island_id.nunique()}
 for r in cat.itertuples(index=False):
  if not (f/r.network/'edges.csv').exists():continue
  d=pd.read_csv(f/r.network/'edges.csv');q=pd.read_csv(f/r.network/'species.csv')
  q=q[q.role.eq('Pollinator')].drop_duplicates('species').set_index('species')
  normal=d.row_role.eq('Plant')&d.column_role.eq('Pollinator');reverse=d.column_role.eq('Plant')&d.row_role.eq('Pollinator')
  d=d[normal|reverse].copy();d['species']=np.where(d.row_role.eq('Plant'),d.row_species,d.column_species);d['visitor']=np.where(d.row_role.eq('Plant'),d.column_species,d.row_species)
  d['guild']=[guild(q.loc[s,'order'],q.loc[s,'family'],s) if s in q.index else None for s in d.visitor]
  d=d.assign(island_id=r.island_id,survey=r.network,study=str(r.reference),provider='WOL',strength=pd.to_numeric(d.strength,errors='coerce'))
  out.append(d[['island_id','survey','study','provider','species','visitor','guild','strength']])
 # Original Quitian et al. counts; only main islands are eligible by >=20 km2.
 d=pd.read_excel(P/'v214_sources/ogasawara2026/Data_Quitianetal2026_B.xlsx')
 d['island_id']=d.Island.map({'A_Chichijima':geo.get('Chichi-jima, Bonin'),'B_Hahajima':geo.get('Haha-jima')})
 d['species']=d.Plant_sp.str.replace('_',' ');d['visitor']=d.Poll_sp.str.replace('_',' ');d['guild']=[guild(o,f,v) for o,f,v in zip(d.Order,d.Ord_Fam,d.visitor)]
 d['survey']=d.Island+'|'+d['Invasional Context']+'|'+d.Season;d['study']='Quitian2026';d['provider']='Quitian2026';d['strength']=pd.to_numeric(d['N.Int'],errors='coerce')
 out.append(d[['island_id','survey','study','provider','species','visitor','guild','strength']])
 # Original Teide recorded flower visits, unclassified and herbivory excluded.
 from xml.etree import ElementTree as ET
 zz=zipfile.ZipFile(next((P/'v215_sources/teide').glob('*.docx')));rt=ET.fromstring(zz.read('word/document.xml'));orders={}
 # Family-order table from the original source README.
 for row in rt.findall('.//{*}tbl')[1].findall('./{*}tr'):
  a=[' '.join(x.text or '' for x in c.findall('.//{*}t')).strip() for c in row.findall('./{*}tc')]
  if len(a)==4 and a[3] and a[2] not in ('Order',''):orders[a[3].replace(' ','').lower()]=a[2].replace(' ','')
 orders['anthophoridae']='Hymenoptera';orders['apidae']='Hymenoptera'
 zz=zipfile.ZipFile(next((P/'v215_sources/teide').glob('*.zip')))
 d=pd.concat([pd.read_csv(zz.open(a),sep='\t',encoding='latin1').assign(survey=a) for a in zz.namelist()],ignore_index=True)
 d=d[~d.interaction.fillna('').str.contains('herb',case=False)].copy()
 d['visitor']=d.genus.fillna('')+' '+d.species.fillna('');d['guild']=[guild(orders.get(str(f).replace(' ','').lower(),''),f,v) for f,v in zip(d.family,d.visitor)]
 d['species']=d.plant;d['island_id']=geo.get('Tenerife');d['study']='LaraRomeroTeide';d['provider']='Teide';d['strength']=pd.to_numeric(d.flower_visits,errors='coerce')
 out.append(d[['island_id','survey','study','provider','species','visitor','guild','strength']])
 # Standardized visit rates in original tropical source. Keep separate as
 # potential duplicates of WOL source publications, NOT added to WOL global N.
 zz=zipfile.ZipFile(P/'v214_retry/figshare_shared_file.zip');raw=pd.read_csv(zz.open(next(x for x in zz.namelist() if x.endswith('/Raw_interaction_data_August06 correctedLGC.csv') and '__MACOSX' not in x)),low_memory=False)
 d=raw[raw.Country.isin(['Mauritius','Seychelles','Ecuador(Galapagos)'])&raw.network_type.eq('All visitors')].copy()
 places={'Mauritius':'Mauritius','Seychelles':'Mahe'};gal={'Fernandina':'Fernandina','Pinta':'Pinta','San_Cristobal':'San Cristóbal','Santa_Cruz':'Santa Cruz, Galapagos','Santiago':'Santiago, Galapagos'}
 d['island_id']=[geo.get(places.get(c,gal.get(s)),None) for c,s in zip(d.Country,d.Site)]
 d['species']=d['Plant.stand'];d['visitor']=d.FV_Slname;mp={'bee':'non_bombus_bees','fly':'diptera','hoverfly':'diptera','beetle':'beetle','wasp':'nonbee_hymenoptera','butterfly':'lepidoptera','moth':'lepidoptera','Lep':'lepidoptera','bird':'flower_visiting_birds'}
 d['guild']=d.Visitor_type.map(mp);d.loc[d.visitor.str.startswith('Bombus ',na=False)&d.Visitor_type.eq('bee'),'guild']='bombus'
 d['survey']=d.Netcode;d['study']=d.Study;d['provider']='Jefferys';d['strength']=pd.to_numeric(d['Visitation.frequency_stand_fu_min'],errors='coerce')
 out.append(d[['island_id','survey','study','provider','species','visitor','guild','strength']])
 a=pd.concat(out,ignore_index=True);a['species']=a.species.astype(str).str.strip();a['visitor']=a.visitor.astype(str).str.strip();# Source-local labelled morphospecies sensitivity. These are distinct observed
 # study-specific labels, never matched across survey or island. Unidentified
 # aggregate groups with no distinguishing number are excluded.
 a['named_visitor']=a.visitor.map(named)
 label_ok=a.named_visitor if not local else (a.named_visitor|a.visitor.str.contains(r'(?i)(?:sp|morph)[ ._-]*[0-9]+|^[0-9]+$',regex=True))
 a=a[a.strength.gt(0)&a.guild.isin(G)&a.species.map(named)&label_ok].merge(n[['island_id','species','genus','status_known','strict']],on=['island_id','species'],validate='many_to_one')
 # Exact network × plant × visitor; weighted duplicate rows summed within survey.
 a=a.groupby(['provider','study','survey','island_id','species','genus','visitor','guild'],as_index=False).strength.sum()
 a.to_csv(O/('weighted_local_links225.csv.gz' if local else 'weighted_links225.csv.gz'),index=False)
 receipt['providers']={k:{'links':len(w),'networks':w.survey.nunique(),'islands':w.island_id.nunique(),'plants':w.species.nunique()} for k,w in a.groupby('provider')}
 print('weight source',receipt,flush=True)
 return a,receipt,GEO

def run(local=False):
 prefix="weighted_local" if local else "weighted"
 d,receipt,geo=source(local);m,mnum,tr=trait_maps();tree=Tree(P/'v221_trees/GBOTB.tre')
 d=d[d.species.isin(tree.tips)]
 rows=[]
 def profiles(w):
  r={}
  for s,v in w.groupby('species'):
   vv=v.groupby('visitor').strength.sum()
   if len(vv)<2:continue
   # remove ambiguous visitor-to-guild labels only for this network
   v=v[~v.visitor.isin(set(v[['visitor','guild']].drop_duplicates().loc[lambda z:z.visitor.duplicated(False),'visitor']))]
   vv=v.groupby('visitor').strength.sum()
   if len(vv)<2:continue
   norm=vv/vv.sum();u=v.drop_duplicates('visitor').set_index('visitor').guild
   g0=norm.groupby(u).sum().reindex(G,fill_value=0).to_numpy();g1=u.value_counts().reindex(G,fill_value=0).to_numpy()/len(vv)
   r[s]=(norm.to_dict(),g0,g1,len(vv),v.genus.iloc[0])
  return r
 def compare(a,b,i,j,provider,stud,survey):
  for s,t0 in (itertools.combinations(sorted(a),2) if i==j else itertools.product(sorted(a),sorted(b))):
   if s==t0:continue
   x,ga,gua,da,g1=a[s];y,gb,gub,db,g2=b[t0];common=set(x)&set(y)
   z=geo.loc[i];jgeo=geo.loc[j]
   rows.append(dict(provider=provider,study=stud,survey=survey,block=z.archipelago,origin=z.ori,i=i,j=j,pair=i+'|'+j,between=i!=j,consensus=all(t=='oceanic' for t in [z.origin_gift,z.origin_manual,jgeo.origin_gift,jgeo.origin_manual]),genus='|'.join(sorted([g1,g2])),congener=g1==g2,sa=s,sb=t0,degree=np.log1p(min(da,db)),imbalance=abs(np.log1p(da)-np.log1p(db)),shared=int(bool(common)),mass_weighted=sum(min(x[k],y[k]) for k in common),mass_equal=len(common)*min(1/da,1/db),guild_weighted=hell(ga,gb),guild_equal=hell(gua,gub),identity_weighted=1-sum(np.sqrt(x[k]*y[k]) for k in common),identity_equal=1-len(common)/np.sqrt(da*db)))
 for (provider,stud,survey,i),w in d.groupby(['provider','study','survey','island_id']):
  a=profiles(w);compare(a,a,i,i,provider,stud,survey)
 # Cross-island same original study, equal survey weighting within species.
 # No cross-study matches; normalize each plant at each survey first.
 for (provider,stud),w in d.groupby(['provider','study']):
  if local or w.island_id.nunique()<2:continue
  w=w.copy();w['strength']=w.strength/w.groupby(['island_id','survey','species']).strength.transform('sum')
  p={i:profiles(v) for i,v in w.groupby('island_id')}
  for i,j in itertools.combinations(sorted(p),2):
   if geo.loc[i].reg!=geo.loc[j].reg:continue
   compare(p[i],p[j],i,j,provider,stud,'equal_survey_average')
 q=pd.DataFrame(rows);q['age'],q['sister']=tree.pairage(q.sa,q.sb);q=q[q.age.gt(.001)].copy();q['logage']=np.log(q.age)
 q=attach(q,m,mnum)
 for y in ['mass','guild','identity']:q[y+'_delta']=q[y+'_weighted']-q[y+'_equal']
 q.to_csv(O/(prefix+'_pairs225.csv.gz'),index=False)
 desc={};dm={};slopes=[]
 def des(k,w,ys):
  w=w.dropna(subset=ys)
  if w.empty:return
  # Equal survey per study×island pair, then equal studies, then islands and archipelago.
  v=w.groupby(['block','pair','i','j','genus','study','survey'],as_index=False)[ys].mean().groupby(['block','pair','i','j','genus','study'],as_index=False)[ys].mean().groupby(['block','pair','i','j','genus'],as_index=False)[ys].mean()
  ans=summary(v,ys);ans['rows']=len(w);ans['studies']=int(w.study.nunique());ans['surveys']=int(w.survey.nunique());desc[k]=ans
  u=v.groupby(['block','pair'])[ys].mean().groupby('block').mean()
  dm[k]={y:{'n':len(u),'sum':float(u[y].sum()),'sum2':float(np.dot(u[y],u[y])),'positive':int((u[y]>0).sum()),'target':ans['values'][y]} for y in ys}
 ys=['shared','mass_equal','mass_weighted','mass_delta','guild_equal','guild_weighted','guild_delta','identity_equal','identity_weighted','identity_delta']
 for source_name,a in [('WOL',q[q.provider.eq('WOL')]),('WOL_plus_independent',q[~q.provider.eq('Jefferys')]),('Jefferys_alone',q[q.provider.eq('Jefferys')])]:
  for o,z in [('all',a),('consensus',a[a.consensus])]:
   for sc,v in [('within',z[~z.between]),('between',z[z.between])]:
    for typ,w in [('congeners',v[v.congener]),('community',v)]:
     k=f'{source_name}/{o}/{sc}/{typ}'
     des(k,w,ys)
     for l,b in [('same',w[w.color_symmetry.eq(0)]),('different',w[w.color_symmetry.gt(0)])]:
      des(k+'/'+l,b,ys)
     # Conditional flower coupling in source/survey, age and recorded degree.
     for (study,survey,i,j),u in w.groupby(['study','survey','i','j']):
      for trait in ['color_symmetry','v17_floral_symmetry','v17_flower_primary_color','morphology','v17_floral_form']:
       cc=u.dropna(subset=[trait]);x=[trait,'logage','degree','imbalance']
       if len(cc)<20 or min(cc[trait].eq(0).sum(),cc[trait].gt(0).sum())<5:continue
       X=np.c_[np.ones(len(cc)),cc[x].to_numpy()];Y=cc[['identity_equal','identity_weighted','guild_equal','guild_weighted','identity_delta','guild_delta']].to_numpy()
       if np.linalg.matrix_rank(X)<X.shape[1]:continue
       b0=np.linalg.lstsq(X,Y,rcond=None)[0][1];v0=cc.iloc[0]
       slopes.append(dict(key=k+'/'+trait,block=v0.block,pair=v0.pair,study=study,survey=survey,i=i,j=j,genus='survey',n=len(cc),**dict(zip(['slope_identity_equal','slope_identity_weighted','slope_guild_equal','slope_guild_weighted','slope_identity_delta','slope_guild_delta'],b0))))
 s=pd.DataFrame(slopes);s.to_csv(O/(prefix+'_slopes225.csv.gz'),index=False)
 if len(s):
  for k,v in s.groupby('key'):
   ys=[x for x in s if x.startswith('slope_')]
   a=v.groupby(['block','pair','i','j','genus','study'],as_index=False)[ys].mean().groupby(['block','pair','i','j','genus'],as_index=False)[ys].mean()
   ans=summary(a,ys);ans['surveys']=len(v);ans['studies']=v.study.nunique();ans['rows']=int(v.n.sum());k=k+'/slope';desc[k]=ans
   ar=a.groupby(['block','pair'])[ys].mean().groupby('block').mean()
   dm[k]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':ans['values'][y]} for y in ys}
 receipt['pairs']=len(q);receipt['congeners']=int(q.congener.sum());receipt['within']=int((~q.between).sum());receipt['between']=int(q.between.sum());receipt['oceanic']=int(q.consensus.sum())
 r={'receipt':receipt,'summaries':desc,'descriptive_moments':dm}
 (O/(prefix+'_result225.json.gz')).write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(receipt,flush=True)
if __name__=='__main__':run('--local' in sys.argv)
