"""Predeclared replay selection: two coverage panels, all history full-control
primary/overlap/common-genus/assurance fits and all source full-control
climate analyses; retain full moments and exact response contrast."""
import gzip,json,pathlib
import pandas as pd
P=pathlib.Path(__file__).parent; O=P.parents[1]/'private_inputs/v206_owner'
PR=P/'results';PR.mkdir(exist_ok=True)
rr={};mm={}; receipt={}
for n in ['history','source']:
 d=json.load(gzip.open(O/(n+'_results.json.gz'),'rt'))
 receipt[n]={'attempts':len(d['results']),'fits':len(d['moments'])}
 if n=='history':
  receipt[n].update({k:d[k] for k in ['support','diagnostics','sensitivity']})
 else:receipt[n].update({k:d[k] for k in ['receipt','support']})
 for k,m in d['moments'].items():
  if n=='history':
   take=(k.endswith('/ipw_reference') or 'ipw2.0/cap5.0/full' in k or ('/climate/' in k and k.split('/climate/')[1] in ['all/full/interaction','common_genus/full/interaction','overlap/full/interaction','all/full/assurance_history','connected/full/joint','disconnected/full/joint','disconnected/full/assurance']))
  else:take='/climate/full/' in k
  if not take:continue
  keep=['endemic_log','climate_log','endemic_log_minus_climate_log']
  ix=[i for i,y in enumerate(m['outcomes']) if y in keep];assert len(ix)==3
  m={**m,'outcomes':[m['outcomes'][i] for i in ix],'xy':[[a[i] for i in ix] for a in m['xy']],'meat':{s:[v[i] for i in ix] for s,v in m['meat'].items()}}
  q=d['results'][k];q={**q,'coefficients':{f:{y:v for y,v in ys.items() if y in keep} for f,ys in q['coefficients'].items()},'deletion_range':{f:v for f,v in q['deletion_range'].items() if f.split('|')[-1] in keep}}
  rr[n+'/'+k]=q;mm[n+'/'+k]=m
r=json.load(open(P.parents[1]/'private_inputs/v206_sources/receipt.json'))
s=r['woodiness_geology'];g=pd.read_csv(P.parents[1]/'private_inputs/v206_sources/zenodo_input/entities_with_missing_geology_added.csv')
receipt['geology_source']={'doi':s['doi'],'title':s['title'],'files':[{k:v for k,v in f.items() if k!='inventory'} for f in s['files']],'supplement_rows':len(g),'class_counts':g.geology_simple_add.value_counts().to_dict(),'full_GIFT_geology_table_available':False,'geological_origin_fits':0,'Bach_download':r['Bach_geology'],'LGM_source':'Weigelt et al. 2013, previously vetted B crosswalk; LGM -122 m, not geological origin'}
receipt['prior_v205']=json.load(open(P.parent/'b_own_db_radiation_v205/results/receipt.json'))['receipt']
receipt['local_fits']=sum(receipt[n]['fits'] for n in ['history','source'])
receipt['github_fits']=len(mm)
(PR/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda x:x.item()))
b=gzip.compress(json.dumps(dict(results=rr,moments=mm),separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in PR.glob('primary_replay.part*'):f.unlink()
for i in range(0,len(b),60000):(PR/f'primary_replay.part{i//60000:02d}').write_bytes(b[i:i+60000])
print('selected',len(mm),'all',receipt['local_fits'])
