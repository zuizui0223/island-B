"""Re-run v209 direct observed common-carrier models with additional exact
native annotation links. Original published restricted visitors separately
audited; not used as a community FD estimate. Baseline v209 retained."""
import pathlib,sys,json,gzip
import pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v209'))
import geography209 as g
P=g.P;O=P/'v210_owner';Q=O/'direct';Q.mkdir(exist_ok=True)
oldload=g.v.load;old=json.load(gzip.open(P/'v209_owner/results.json.gz','rt'))
K=['island_id','plant_key','visitor_key']
def expanded():
 n,l,reg=oldload();a=pd.read_csv(O/'annotation_new_edges.csv.gz',keep_default_na=False)
 l=pd.concat([l,a[l.columns]],ignore_index=True).drop_duplicates(K)
 k=pd.concat([l[['visitor_key','guild']],pd.DataFrame(reg.items(),columns=['visitor_key','guild'])]).drop_duplicates();k=k[k.guild.ne('unresolved')];k=k[~k.visitor_key.duplicated(keep=False)]
 return n,l,k.set_index('visitor_key').guild.to_dict()
def source_rows(n,reg):
 return pd.read_csv(P/'v209_owner/survey_local_edges.csv.gz'),old['source']
g.O=Q;g.v.load=expanded;g.source_rows=source_rows
g.main()
# Actual support changes and matched old/new pair comparisons with identical
# geography/guild endpoint keys; no taxonomic identity imputed.
r=json.load(gzip.open(Q/'results.json.gz','rt'));counts={}
for m in [1,2,3]:
 a=pd.read_csv(P/'v209_owner'/f'pairs_m{m}.csv.gz');b=pd.read_csv(Q/f'pairs_m{m}.csv.gz')
 ks=['island_id','genus','sa','sb'];a=a[~a.conspecific&a.guild_expanded.notna()];b=b[~b.conspecific&b.guild_expanded.notna()]
 for origin in ['all','oceanic','continental']:
  for scope in ['distinct','strict']:
   for geo in ['both','between','within']:
    x,y=a.copy(),b.copy()
    if origin!='all':x=x[x.origin.eq(origin)];y=y[y.origin.eq(origin)]
    if scope=='strict':x=x[x.strict];y=y[y.strict]
    if geo!='both':
     k=int(geo=='between');x=x[x.between.eq(k)];y=y[y.between.eq(k)]
    z=y.merge(x[ks].drop_duplicates().assign(old=True),on=ks,how='left',validate='many_to_one')
    counts[f'm{m}/{origin}/{scope}/{geo}']={'old':g.v.support(x),'new':g.v.support(y),'new_pairs':int(z.old.isna().sum())}
r['expansion_support']=counts;r['integration']=json.load(open(O/'integration_receipt.json'))
(Q/'results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('new supports',counts['m2/all/distinct/both'],counts['m2/oceanic/distinct/both'],counts['m2/oceanic/strict/between'],flush=True)
