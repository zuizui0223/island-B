"""Official UNESCO nomination checklist: use explicitly marked archipelago-
endemic species and positive island distribution, not unmarked taxa as native.
Taxon rows with uncertain island, group-only or infraspecific range never
satisfy strict single-island endemic classification."""
import pathlib,re,json
import numpy as np,pandas as pd,fitz
P=pathlib.Path('private_inputs');O=P/'v216_owner';O.mkdir(exist_ok=True)
F=P/'v216_sources/bonin_checklist/checklist.pdf'
COLS={'Muko':443.85,'Media':429.0,'Yome':414.1,'Kita':399.2,'Muko_other':384.3,'Muko_group':369.45,
      'Chichi':354.57,'Ani':339.69,'Ototo':324.81,'Nishi':309.93,'Higashi':295.05,'Minami':280.17,'Chichi_other':265.29,'Chichi_group':250.41,
      'Haha':235.53,'Mukou':220.65,'Hira':205.77,'Ane':190.89,'Imoto':176.01,'Mei':161.13,'Haha_other':146.25,'Haha_group':131.37,
      'North_Iwo':116.49,'South_Iwo':101.61,'Nishinoshima':86.73,'Other_group':71.85,'unknown':53.4,'endemic':482.49}
GROUPS={'Muko_group':['Muko','Media','Yome','Kita'],'Chichi_group':['Chichi','Ani','Ototo','Nishi','Higashi','Minami'],'Haha_group':['Haha','Mukou','Hira','Ane','Imoto','Mei'],'Other_group':['North_Iwo','South_Iwo','Nishinoshima']}
def main():
 rows=[]
 doc=fitz.open(F)
 for ix in range(2,19):
  w=doc[ix].get_text('words');anchor=[x for x in w if x[1]>650 and re.fullmatch(r'[A-Z][a-z]+',x[4])]
  for a in anchor:
   c=(a[0]+a[2])/2
   same=[x for x in w if abs((x[0]+x[2])/2-c)<2.25]
   latin=sorted([x for x in same if x[1]>620 and re.search('[A-Za-z]',x[4])],key=lambda x:-x[1])
   names=[x[4] for x in latin]
   if len(names)<2 or not re.fullmatch(r'[A-Z][a-z]+',names[0]) or not re.fullmatch(r'[a-z][a-z-]+',names[1]):continue
   sp=' '.join(names[:2]);full=' '.join(names)
   marks={k:bool(any(x[4]=='●' and abs((x[1]+x[3])/2-y)<1.1 for x in same)) for k,y in COLS.items()}
   rows.append({'species':sp,'original':full,'infra':len(names)>2,'page':ix+1,**marks})
 a=pd.DataFrame(rows).drop_duplicates(['species','original','page'])
 # Strict species-level endemic requires a marked binomial, not simply an endemic variety.
 real=[k for k in COLS if not k.endswith(('_group','_other')) and k not in ['unknown','endemic']]
 out=[]
 for s,v in a.groupby('species'):
  e=v[~v.infra]
  if len(e)!=1 or not e.endemic.iloc[0]:continue
  m=v[list(COLS)].any()
  r=[k for k in real if m[k]]
  exact=len(r)==1 and not m['unknown'] and not any(m[k] for k in COLS if k.endswith('_other')) and not any(m[g] and not any(m[x] for x in rr) for g,rr in GROUPS.items())
  out.append({'species':s,'islands':'|'.join(r),'single':exact,'page':int(e.page.iloc[0]),**{k:m[k] for k in real}})
 b=pd.DataFrame(out);a.to_csv(O/'bonin_checklist_extracted.csv.gz',index=False);b.to_csv(O/'bonin_endemic_status.csv.gz',index=False)
 d=pd.read_csv(P/'restore_v196/v196_owner/ogasawara_observed_source.csv.gz').dropna(subset=['plant'])
 mapping={'A_Chichijima':'Chichi','B_Hahajima':'Haha','C_Anijima':'Ani','D_Ototojima':'Ototo'}
 f=d.merge(b,left_on='plant',right_on='species')
 f=f[[getattr(x,mapping[x.Island]) for x in f.itertuples(index=False)]].copy()
 f.to_csv(O/'bonin_endemic_visits.csv.gz',index=False)
 print('checklist',len(a),'endemics',len(b),'single',int(b.single.sum()))
 print(f.groupby('Island').agg(rows=('plant','size'),species=('plant','nunique'),single=('single','sum')).to_string())
 print(f[['Island','plant','single','islands']].drop_duplicates().sort_values(['Island','plant']).to_string(index=False))
if __name__=='__main__':main()
