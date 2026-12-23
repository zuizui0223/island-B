"""Public original Mahe data plus frozen anonymous reference profile frequencies.
No trait inference from visitation. Separate stable rarity from display sensitivities.
"""
import argparse,json
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy import stats
from mahe_public import read,audit
D=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('xlsx');p.add_argument('--out',default=str(D/'results.json'));args=p.parse_args()
n=read(args.xlsx).rename(columns={'Plant species ID':'code','Network ID':'network','Floral abundance':'density','Site':'site','Month':'month'})
t=pd.read_csv(D/'traits.tsv',sep='\t',keep_default_na=False)
assert t.code.is_unique and set(t.code)==set(n.code)
ref=pd.read_csv(D/'reference_profiles.csv'); ref=dict(zip(map(tuple,ref.iloc[:,:3].to_numpy()),ref.genera))
assert len(ref)==102 and sum(x<=2 for x in ref.values())==37
axes=['colour','form','symmetry']
def pools(table):
 return {r.code:tuple(frozenset(r[c].split('|')) for c in axes) for _,r in table.iterrows() if all(r[c] for c in axes)}
def status(p):
 states=[ref.get(a) for a in product(*p)]
 return 'rare' if all(x is not None and x<=2 for x in states) else 'nonrare' if all(x is not None and x>2 for x in states) else 'uncertain'
def near(p,q,radius):
 lo=sum(not bool(a&b) for a,b in zip(p,q))
 hi=sum(len(a|b)>1 for a,b in zip(p,q))
 if radius=='exact1':return int(lo==hi==1),int(lo<=1<=hi)
 return int(hi<=1),int(lo<=1)
def assemble(pools,radius):
 r=[]
 for net,h in n.groupby('network'):
  a=h.set_index('code').density.to_dict(); coded={k:v for k,v in a.items() if k in pools}; full=sum(a.values())
  for _,z in h.iterrows():
   s=z.code
   if s not in pools:continue
   others=full-z.density
   if others<=0:continue
   lo,hi=0.,0.
   for q,den in coded.items():
    if q==s:continue
    l,u=near(pools[s],pools[q],radius);lo+=l*den;hi+=u*den
   unknown=sum(v for q,v in a.items() if q not in coded)
   # Resource fractions of all other available flowers. Unknown taxa only in full upper.
   r.append(dict(code=s,network=net,site=z.site,month=z.month,rate=z.rate,visits=z.visits,
                 density=z.density,other=others,near_lo=lo/others,near_hi=hi/others,full_hi=min(1,(hi+unknown)/others),
                 coverage=len(coded)/len(a),resource_coverage=sum(coded.values())/full,coded=len(coded),label=status(pools[s])))
 d=pd.DataFrame(r); d['y']=np.log1p(d.rate);d['log_focal']=np.log(d.density);d['log_other']=np.log(d.other)
 return d
def coef(d,feature,formula):
 if len(d)<20 or d[feature].nunique()<3 or d.site.nunique()<4:return None
 terms=[x.strip() for x in formula.split('~')[1].split('+')]
 def fit(x):
  cols=[np.ones(len(x))];names=['Intercept']
  for term in terms:
   if term.startswith('C('):
    name=term[2:-1];dum=pd.get_dummies(x[name],drop_first=True,dtype=float)
    cols.extend(dum.to_numpy().T);names.extend([name+'_'+str(y) for y in dum.columns])
   else:cols.append(x[term].to_numpy());names.append(term)
  X=np.column_stack(cols);y=x.y.to_numpy();b,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
  if rank!=X.shape[1] or len(y)-rank<5:return None
  return X,y,b,names
 f=fit(d)
 if f is None:return None
 X,y,b,names=f;i=names.index(feature);nb=len(b);ng=d.site.nunique()
 resid=y-X@b; bread=np.linalg.inv(X.T@X)
 def cluster(keys):
  keys=pd.Series(list(keys));gcount=keys.nunique();meat=np.zeros((nb,nb))
  if gcount<2:return None
  for g in keys.unique():
   ix=keys.map(lambda k:k==g).to_numpy();score=X[ix].T@resid[ix];meat+=np.outer(score,score)
  return bread@meat@bread*(gcount/(gcount-1))*((len(d)-1)/(len(d)-nb))
 vc=cluster(d.site)
 vsp=cluster(d.code);vboth=cluster(zip(d.site,d.code));two_ci=None
 if vsp is not None and vboth is not None:
  v2=(vc+vsp-vboth)[i,i]
  if v2>0:
   c2=float(stats.t.ppf(.975,min(ng,d.code.nunique())-1));two_ci=[float(b[i]-c2*np.sqrt(v2)),float(b[i]+c2*np.sqrt(v2))]
 se=np.sqrt(max(0,vc[i,i]));c=float(stats.t.ppf(.975,ng-1))
 if se<=0:return None
 def loo(col):
  vals=[]
  for x in d[col].unique():
   z=d[d[col]!=x]
   if z[feature].nunique()<3:continue
   f=fit(z)
   if f is not None:vals.append(float(f[2][f[3].index(feature)]))
  return dict(n=len(vals),positive=sum(v>0 for v in vals),min=min(vals) if vals else None,max=max(vals) if vals else None)
 return dict(n=len(d),sites=ng,species=d.code.nunique(),networks=d.network.nunique(),beta=float(b[i]),cluster_site_ci=[float(b[i]-c*se),float(b[i]+c*se)],cluster_site_species_ci=two_ci,p_site_cluster=float(2*stats.t.sf(abs(b[i]/se),ng-1)),leave_site=loo('site'),leave_species=loo('code') if d.code.nunique()>1 else None)
def main(panel,radius):
 d=assemble(panel,radius)
 z=d[d.coverage.ge(.5)&d.coded.ge(3)].copy()
 w=z[z.resource_coverage.ge(.5)]
 rr=z[z.label.eq('rare')]; nn=z[z.label.eq('nonrare')]
 labels={s:status(p) for s,p in panel.items()}
 possible=[s for s,p in panel.items() if any(ref.get(v,999)<=2 for v in product(*p))]
 out=dict(complete_species=len(panel),complete_rows=int(n.code.isin(panel).sum()),complete_rate_zero=int((n.code.isin(panel)&n.rate.eq(0)).sum()),primary_rows=len(z),primary_sites=z.site.nunique(),primary_networks=z.network.nunique(),primary_species=z.code.nunique(),resource_gate_rows=len(w),confirmed_rare_species=[s for s,l in labels.items() if l=='rare'],possible_rare_species=possible,uncertain_species=[s for s,l in labels.items() if l=='uncertain'],rare_rows=len(rr),rare_positive_rows=int(rr.visits.gt(0).sum()),rare_sites=rr.site.nunique(),rare_species_primary=rr.code.nunique(),nonrare_rows=len(nn),models={})
 for gate,x in [('primary',z),('resource_gate',w)]:
  out['models'][gate]={}
  for feature in ['near_lo','near_hi','full_hi']:
   # Site/month controls and species fixed effect; separate alternative same network control.
   formula=f'y ~ {feature} + log_focal + log_other + C(code) + C(site) + C(month)'
   out['models'][gate][feature]=coef(x,feature,formula)
 # Same network comparison: controls both shared spatial/seasonal context;
 # other-resource term remains focal-specific. No singular fits accepted.
 for feature in ['near_lo','near_hi','full_hi']:
  out['models']['network_FE_'+feature]=coef(z,feature,f'y ~ {feature} + log_focal + log_other + C(code) + C(network)')
 # Conditional rare case only when >=3 confirmed species: don't let repeated rows masquerade as species replication.
 out['rare_model_gate']=bool(rr.code.nunique()>=3 and rr.site.nunique()>=4 and len(rr)>=20)
 if out['rare_model_gate']:
  zz=z[z.label.isin(['rare','nonrare'])].copy();zz['rare_near']=zz.near_lo*zz.label.eq('rare')
  out['rare_interaction']=coef(zz,'rare_near','y ~ near_lo + rare_near + log_focal + log_other + C(code) + C(site) + C(month)')
 return out,z
panel=pools(t)
o={'source':audit(read(args.xlsx)),'reference':{'species':2214,'profiles':102,'rare_profiles':37},'audit':{'taxa_checked':len(t),'missing_colour_codes':t.loc[t.colour.eq(''),'code'].tolist(),'all_three_axes':len(panel),'source_treatment':'Friedmann and Baker supplemented by exact species descriptions','maba_link_status':'inferred historical synonym; excluded by ID gate'},'analyses':{}}
# Primary excludes the unlinked Maba identifier despite plausible synonym, plus incomplete colours.
panel.pop('Maba',None)
o['analyses']['exact1'],z=main(panel,'exact1')
o['analyses']['radius_le1'],_=main(panel,'le1')
# Alternative coding of whole-flower display versus petals, and variable primary flower colour.
# A single rare species cannot establish a rare group effect.
q=dict(panel)
q['Syzygium_w']=(frozenset(['yellow_orange']),frozenset(['brush_puff']),frozenset(['actinomorphic']))
q['Glionnetia']=(frozenset(['multicolored_variable']),frozenset(['tubular']),frozenset(['actinomorphic']))
o['analyses']['display_sensitivity'],d=main(q,'exact1')
o['display_focal']={}
for code in ['Syzygium_w','Glionnetia']:
 w=d[d.code.eq(code)]
 o['display_focal'][code]={'n':len(w),'sites':w.site.nunique(),'positive_rows':int(w.visits.gt(0).sum()),'near_lo_zero':int(w.near_lo.eq(0).sum()),'near_hi_variable':w.near_hi.nunique(),'model':coef(w,'near_hi','y ~ near_hi + log_focal + log_other + C(site) + C(month)')}
Path(args.out).write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
print(json.dumps({k:{a:b for a,b in v.items() if a!='models'} for k,v in o['analyses'].items()},indent=2,default=lambda x:x.item()))
