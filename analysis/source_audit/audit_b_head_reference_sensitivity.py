"""Counterfactual reference-only sensitivity; not an adjudicated trait correction."""
import argparse, collections, hashlib, json, zipfile
from pathlib import Path
import pandas as pd
ARCHIVE_SHA='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
LEDGER='fixed/source/current/evidence/direct_only_trait_ledger.csv.gz'
LEDGER_SHA='9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745'
QUEUE_SHA='dbd8d1eeba363b594ad8cddde45b9a84413f66acc1b56f34a9093850f0e54088'
TRAITS=['flower_primary_color','floral_form','floral_symmetry']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stats(x):
 s=x.groupby(TRAITS).size().to_dict();g=x.assign(genus=x.index.str.split().str[0]).groupby(TRAITS).genus.nunique().to_dict();return s,g
def cls(n):return 'absent' if n==0 else 'rare' if n<=2 else 'common' if n>=26 else 'intermediate'
def ascounts(c):return {a+'->'+b:n for (a,b),n in sorted(c.items())}
def run(archive,queue):
 assert sha(archive)==ARCHIVE_SHA and sha(queue)==QUEUE_SHA
 with zipfile.ZipFile(archive) as z:
  assert hashlib.sha256(z.read(LEDGER)).hexdigest()==LEDGER_SHA
  f=pd.read_csv(z.open(LEDGER),compression='gzip',dtype=str,keep_default_na=False)
 f=f[f.trait_name.isin(TRAITS)&f.evidence_scope.eq('species_direct')&f.evidence_quality.isin(['high','medium'])&f.normalized_value.ne('')&~f.normalized_value.str.contains('|',regex=False)]
 d=f.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS)[TRAITS];assert len(d)==2234
 q=json.loads(queue.read_bytes());assert len(q)==175
 h=[r for r in q if r['trait']=='floral_form' and any(a['representation'].startswith('trait-source/') and a['value']=='composite_head' for a in r['later_records'])]
 assert len(h)==67 and len({r['species'] for r in h})==67
 assert collections.Counter(r['state'] for r in h)=={'other_described':51,'tubular':16}
 alt=d.copy()
 for r in h:
  assert d.at[r['species'],'floral_form']==r['state'];alt.at[r['species'],'floral_form']='composite_head'
 S,G=stats(d);T,H=stats(alt)
 assert (len(S),sum(n<=2 for n in S.values()),sum(n>=26 for n in S.values()),sum(n<=2 for n in G.values()),sum(n>=26 for n in G.values()))==(100,29,25,37,11)
 assert len(S.keys()-T.keys())==len(T.keys()-S.keys())==0
 scopes={}
 for tag,x,y in [('species',S,T),('genus',G,H)]:
  c=collections.Counter((cls(x.get(k,0)),cls(y.get(k,0))) for k in x.keys()|y.keys())
  u=collections.Counter((cls(x[tuple(a)]),cls(y[tuple(b)])) for a,b in zip(d.itertuples(index=False,name=None),alt.itertuples(index=False,name=None)))
  scopes[tag]={'baseline_bins':dict(collections.Counter(map(cls,x.values()))),'alternative_bins':dict(collections.Counter(map(cls,y.values()))),'profile_bin_transitions':ascounts(c),'species_bin_assignment_transitions':ascounts(u),'species_changed_bin':sum(n for (a,b),n in u.items() if a!=b)}
 return {'archive_sha256':ARCHIVE_SHA,'frozen_ledger_sha256':LEDGER_SHA,'private_queue_sha256':QUEUE_SHA,'frozen_reference_species':len(d),'counterfactual_form_code_changes':len(h),'counterfactual_source_categories':dict(collections.Counter(r['state'] for r in h)),'baseline_profiles':len(S),'alternative_profiles':len(T),'lost_profiles':len(S.keys()-T.keys()),'new_profiles':len(T.keys()-S.keys()),'profile_set_unchanged':True,'scopes':scopes,'observed_new_source_labels':0,'frozen_trait_changes':0,'new_island_level_fits':0,'island_effect_robustness_established':False,'protected_identifiers_exported':False}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 for n in ('archive','queue','output'):p.add_argument('--'+n,type=Path,required=True)
 a=p.parse_args();assert not a.output.exists();r=run(a.archive,a.queue);a.output.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n');print(json.dumps(r,sort_keys=True))
