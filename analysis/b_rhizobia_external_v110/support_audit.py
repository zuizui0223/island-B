"""Marginal genus/islet eligibility only. No cross-genus association or test."""
import argparse, hashlib, json, sys
from pathlib import Path
import pandas as pd
import numpy as np
import pyreadr
p=argparse.ArgumentParser()
p.add_argument('--plants',required=True);p.add_argument('--islets',required=True);p.add_argument('--wcvp',required=True)
p.add_argument('--hosts',required=True);p.add_argument('--manifest',required=True);p.add_argument('--output',required=True)
a=p.parse_args();out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_partner_neighbourhood_v107'))
from collect_verified import taxon_registry,host_genus
def verify(path,expected):assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==expected,path
verify(a.plants,'568b0c19b35c18f1a4113c49680c5fdace1d64fc6b727695f012fd3eed3ebed2')
verify(a.islets,'990fd3a51577dd65138dfe5b10709a407c9304c10049ea9b3f036d8179205cb6')
verify(a.hosts,json.loads(Path(a.manifest).read_text())['hosts_sha256'])
d=pd.read_csv(a.plants,encoding='utf-8-sig');i=pd.read_csv(a.islets,encoding='utf-8-sig')
assert not d.duplicated(['islet','atoll']).any()
j=d[['islet','atoll']].merge(i,on=['islet','atoll'],how='left',validate='one_to_one')
assert j.area_sqkm.notna().all() and j.area_sqkm.gt(0).all()
# All origin statuses, all latitudes, all islets, no restrictions beyond matching IDs.
# This is more generous than the native, nonoverlapping, complete-trait test.
# Source Rmd explicitly replaces NA for unrecorded species with zero.
X=d.drop(columns=['islet','atoll']);assert set(np.unique(X.to_numpy()[~pd.isna(X.to_numpy())])) <= {0,1,2}
# Author Rmd defines 1 native and 2 introduced. Keep both and report separately.
NATIVE=X.eq(1);X=X.fillna(0).gt(0)
q=pyreadr.read_r(a.wcvp);n=q[next(iter(q))];_,M,alias,accepted=taxon_registry(n)
H=pd.read_csv(a.hosts);nod=set(H[H.nod_strains.ge(2)].genus)
mapping=[]
for name in X.columns:
    h=name.replace('_',' ');g=host_genus(h,M,alias,accepted)
    mapping.append(dict(source_column=name,accepted_fabaceae_genus=g,nod_supported=g in nod))
mapping=pd.DataFrame(mapping);mapping.to_csv(out/'TAXON_MAP.csv',index=False)
rows=[]
for g,grp in mapping[mapping.nod_supported].groupby('accepted_fabaceae_genus'):
    y=X[grp.source_column].any(axis=1);yn=NATIVE[grp.source_column].any(axis=1)
    rows.append(dict(genus=g,islets_present=int(y.sum()),atolls_present=int(d.atoll[y].nunique()),native_islets=int(yn.sum()),native_atolls=int(d.atoll[yn].nunique()),source_species_columns=len(grp),eligible_marginal=bool(y.sum()>=8),eligible_native=bool(yn.sum()>=8)))
t=pd.DataFrame(rows,columns=['genus','islets_present','atolls_present','native_islets','native_atolls','source_species_columns','eligible_marginal','eligible_native']);t.to_csv(out/'GENUS_SUPPORT.csv',index=False)
n_eligible=int(t.eligible_marginal.sum());upper_pairs=n_eligible*(n_eligible-1)//2
summary=dict(source='Steibl & Russell doi:10.17608/k6.auckland.24002277.v2',islets=len(d),atolls=d.atoll.nunique(),species_columns=X.shape[1],
    max_islet_area_km2=float(j.area_sqkm.max()),islets_under_20km2=int(j.area_sqkm.lt(20).sum()),
    matched_fabaceae_source_columns=int(mapping.accepted_fabaceae_genus.notna().sum()),
    nod_supported_genera=len(t),marginal_eligible_genera=n_eligible,max_possible_pairs=upper_pairs,native_eligible_genera=int(t.eligible_native.sum()),native_max_possible_pairs=int(t.eligible_native.sum()*(t.eligible_native.sum()-1)//2),
    pre_registered_min_genera=10,pre_registered_min_pairs=30,
    status='support_stop' if n_eligible<10 or upper_pairs<30 else 'need_native_provenance_overlap_and_pair_support',
    note='Generous upper bound among resolved names: all origin statuses and regions, no phylogeny or traits or overlap exclusions; no associations evaluated.')
(out/'SUPPORT.json').write_text(json.dumps(summary,indent=2)+'\n')
print('V110_MARGINAL_SUPPORT',json.dumps(summary));print(t.to_string(index=False))
