"""Recover the frozen v9 panel locally. Never use protected source in public CI."""
import argparse, hashlib, pickle, zipfile
from pathlib import Path
import os
import numpy as np
import pandas as pd

ARCHIVE="b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999"
INPUTS={
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
 'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
 'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
 'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
 'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=['flower_primary_color','floral_form','floral_symmetry']
def genus(s):return s.split()[0]
def main(archive,output):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true', 'Owner-local source only'
    os.umask(0o077)
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ARCHIVE
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for p,h in INPUTS.items():assert hashlib.sha256(z.read(p)).hexdigest()==h
        paths=list(INPUTS)
        def read(i,cols=None):
            p=paths[i]
            return pd.read_csv(z.open(p),compression='gzip' if p.endswith('.gz') else None,usecols=cols)
        ledger=read(0,['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality'])
        flora=read(1,['island_id','accepted_species']); geo=read(2); src=read(3); mainland=read(4,['entity_ID','work_species'])
    t=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna()&~ledger.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    d=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS)[TRAITS]
    assert len(d)==2234
    profiles=sorted(set(map(tuple,d.to_numpy()))); assert len(profiles)==100
    idx={p:i for i,p in enumerate(profiles)}
    ids={str(s):idx[tuple(row)] for s,row in zip(d.index,d.to_numpy())}
    counts=[len({genus(s) for s,j in ids.items() if j==k}) for k in range(100)]
    rare=np.array(counts)<=2; common=np.array(counts)>=26
    assert (rare.sum(),common.sum())==(37,11)
    a=np.array(profiles); adj=((a[:,None,:]!=a[None,:,:]).sum(axis=2)<=1).astype(float)
    f=flora[flora.accepted_species.isin(ids)].copy()
    assert not f.isna().any().any() and not f.duplicated(['island_id','accepted_species']).any()
    sizes=f.groupby('island_id').accepted_species.nunique()
    eligible=set(sizes[sizes>=30].index); f=f[f.island_id.isin(eligible)]
    assert len(eligible)==928 and len(f)==81635
    loc=geo[['island_id','analysis_regime','spatial_block']].drop_duplicates().set_index('island_id')
    assert loc.index.is_unique and eligible<=set(loc.index)
    alt={}
    for mode in ['geo_k10','geo50_climate10']:
        alt[mode]=src[src.source_mode.eq(mode)].sort_values('source_rank').groupby('island_id').entity_ID.agg(tuple).to_dict()
    src=src[src.island_id.isin(eligible)&src.source_mode.eq('geo_k5')&src.source_rank.between(1,5)]
    assert not src.duplicated(['island_id','source_rank']).any()
    donors=src.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict()
    assert all(len(set(donors[i]))==5 for i in eligible)
    gift=mainland[mainland.work_species.isin(ids)].groupby('entity_ID').work_species.agg(set).to_dict()
    flor=f.groupby('island_id').accepted_species.agg(set).to_dict()
    focus=sorted(i for i in eligible if loc.at[i,'analysis_regime'] in ['northern_midlatitude','tropical'] and min(len({genus(s) for s in set().union(*(gift.get(j,set()) for j in donors[i]))-flor[i]}),len({genus(s) for s in flor[i]}))>=15)
    assert len(focus)==848
    env=geo.drop_duplicates().set_index('island_id').loc[focus]
    with output.open('xb') as f:pickle.dump((ids,adj,rare,common,flor,focus,donors,gift,env,alt),f)
    print('Verified input archive and five member digests; 2234 species, 848 islands.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('output',type=Path);a=p.parse_args();main(a.archive,a.output)
