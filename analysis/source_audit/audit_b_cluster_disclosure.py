#!/usr/bin/env python3
"""Owner-local structural disclosure audit. Never reconstruct or output island values.
Use frozen membership only and authenticate the prior capsule without printing its vectors.
No privacy guarantee, source permission, data release or new biological fit.
"""
import argparse, collections, hashlib, itertools, json, os, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx

ARCHIVE = 'b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
CAPSULE = '715b72cd12be99ab01f1160a89083edc09904607994e4aac484533994a0137bc'
INPUTS = {
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz': ('9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745', ['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality']),
 'fixed/canonical/input/chapter1_status_flora.csv.gz': ('6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a', ['island_id','accepted_species']),
 'fixed/isolation/results/purpose_shortest_island_data.csv': ('9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a', ['island_id','analysis_regime','spatial_block']),
 'fixed/source/result/island_source_assignments.csv.gz': ('8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44', ['island_id','source_mode','source_rank','entity_ID']),
 'fixed/source/source/gift_native_mainland_flora.csv.gz': ('3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef', ['entity_ID','work_species'])}
TRAITS = ['flower_primary_color','floral_form','floral_symmetry']

def digest(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def graph_stats(pairs):
    # Every island is one edge of a bipartite multigraph. Parallel edges count
    # as separate islands. The signed node-edge incidence matrix represents
    # the constraints if group membership and exact group means are known.
    edges = [(('block',str(b)),('source',str(s))) for b,s in pairs]
    c = collections.Counter(edges)
    graph = nx.Graph(); graph.add_edges_from(c)
    degrees = collections.Counter(itertools.chain.from_iterable(edges))
    singletons = [degrees[u]==1 or degrees[v]==1 for u,v in edges]
    both = [degrees[u]==1 and degrees[v]==1 for u,v in edges]
    bridges = {frozenset(e) for e in nx.bridges(graph)}
    identifiable = [c[u,v]==1 and frozenset((u,v)) in bridges for u,v in edges]
    assert all(not a or b for a,b in zip(singletons,identifiable))
    rank = len(graph)-nx.number_connected_components(graph)
    # Independent numerical cross-check: an edge coordinate is uniquely
    # determined iff its unit vector lies in the row space. No data values.
    nodes = {v:i for i,v in enumerate(graph)}
    a = np.zeros((len(nodes),len(edges)))
    for j,(u,v) in enumerate(edges): a[nodes[u],j]=1; a[nodes[v],j]=-1
    _,sing,vh = np.linalg.svd(a,full_matrices=False)
    nr = int((sing>1e-10).sum()); assert nr==rank
    leverage = (vh[:nr]**2).sum(axis=0)
    assert np.array_equal(np.isclose(leverage,1,rtol=0,atol=1e-9),identifiable)
    group = {}
    for side in ('block','source'):
        d = [n for k,n in degrees.items() if k[0]==side]
        group[side] = {'groups':len(d),'singleton_groups':sum(x==1 for x in d),
            'groups_lt3':sum(x<3 for x in d),'groups_lt5':sum(x<5 for x in d),
            'islands_in_groups_lt3':sum(x for x in d if x<3),'islands_in_groups_lt5':sum(x for x in d if x<5)}
    return {'islands':len(edges),'groups':group,'islands_in_any_singleton_group':sum(singletons),
        'islands_in_both_singleton_groups':sum(both),'conditionally_identifiable_island_coordinates':sum(identifiable),
        'additional_identifiable_beyond_singletons':sum(identifiable)-sum(singletons),
        'constraint_rank':rank,'underdetermined_dimensions':len(edges)-rank,
        'graph_svd_agree':True}

def fixture():
    # Cycle, bridge joining two cycles, singleton and parallel edges.
    cycle=[('a','x'),('a','y'),('b','x'),('b','y')]
    second=[('c','z'),('c','w'),('d','z'),('d','w')]
    assert graph_stats(cycle)['conditionally_identifiable_island_coordinates']==0
    v=graph_stats(cycle+second+[('b','z')]);assert v['conditionally_identifiable_island_coordinates']==1 and v['additional_identifiable_beyond_singletons']==1
    assert graph_stats([('a','x'),('a','x')])['conditionally_identifiable_island_coordinates']==0
    assert graph_stats([('a','x')])['islands_in_both_singleton_groups']==1

def run(archive,capsule):
    fixture();assert digest(archive)==ARCHIVE and digest(capsule)==CAPSULE
    cap=json.loads(capsule.read_bytes());assert not cap['rights_cleared'] and cap['cluster_vectors_author_only']
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for p,(h,_) in INPUTS.items():assert hashlib.sha256(z.read(p)).hexdigest()==h
        def read(p):return pd.read_csv(z.open(p),compression='gzip' if p.endswith('.gz') else None,usecols=INPUTS[p][1])
        ledger,f,geo,src,mainland=[read(p) for p in INPUTS]
    assert set(f.columns)=={'island_id','accepted_species'}
    t=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna()&~ledger.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    ref=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS);assert len(ref)==2234
    f=f[f.accepted_species.isin(ref.index)].copy();assert not f.duplicated(['island_id','accepted_species']).any()
    n=f.groupby('island_id').accepted_species.nunique();eligible=set(n[n>=30].index);f=f[f.island_id.isin(eligible)];assert len(eligible)==928 and len(f)==81635
    geo=geo.drop_duplicates();assert not geo.island_id.duplicated().any();loc=geo.set_index('island_id')
    src=src[src.island_id.isin(eligible)&src.source_mode.eq('geo_k5')&src.source_rank.between(1,5)];assert not src.duplicated(['island_id','source_rank']).any()
    donors=src.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict();assert all(len(donors[i])==len(set(donors[i]))==5 for i in eligible)
    gift=mainland[mainland.work_species.isin(ref.index)].groupby('entity_ID').work_species.agg(set).to_dict()
    def genera(names):
        g=set()
        for s in names:
            w=str(s).strip().split()
            if len(w)>=2 and w[0][0].isalpha():g.add(w[0])
        return g
    rows=[]
    for i,x in f.groupby('island_id'):
        names=set(x.accepted_species);donor=set().union(*(gift.get(j,set()) for j in donors[i]))-names
        if min(len(genera(names)),len(genera(donor)))<15:continue
        rows.append((str(loc.at[i,'analysis_regime']),str(loc.at[i,'spatial_block']),str(donors[i][0])))
    assert len(rows)==927
    df=pd.DataFrame(rows,columns=['region','block','source']);out={}
    for reg,p in cap['panels'].items():
        q=df[df.region.eq(reg)];support={'islands':len(q),'blocks':q.block.nunique(),'sources':q.source.nunique()};assert support==p['support']
        if not p['estimable']:
            assert not p['cluster_means'];out[reg]={'support':support,'vectors_present':False};continue
        for cl,m in p['cluster_means'].items():assert all(len(v)==q[cl].nunique() for v in m.values())
        out[reg]={'support':support,'vectors_present':True,**graph_stats(list(zip(q.block,q.source)))}
    measured=[p for p in out.values() if p['vectors_present']]
    totals={k:sum(p[k] for p in measured) for k in ('islands','islands_in_any_singleton_group','islands_in_both_singleton_groups','conditionally_identifiable_island_coordinates','additional_identifiable_beyond_singletons','constraint_rank','underdetermined_dimensions')}
    return {'schema_version':1,'source_archive_sha256':ARCHIVE,'private_capsule_sha256':CAPSULE,'all_five_input_hashes_verified':True,'matched_pairs':927,'reportable_islands':totals['islands'],'panels':out,'totals':totals,'group_membership_assumed_known_for_identifiability':True,'individual_score_values_reconstructed':False,'capsule_vectors_exported':False,'synthetic_graph_tests_passed':4,'new_biological_fits':0,'rights_cleared':False,'reviewer_access_authorized':False,'public_vector_release_recommended':False}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,required=True);p.add_argument('--capsule',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--authorized-local-inputs',action='store_true');a=p.parse_args();os.umask(0o077)
    assert a.authorized_local_inputs and os.environ.get('GITHUB_ACTIONS','').lower()!='true' and not a.output.exists()
    q=run(a.archive,a.capsule)
    with a.output.open('x') as f:json.dump(q,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(q,sort_keys=True))
