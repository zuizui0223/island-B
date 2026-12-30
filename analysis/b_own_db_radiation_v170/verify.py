"""Local partition selftest and independent aggregate regression verification."""
import argparse,gzip,json,pathlib,sys
import numpy as np
from scipy.stats import t
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v160'))
from tree_index import Tree
from partition_core import partition,descendant_counts
def selftest():
    tr=Tree('(((Alpha_aa:1,Alpha_bb:1):1,Alpha_cc:2):1,(Beta_aa:2,Beta_bb:2):1);')
    aa,bb,cc=[tr.byname[x] for x in ['Alpha aa','Alpha bb','Alpha cc']]
    z=partition(tr,[aa,bb],tr.ntips);assert z[aa]==z[bb] and len(set(z.values()))==1
    z=partition(tr,[aa,cc],tr.ntips);assert len(set(z.values()))==2
    # Pruning an unseen tip permits merging; that is precisely the sensitivity.
    total=descendant_counts(tr,{'Alpha aa','Alpha cc','Beta aa','Beta bb'})
    z=partition(tr,[aa,cc],total);assert len(set(z.values()))==1
    assert partition(tr,[],tr.ntips)=={}
def verify(d):
    selftest();receipt=d['partition_receipt']['panels']
    for name in ['full_2026','own_pruned_2026','shared_2026','shared_2018']:
        q=receipt[name];assert q['known_tree_rows']==q['units']+q['surplus'] and q['strict_species_rows']==q['strict_units']+q['strict_surplus']
        assert q['strict_surplus']<=q['surplus'] and q['strict_ge3_units']<=q['strict_multi_tip_units']
    assert receipt['full_2026']['known_tree_rows']==receipt['own_pruned_2026']['known_tree_rows']
    assert receipt['shared_2026']['known_tree_rows']==receipt['shared_2018']['known_tree_rows']
    assert receipt['full_2026']['units']>=receipt['own_pruned_2026']['units']
    for name in ['coordinate_only','reported_guild','height_max','seed_mass_mean']:
        q=receipt[name];assert q['within_pair_groups']>=q['both_pair_groups'] and q['both_pair_islands']<=q['islands']
    a=d['topology_agreement'];assert a['same_unit_count']<=a['keys'] and a['same_strict_surplus']<=a['keys']
    seen=set();nfit=nt=0;shared={}
    for p in d['panels']:
        key=(p['axis'],p['protocol']);assert key not in seen;seen.add(key)
        f=p['fit'];s=f['support'];assert s['endemic_species_island_rows']<=s['species_island_rows']
        if p['axis'] in ('shared_2026','shared_2018'):shared[p['axis'],p['protocol']]=s
        if f['status']!='fit':continue
        nfit+=1;x=f['predictors'];y=f['responses'];k=len(x);M=np.asarray(f['matrix']);assert np.allclose(M,M.T) and M.shape==(k+len(y),)*2
        bread=np.linalg.inv(M[:k,:k]);B=bread@M[:k,k:]
        for q in f['tests']:
            labels=q['response'].split(' minus ');b=B[:,y.index(labels[0])]
            if len(labels)==2:b=b-B[:,y.index(labels[1])]
            i=x.index(q['predictor']);est=b[i];assert np.isclose(q['beta'],est,atol=1e-8)
            C=bread@np.asarray(f['pooled_cov'][q['response']])@bread;var=C[i,i]
            if var>0:
                se=np.sqrt(var);df=f['df'];crit=t.ppf(.975,df)
                assert np.isclose(q['se'],se,rtol=1e-7,atol=1e-8)
                assert np.isclose(q['p'],2*t.sf(abs(est/se),df),atol=1e-10)
                assert np.isclose(q['lo'],est-crit*se,atol=1e-8) and np.isclose(q['hi'],est+crit*se,atol=1e-8)
            else:assert 'p' not in q
            nt+=1
        for typ in (False,True):
            ts=[t for t in f['tests'] if (' minus ' in t['response'])==typ and 'p' in t];h=0
            for j,q in enumerate(sorted(ts,key=lambda z:z['p'])):
                h=max(h,min(1,(len(ts)-j)*q['p']));assert np.isclose(h,q['p_holm_panel'])
        if 'held' in p:
            for fold in p['held']['folds']:
                assert fold['islands']>=1 and fold['rows']>=30
    for prot in ['geography','multi_species_cluster_share']:assert shared['shared_2026',prot]==shared['shared_2018',prot]
    print(f'PASS partition arithmetic and synthetic tree; {nfit}/{len(seen)} fitted panels, {nt} aggregate coefficient/contrast checks.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True,type=pathlib.Path);a=p.parse_args();b=a.results.read_bytes();verify(json.loads(gzip.decompress(b) if a.results.suffix=='.gz' else b))
