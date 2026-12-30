"""CI re-estimates anonymous pooled coefficients; source/raw joins remain owner-local."""
import argparse,gzip,json,pathlib
import numpy as np
MOD=['outer_gap','inner_gap','within_fragment','within_climate']
TARGET=['autonomous_capacity__'+k for k in MOD]
def verify(d):
    seen=set();fits=checks=0;primary=[];secondary=[];historical=[]
    assert d['assays']['source_species']==10
    assert d['assays']['hawaii_table_means']==8
    assert d['network']['ogasawara_original_rows']==2745
    assert d['network']['lotus_positive_legitimate_species_pairs']==3
    assert len(d['network']['emln_original_scan'])>=25
    assert d['network']['all_native_expanded']['edges']-d['network']['all_native_old']['edges']==d['network']['new_unique_native_edges']
    assert len(d['panels'])==35
    assert d['v165_assays']['original_assays']==4
    assert d['v165_assays']['hand_cross_not_supplementation']
    assert d['v165_network']['all_native_expanded']['edges']-d['network']['all_native_expanded']['edges']==d['v165_network']['new_unique_native_edges_over_v164']
    for p in d['panels']:
        k=(p['scope'],p['axis']);assert k not in seen;seen.add(k)
        aa,b=p['baseline'],p['extended'];assert aa['support']==b['support']
        assert p['moderators']==MOD
        for m in (aa,b):
            s=m['support'];f=m['result']
            assert (f['n'],f['islands'],f['genera'],f['blocks'])==(s['rows'],s['islands'],s['genera'],s['blocks'])
            assert f['endemic_species_rows']==s['endemic_species_island_rows']<=s['species_island_rows']
            if f['status']!='fit':continue
            assert s['islands']>=30 and s['blocks']>=15 and s['rows']>=200 and s['genera']>=20
            z=f['anonymous_moments'];X=z['predictors'];Y=z['responses'];M=np.asarray(z['matrix']);n=len(X)
            assert M.shape==(n+len(Y),n+len(Y)) and np.allclose(M,M.T)
            beta=np.linalg.solve(M[:n,:n],M[:n,n:]);B={y:dict(zip(X,beta[:,i])) for i,y in enumerate(Y)}
            for y,t in f['driver_blocks']['slopes'].items():
                for x,v in t.items():assert np.isclose(B[y][x],v,rtol=1e-8,atol=1e-8)
            for t in f['models']:
                y=t['response'];x=t['predictor']
                if ' minus ' in y:
                    u,v=y.split(' minus ');est=B[u][x]-B[v][x]
                else:est=B[y][x]
                assert np.isclose(t['beta'],est,rtol=1e-8,atol=1e-8);checks+=1
            assert (set(TARGET)<=set(X))==(m is b)
            fits+=1
        ts=[t for t in b['result'].get('models',[]) if t['predictor'] in TARGET]
        (primary if p['axis'] in ['coordinate_only','seed_mass_mean'] and p['scope'] in ['all_local_joint','all_projected_not_local'] else secondary).extend(ts)
    for tt,n in [(primary,d['primary_tests']),(secondary,d['secondary_tests'])]:
        assert len(tt)==n
        h=0
        for i,t in enumerate(sorted(tt,key=lambda t:t['p'])):
            h=max(h,min(1,(len(tt)-i)*t['p']));assert np.isclose(t['p_holm'],h)
    print('PASS',len(seen),'paired support panels;',fits,'anonymous moment refits;',checks,'coefficient and paired contrast checks;',len(primary),'primary /',len(secondary),'secondary /',len(historical),'legacy historical tests unchanged.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);a=p.parse_args();q=pathlib.Path(a.results)
    verify(json.loads(gzip.decompress(q.read_bytes()) if q.suffix=='.gz' else q.read_bytes()))
