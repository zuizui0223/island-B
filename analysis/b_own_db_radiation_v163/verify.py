"""Independent CI refit from anonymous sufficient statistics only."""
import argparse,gzip,json,pathlib
import numpy as np
PRIMARY={'coordinate_only','height_max'}
def verify(d):
    seen=set();checks=0;fits=0;primary=[];secondary=[]
    a=d['input_audit'];assert a['GloPL']['source_records']==2969 and a['GloPL']['accepted_species']==1265
    assert a['GloPL']['source_sha256']=='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
    assert a['Rodger']['source_records']==1528 and a['Rodger']['raw_ratio_verified']==1504 and a['Rodger']['zero_open_excluded']==24
    assert a['Rodger']['source_sha256']=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
    assert d['carrier_support']['coordinate_only']['islands']==107
    assert d['carrier_support']['reported_guild']['islands']==74
    for p in d['panels'] + d.get('historical_no_LGM_sensitivity',[]):
        k=(p['scope'],p['axis'],p.get('design','joint'));assert k not in seen;seen.add(k)
        aa,b=p['baseline'],p['extended'];assert aa['support']==b['support']
        for m in [aa,b]:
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
            fits+=1
        if b['result']['status']=='fit':
            assert set(p['targets'])<=set(b['result']['anonymous_moments']['predictors'])
            assert not set(p['targets'])&set(aa['result']['anonymous_moments']['predictors'])
        if p['scope'] in ['local','projected'] and p['design']=='joint':
            ts=[t for t in b['result'].get('models',[]) if t['predictor'] in p['targets']]
            (primary if p['axis'] in PRIMARY else secondary).extend(ts)
    assert len(d['panels'])==60 and len(seen)==65, len(seen)
    assert d['local_overlap_before_repeated_genus_gate']['all_local']=={'rows':73,'islands':1}
    assert len(primary)==d['primary_estimable_tests'];h=0
    for i,t in enumerate(sorted(primary,key=lambda x:x.get('p',1))):
        h=max(h,min(1,(len(primary)-i)*t.get('p',1)));assert np.isclose(h,t['p_holm_primary_family'])
    if 'secondary_estimable_tests' in d:
        assert len(secondary)==d['secondary_estimable_tests'];h=0
        for i,t in enumerate(sorted(secondary,key=lambda x:x.get('p',1))):
            h=max(h,min(1,(len(secondary)-i)*t.get('p',1)));assert np.isclose(h,t['p_holm_secondary_joint'])
    print('PASS',len(seen),'matched panels;',fits,'anonymous moment refits;',checks,'coefficient/contrast checks;',len(primary),'primary Holm tests;',len(secondary),'secondary joint contrasts.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);a=p.parse_args();q=pathlib.Path(a.results);verify(json.loads(gzip.decompress(q.read_bytes()) if q.suffix=='.gz' else q.read_bytes()))
