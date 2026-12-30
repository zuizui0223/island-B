"""CI: verify aggregate refits, coefficient contrasts, multiple testing and matched support."""
import argparse,gzip,json,pathlib,math
import numpy as np
def verify(d):
    seen=set();fits=0;checks=0;primary=[]
    assert d['carrier_support']['coordinate_dated']['islands']==107
    assert len(d['panels'])==(30 if d.get('completion','').startswith('local panels complete') else 45)
    for p in d['panels']:
        key=(p['scope'],p['design'],p['metric'],p['all_four_metrics']);assert key not in seen;seen.add(key)
        a,b=p['baseline'],p['extended'];assert a['support']==b['support']
        for m in (a,b):
            s=m['support'];f=m['result']
            assert (f['n'],f['islands'],f['genera'],f['blocks'])==(s['rows'],s['islands'],s['genera'],s['blocks'])
            assert f['endemic_species_rows']==s['endemic_species_island_rows']
            assert s['endemic_species_island_rows']<=s['species_island_rows']
            if f['status']!='fit':continue
            assert s['islands']>=30 and s['blocks']>=15 and s['rows']>=200 and s['genera']>=20
            z=f['anonymous_moments'];X=z['predictors'];Y=z['responses'];M=np.asarray(z['matrix']);k=len(X)
            assert M.shape==(k+len(Y),k+len(Y)) and np.allclose(M,M.T)
            beta=np.linalg.solve(M[:k,:k],M[:k,k:])
            B={y:dict(zip(X,beta[:,i])) for i,y in enumerate(Y)}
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
            x=b['result']['anonymous_moments']['predictors']
            assert {'within_climate',p['metric'],'climate_x_partner_fd'}<=set(x)
            assert 'climate_x_partner_fd' not in a['result']['anonymous_moments']['predictors']
            for y,t in p['simple_slopes'].items():assert np.isclose(t['mean_fd'],(t['low_fd']+t['high_fd'])/2)
        if p['scope'] in ['local_native','documented_global_potential_not_local'] and p['design'] in ['reported_disparity','reported_dated'] and p['metric']=='partner_guild_fd' and p['all_four_metrics']:
            primary.extend([t for t in b['result'].get('models',[]) if t['predictor']=='climate_x_partner_fd'])
    assert len(primary)==d['primary_estimable_tests'];h=0
    for i,t in enumerate(sorted(primary,key=lambda z:z.get('p',1))):
        h=max(h,min(1,(len(primary)-i)*t.get('p',1)));assert np.isclose(h,t['p_holm_primary_family'])
    print('PASS',len(seen),'matched panels;',fits,'anonymous moment refits;',checks,'coefficient/contrast checks;',len(primary),'primary Holm tests. Raw data joined owner-locally.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);a=p.parse_args();q=pathlib.Path(a.results);verify(json.loads(gzip.decompress(q.read_bytes()) if q.suffix=='.gz' else q.read_bytes()))
