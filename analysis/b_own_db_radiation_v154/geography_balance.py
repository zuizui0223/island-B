"""Whole own-DB matched carrier, independent of documentary interaction coverage."""
import argparse,hashlib,io,json,pathlib,zipfile
import pandas as pd
from robustness import v,j,fit,deletions
def main(a):
    for k,h in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==h,k
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    c['island_id']=c.island_id.astype(str)
    out={'source_pins':v.PINS,'scope':'Own status/GBIF/trait matched species carrier. No observed-interaction completeness filter. Equal-island WLS with genus fixed effects; full and remote >=300km from mainland (not geological oceanic classification). All available documented native count/fraction separately, not speciation rates.','matched':[],'all_status':[]}
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    q=c.merge(g,on='island_id',validate='many_to_one');q['n_species']=q.known_n;q['endemic_n_matched']=q.endemic_n
    import numpy as np
    q['endemic_full']=np.log1p(q.endemic_n);q['native_full']=np.log1p(q.known_n);q['endemic_fraction']=q.endemic_n/q.known_n;q['status_coverage']=q.known_n/q.all_n
    q=v.bio.background(s,T['reported'],q,threshold=10)
    for n in [1,3]:
        for scope,d in [('global',q),('remote',q[q.distance_to_continent_km.ge(300)])]:
            z=d[d.known_n.ge(n)]
            rec={'min_congeners':n,'scope':scope,'fits':[]}
            for weight in (False,True):
                for ys,xs in [(['endemic_full','native_full'],base),(['endemic_fraction'],base+['native_full'])]:
                    r=fit(z,ys,xs,weight,groups=v.GROUPS,moment=n==3 and scope=='global')
                    rec['fits'].append({'weighted':weight,'responses':ys,'result':r})
                    print('STATUS',n,scope,weight,ys,r['status'],r['n'],r['islands'],flush=True)
            out['all_status'].append(rec)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        m=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(m['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    cent=cent[cent.n_cells.ge(3)].copy()
    for mode,axis in [('reported','coordinate_only'),('reported','pollination'),('strict','pollination')]:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        d=cent.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        q,_=j.build(d,m['env'],c,fields,3);q=q.merge(g,on='island_id',validate='many_to_one');q=v.bio.background(s,T[mode],q,threshold=10)
        xs=[k for a in v.GROUPS.values() for k in a]+v.BASE+(['trait_coverage'] if fields else [])
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        for scope,d in [('global',q),('remote',q[q.distance_to_continent_km.ge(300)])]:
            d=v.clean(d,ys,xs)
            rec={'axis':axis,'trait_mode':mode,'scope':scope,'fits':[]}
            for weight in (False,True):
                r=fit(d,ys,xs,weight,groups=v.GROUPS,moment=(scope=='global' and mode=='reported'))
                z={'weighted':weight,'result':r}
                if weight and r['status']=='fit':z['leave_one_block']=deletions(d,ys,xs,True,r,'block')
                rec['fits'].append(z);print('MATCHED',mode,axis,scope,weight,r['status'],r['n'],r['islands'],flush=True)
            out['matched'].append(rec)
    pathlib.Path(a.output).write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('status','traits','geo','raster','effort','key','sealed','output'):p.add_argument('--'+k,required=True)
    main(p.parse_args())
