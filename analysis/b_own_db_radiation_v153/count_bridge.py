"""Own DB full count vs coordinate/trait matched count bridge.
This complements, does not replace, exact common-species comparison.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v150'))
import compare_drivers as v
from integrate import load_sources,union,fit_context
j=v.j
def main(a):
    for k,h in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==h,k
    sources,receipts=load_sources(a);u=union(list(sources.values()))
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    c['island_id']=c.island_id.astype(str)
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    r={'source_pins':v.PINS,'scope':'Documented full native/endemic counts and fractions from own status ledger (not speciation or colonization rates). Refit identical geographic drivers on full and matched species; compare full vs matched endemic count on the same island-genus rows. Actual nonfocal interaction union only on source-covered islands, no zeros assigned.','globi_full_scan_integrated':'globi' in sources,'source_receipts':receipts,'status_eligible_rows':len(s),'documented_native_status_rows':len(known),'documented_endemic_rows':int(known.is_endemic.sum()),'panels':[]}
    q=c.merge(g,on='island_id',validate='many_to_one');q['n_species']=q.known_n;q['endemic_n_matched']=q.endemic_n
    q['endemic_full']=np.log1p(q.endemic_n);q['native_full']=np.log1p(q.known_n);q['endemic_fraction']=q.endemic_n/q.known_n;q['status_coverage']=q.known_n/q.all_n
    q=v.bio.background(s,T['reported'],q,threshold=10)
    for n in [1,3]:
        for scope,d in [('all',q),('remote_300km',q[q.distance_to_continent_km.ge(300)])]:
            z=d[d.known_n.ge(n)]
            p={'panel':'all_documented_status','scope':scope,'minimum_native_congeners':n,'coverage_before_repeat_genus':{'rows':len(z),'islands':int(z.island_id.nunique())}}
            p['count_fit']=v.fit_panel(z,['endemic_full','native_full'],base,v.GROUPS,with_cv=True,store_moment=(n==3 and scope=='all'))
            p['fraction_fit']=v.fit_panel(z,['endemic_fraction'],base+['native_full'],v.GROUPS,with_cv=True)
            p['actual_context_fit']=fit_context(z,['endemic_full','native_full'],base,u,store=False)
            r['panels'].append(p);f=p['count_fit']['fit'];print('FULL_COUNT',n,scope,f['n'],f['neighborhoods'],f['status'],flush=True)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        m=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(m['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    cent=cent[cent.n_cells.ge(3)]
    for trait_mode,axis in [('reported','coordinate_only'),('reported','pollination'),('strict','pollination')]:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        d=cent.merge(T[trait_mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        zz,_=j.build(d,m['env'],c,fields,3);zz=zz.merge(g,on='island_id',validate='many_to_one');zz=v.bio.background(s,T[trait_mode],zz,threshold=10)
        ys=['full_documented_endemic','endemic','raw','excess']+(['functional'] if fields else [])
        xs=base+['coordinate_coverage','log_pool','mean_log_cells']+(['trait_coverage'] if fields else [])
        p={'panel':'same_island_genus_full_vs_matched_endemic','axis':axis,'trait_mode':trait_mode,'coverage_before_repeat_genus':{'rows':len(zz),'islands':int(zz.island_id.nunique())},'fit':v.fit_panel(zz,ys,xs,v.GROUPS,with_cv=True,store_moment=(trait_mode=='reported'))}
        p['actual_context_fit']=fit_context(zz,ys,xs,u,store=False);r['panels'].append(p);f=p['fit']['fit'];print('MATCHED_COUNT_BRIDGE',axis,trait_mode,f['n'],f['neighborhoods'],f['status'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(r,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('status','traits','geo','raster','effort','key','sealed','output','eu','eu-receipt','wol','wol-receipt','globi','globi-receipt'):p.add_argument('--'+k)
    main(p.parse_args())
