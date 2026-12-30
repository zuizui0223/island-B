"""Distinguish historical water isolation from contemporary geographic constraints.
Pooled interaction contrasts use a common scaling; stratified coefficients descriptive.
"""
import argparse,json,pathlib
import numpy as np,pandas as pd
from past_connectivity_fit import load_public_own,mk_full,attach,traits_carrier,v,fit,GROUPS
def main(a):
    s,known,c,T,g=load_public_own(a);link=pd.read_csv(a.match);assert link.island_id.is_unique and set(link.no_lgm_connection)=={0,1}
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    q=attach(mk_full(c),g,s,T['reported']);out={'scope':'Same exact 90% area/unique centroid carrier. LGM disconnected is not geological oceanic. Within-stratum slopes standardized separately are descriptive; direct interaction terms in the pooled common carrier formally test slope differences. Equal-island weights. No post hoc inclusion by effect.','panels':[]}
    for name,d,ys,xs in [('count',q[q.known_n.ge(3)],['endemic_full','native_full'],base),('fraction',q[q.known_n.ge(3)],['endemic_fraction'],base+['native_full'])]+[(mode,attach(traits_carrier(known,c,T[mode],3),g,s,T[mode]),['endemic','functional'],base+['trait_coverage']) for mode in ('reported','strict')]:
        z=d.merge(link,on='island_id',validate='many_to_one');z=v.clean(z,ys,xs+['no_lgm_connection'])
        p={'name':name,'strata':{}}
        for k,t in z.groupby('no_lgm_connection'):
            p['strata'][str(k)]=fit(t,ys,xs,True,groups=v.GROUPS,moment=True)
        # Environment/terrain interactions specifically distinguish climate
        # opportunity and within-island topographic barriers across histories.
        ints=[]
        for x in ['within_climate','within_relief','within_fragment']:
            k=x+'_x_no_lgm';z[k]=(z[x]-z[x].mean())*(z.no_lgm_connection-z.no_lgm_connection.mean());ints.append(k)
        p['pooled']=fit(z,ys,xs+['no_lgm_connection']+ints,True,groups={**GROUPS,'historical_x_environment':ints},moment=True)
        out['panels'].append(p)
        print('STRATUM',name,[(k,t['n'],t['islands'],t['status']) for k,t in p['strata'].items()],p['pooled']['status'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','match','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
