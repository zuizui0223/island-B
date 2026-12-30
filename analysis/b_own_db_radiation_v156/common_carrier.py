"""Actual documented flower / consumption context, matched own species and geography.
Compare geography and interaction blocks on identical support; link absence is never zero.
Historical mainland connection is a supplementary bathymetric indicator, not oceanic origin.
"""
import argparse,json,pathlib,sys,hashlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v155'))
import fit_interactions as f
from past_connectivity_fit import traits_carrier
v,j,fit=f.v,f.j,f.fit
REL=['flower','plant_consumption']
KEYS=['island_id','genus']
GROUPS={**v.GROUPS,**{r:[r+'_diversity'] for r in REL},'past_connectivity':['no_lgm_connection']}

def relation_context(e,q,relation):
    x=f.context(e,q)
    return x.rename(columns={k:relation+'_'+k for k in ['entropy','rarefied20']+f.EFF})

def pair_panel(q,ys,xs,eds,links):
    d=q.copy()
    for r in REL:d=d.merge(relation_context(eds[r],q,r),on=KEYS,validate='one_to_one')
    out=[]
    for metric in ['entropy','rarefied20']:
        z=d.copy()
        focus=[r+'_diversity' for r in REL];eff=[r+'_'+k for r in REL for k in f.EFF]
        for r,k in zip(REL,focus):z[k]=z[r+'_'+metric]
        for historical in [False,True]:
            zz=z.merge(links,on='island_id',validate='many_to_one') if historical else z.copy()
            cov=xs+(['no_lgm_connection'] if historical else [])
            zz=v.clean(zz,ys,cov+eff+focus)
            eff0=[k for k in eff if zz[k].nunique()>1]
            rec={'metric':metric,'historical':historical,'rows':len(zz),'islands':int(zz.island_id.nunique()),'genera':int(zz.genus.nunique()),'constant_effort_controls':[k for k in eff if k not in eff0],'models':{}}
            for name,extra in [('geography_and_effort',[]),('flower_only',[focus[0]]),('consumption_only',[focus[1]]),('both',focus)]:
                rec['models'][name]=fit(zz,ys,cov+eff0+extra,True,groups=GROUPS,moment=True)
            out.append(rec)
    return out

def single_historical(q,ys,xs,eds,links):
    out=[]
    for r in REL:
        z=q.merge(links,on='island_id',validate='many_to_one').merge(relation_context(eds[r],q,r),on=KEYS,validate='one_to_one')
        focus=r+'_diversity';eff=[r+'_'+k for k in f.EFF]
        for metric in ['entropy','rarefied20']:
            zz=z.copy();zz[focus]=zz[r+'_'+metric]
            xx=xs+['no_lgm_connection'];zz=v.clean(zz,ys,xx+eff+[focus]);eff0=[k for k in eff if zz[k].nunique()>1]
            out.append({'relation':r,'metric':metric,'rows':len(zz),'islands':int(zz.island_id.nunique()),'genera':int(zz.genus.nunique()),'models':{'present':fit(zz,ys,xs+eff0+[focus],True,groups=GROUPS,moment=True),'past_present':fit(zz,ys,xx+eff0+[focus],True,groups=GROUPS,moment=True)}})
    return out

def main(a):
    s,known,c,T,g=f.load_public_own(a);raw,mat,receipts=f.read_sources(a,s)
    eds={'flower':f.edges([d for k,d in mat.items() if k!='nonflower'],'flower'),'plant_consumption':f.edges(mat['nonflower'],'plant_consumption')}
    links=pd.read_csv(a.past_match,dtype={'island_id':str});assert len(links)==4526 and links.island_id.is_unique and set(links.no_lgm_connection)=={0,1}
    assert set(links.columns)=={'island_id','no_lgm_connection'}
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    q=f.attach(f.mk_full(c),g,s,T['reported'])
    out={'scope':'Strict geographic match and exact native-status species match; documentary positive edges only. Every response within each model is measured on the identical genus-island species support. Compare both interaction contexts on their intersection, with independent effort proxies and fixed rarefaction to 20 links, genus fixed effects and equal total island weight. Historical control restricted to matched islands. Not causal speciation or measured fitness.','source_pins':{k:v.PINS[k] for k in ['status','traits','geo','raster','effort']},'source_receipts':receipts,'past_match_sha256':hashlib.sha256(pathlib.Path(a.past_match).read_bytes()).hexdigest(),'panels':[]}
    def run(name,q,ys,xs):
        x={'axis':name,'paired_context':pair_panel(q,ys,xs,eds,links),'single_context_past':single_historical(q,ys,xs,eds,links)}
        out['panels'].append(x);print('COMMON',name,[(p['metric'],p['historical'],p['rows'],p['islands'],p['models']['both']['status']) for p in x['paired_context']],flush=True)
    run('known_native_count_min3',q[q.known_n.ge(3)],['endemic_full','native_full'],base)
    run('known_native_fraction_min3',q[q.known_n.ge(3)],['endemic_fraction'],base+['native_full'])
    for mode in ('reported','strict'):
        qq=f.attach(traits_carrier(known,c,T[mode],3),g,s,T[mode])
        run('pollination_trait_'+mode,qq,['endemic','functional'],base+['trait_coverage'])
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','flower','flower-receipt','eu','eu-receipt','wol','wol-receipt','nonflower','nonflower-receipt','past-match','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
