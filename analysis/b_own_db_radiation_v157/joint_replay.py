"""Full verified original GBIF replay; common-species comparison across outcomes.

Geographic, climatic and biotic predictors on identical rows within each panel.
Own raw evidence stays private; output is anonymous whole-panel cross-products only.
No-LGM connection is historical potential connection, not geological origin.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v156'),str(ROOT/'b_own_db_radiation_v155')]
import common_carrier as cc
import fit_interactions as f
from past_cv import cv
from seal import decrypt
v,j,fit=f.v,f.j,f.fit
KEYS=['island_id','genus']
PAST={**v.GROUPS,'past_connectivity':['no_lgm_connection']}
ALL={**PAST,**{r:[r+'_diversity'] for r in f.REL}}
PINS={'sealed_zip':'4747c6b0c9569008432cd304c017c85b70ef34fad2f57af56280157ad75e6b4b','recovery_zip':'f295fe4ff80db4299a21c10f3546b393076f59cd75a4620b78aeed71b474f7e1'}
EXPECTED={'source_universe':103,'exact_archives':103,'verified_original_rows':120388699,'unique_GBIF_records':43422124,'unique_species_island_cells':21716129}
def load_centroids(a,known):
    for k,x in PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==x
    with zipfile.ZipFile(a.recovery_zip) as z:
        rr=json.loads(z.read('full_recovery_receipt.json'));assert rr==EXPECTED
        audit=json.loads(z.read('archive_recovery_audit.json'))
    with zipfile.ZipFile(a.sealed_zip) as z:
        assert json.loads(z.read('full_recovery_receipt.json'))==rr
        meta_outer=json.loads(z.read('centroid_receipt.json'));sealed=z.read('derived_centroids.sealed')
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,key))) as z:
        meta=json.loads(z.read('receipt.json'));assert meta==meta_outer
        panels={}
        for m in meta['panels']:
            if m['name']!='climate':continue
            d=pd.read_csv(z.open(m['member']),low_memory=False)
            assert len(d)==m['centroids'] and d.island_id.nunique()==m['islands'] and not d.duplicated(['island_id','species']).any()
            d=d.merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
            panels[m['unc']]=(d,m)
    return panels,rr,meta_outer

def support(d):
    return {'rows':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'blocks':int(d.block.nunique()),'species_island_rows':int(d.n_species.sum()),'endemic_species_island_rows':int(d.endemic_n_matched.sum())}
def model(d,ys,xs,groups,do_cv=False):
    d=v.clean(d,ys,xs);r=fit(d,ys,xs,True,groups=groups,moment=True)
    assert r['n']==len(d)
    return {'support':support(d),'result':r,'cv':cv(d,ys,xs,groups) if do_cv and r['status']=='fit' else None}

def paired_models(d,ys,xs,groups,add,do_cv=False):
    d=v.clean(d,ys,xs+add)
    return {'baseline':model(d,ys,xs,groups,do_cv),'extended':model(d,ys,xs+add,groups,do_cv)}
def context_panel(q,ys,xs,e,r,links,do_cv):
    ctx=cc.relation_context(e,q,r)
    d=q.merge(ctx,on=KEYS,validate='one_to_one')
    out=[]
    for typ in ['entropy','rarefied20']:
        key=r+'_diversity';eff=[r+'_'+k for k in f.EFF]
        z=d.copy();z[key]=z[r+'_'+typ]
        for historical in (False,True):
            zz=z.merge(links,on='island_id',validate='many_to_one') if historical else z.copy()
            xx=xs+(['no_lgm_connection'] if historical else [])
            zz=v.clean(zz,ys,xx+eff+[key]);active=[k for k in eff if zz[k].nunique()>1]
            p=paired_models(zz,ys,xx+active,ALL,[key],do_cv and typ=='entropy')
            out.append({'metric':typ,'historical':historical,'constant_effort_controls':[k for k in eff if k not in active],**p})
    return out

def direct_panel(e,base,cent,c,g,s,T,fields,env,ys,xs,links):
    eligible=base.dropna(subset=list(fields))
    d,p=f.direct(e,eligible,2)
    if p.empty:return {'pairs':0,'islands':0,'result':None}
    q,_=j.build(d,env,c,fields,2);q=q.merge(p,on=KEYS,validate='one_to_one')
    nc=cent.groupby(KEYS).size().rename('n_coord_full').reset_index()
    nt=eligible.groupby(KEYS).size().rename('n_trait_full').reset_index()
    q=q.merge(nc,on=KEYS,validate='one_to_one').merge(nt,on=KEYS,validate='one_to_one')
    assert q.n_species.le(q.n_trait_full).all() and q.n_trait_full.le(q.n_coord_full).all()
    q['coordinate_coverage']=q.n_coord_full/q.known_n
    q['trait_coverage']=q.n_trait_full/q.n_coord_full
    q['interaction_coverage']=q.n_species/q.n_trait_full
    q=f.attach(q,g,s,T)
    y=ys+['partner_sorensen','partner_excess','partner_group_js']
    x=xs+['interaction_coverage','mean_log_partner_count','log_documented_pool']
    return {'pairs':int(p.n_pairs.sum()),'islands':int(p.island_id.nunique()),'result':model(q,y,x,v.GROUPS),'historical':model(q.merge(links,on='island_id',validate='many_to_one'),y,x+['no_lgm_connection'],PAST)}

def main(a):
    s,known,c,T,g=f.load_public_own(a);raw,native,receipts=f.read_sources(a,s)
    panels,rr,metadata=load_centroids(a,known)
    links=pd.read_csv(a.past_match,dtype={'island_id':str});assert len(links)==4526 and links.island_id.is_unique and set(links.no_lgm_connection)=={0,1}
    eds={'flower':f.edges([d for k,d in native.items() if k!='nonflower'],'flower')}
    eds.update({r:f.edges(native['nonflower'],r) for r in f.REL if r!='flower'})
    out={'scope':'Verified exact global GBIF replay. Four climate centroid axes, raw squared between-congener disparity and availability-adjusted excess. Endemic count and reproductive trait disparity measured on identical species. Historical prior strict exact geographic match. Documentary nonfocal positive interactions are not negative records, frequencies or fitness. Equal total island weight and genus FE, two-way clustered intervals, outcome-blind held-block prediction. No proof of speciation, adaptation, or causality.','source_run':52652263212,'artifact_pins':PINS,'recovery':rr,'centroid_metadata':metadata,'source_receipts':receipts,'source_pins':{k:v.PINS[k] for k in ['status','traits','geo','raster','effort']},'past_match_sha256':hashlib.sha256(pathlib.Path(a.past_match).read_bytes()).hexdigest(),'panels':[]}
    specs=[(500,'reported','coordinate_only',3,3),(500,'reported','pollination',3,3),(500,'strict','pollination',3,3),(500,'reported','floral',3,3),(500,'reported','floral_pollination',3,3),(500,'reported','mating',3,3),(500,'reported','compatibility',3,3),(500,'reported','pollination',5,3),(1000,'reported','pollination',3,3)]
    for unc,mode,axis,mc,ns in specs:
        cent,meta=panels[unc];cent=cent[cent.n_cells.ge(mc)].copy()
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        base=cent.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        # Never drop missing traits before build: its n_coord denominator needs all centroid species.
        q,sp=j.build(base,meta['env'],c,fields,ns)
        if q.empty:continue
        if fields:assert (q.trait_coverage<1).any()
        q=f.attach(q,g,s,T[mode])
        xs=[k for z in v.GROUPS.values() for k in z]+v.BASE+(['trait_coverage'] if fields else [])
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        primary=unc==500 and mc==3 and axis in ['coordinate_only','pollination']
        past=q.merge(links,on='island_id',validate='many_to_one')
        rec={'axis':axis,'mode':mode,'uncertainty_m':unc,'min_cells':mc,'min_congeners':ns,'carrier':sp,'global':model(q,ys,xs,v.GROUPS,primary),'historical':paired_models(past,ys,xs,PAST,['no_lgm_connection'],primary),'no_lgm_connection':model(past[past.no_lgm_connection.eq(1)],ys,xs,v.GROUPS,primary),'remote_300km':model(q[q.distance_to_continent_km.ge(300)],ys,xs,v.GROUPS,False)}
        if primary:
            rec['relations']=[]
            for r,e in eds.items():
                rec['relations'].append({'relation':r,'context':context_panel(q,ys,xs,e,r,links,axis=='pollination' and mode=='reported'),'direct':direct_panel(e,base,cent,c,g,s,T[mode],fields,meta['env'],ys,xs,links)})
            rec['both_flower_consumption']=cc.pair_panel(q,ys,xs,eds,links)
        print('JOINT',unc,mode,axis,mc,rec['global']['support'],rec['historical']['extended']['result']['status'],flush=True)
        out['panels'].append(rec)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','flower','flower-receipt','eu','eu-receipt','wol','wol-receipt','nonflower','nonflower-receipt','past-match','key','sealed-zip','recovery-zip','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
