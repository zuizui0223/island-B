"""Age-adjusted decoupling, chronological effect modification, external-reference mismatch.
All age variables observational; mixed-origin crown depth is not colonization age.
"""
import argparse,pathlib,sys,json
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
import fit as vf
from carrier import K,r,GEO
from context import AUTO,FD
AGE='crown_age';REF='reference_mismatch'
DRIVERS=[AUTO,FD,'outer_gap','inner_gap','within_fragment','within_climate']
vf.GROUPS.update({'sampled_crown_depth':[AGE],'reference_mismatch':[REF]})
vf.BIO.extend([AGE,REF])
for x in DRIVERS:
    k='age_x_'+x;vf.GROUPS[k]=[k];vf.BIO.append(k)
vf.GROUPS['age_x_reference']=['age_x_reference'];vf.BIO.append('age_x_reference')
def wscale(d,k):
    w=1/d.groupby('island_id').island_id.transform('size')
    x=d[k].to_numpy(float);a=np.average(x,weights=w);sd=np.sqrt(np.average((x-a)**2,weights=w))
    return (x-a)/sd
def interactions(d,keys):
    d=d.copy();z=wscale(d,AGE);names=[]
    for k in keys:
        label='age_x_'+k if k!=REF else 'age_x_reference'
        d[label]=z*wscale(d,k);names.append(label)
    return d,names
def fit(d,ys,xs,kind,cv=False):
    # For age-independent ecological accumulation, first response is the
    # sample species count, not branch rate, and raw disparity avoids the
    # shared phylogenetic age in two denominators.
    if kind=='accumulation':
        old=vf.primary_response
        vf.primary_response=lambda typ,y: ' minus ' not in y or y.startswith('native_accumulation minus ')
        try:p=vf.fit(d,ys,xs,kind,cv)
        finally:vf.primary_response=old
        if cv and p['result']['status']=='fit':
            p['primary_cluster_moments']=vf.cluster_moments(r.v.clean(d,ys,xs),ys,p['predictors'],p['result']['models'])
        return p
    return vf.fit(d,ys,xs,kind,cv)
def main(private,output):
    dest=private/'v167_history';rec=json.loads((dest/'receipt.json').read_text())
    prev=json.loads((private/'v166_carrier'/'receipt.json').read_text())
    contexts={n:pd.read_csv(private/'v166_context'/(n+'.csv.gz'),dtype={'island_id':str}) for n in ('projected_auto','projected_FD','SC_proxy')}
    hist=pd.read_csv(private/'v155_past_matched.csv',dtype={'island_id':str})
    out={'scope':'Age-adjusted v166 panels; same matched species, no real colonization times for broad groups. Relative reference to observed external congener climates, GLS-BM on ancestral node of sister branch, no mainland ancestry asserted. Finite-tree crown-depth also reflects sampling/old lineage mixture. Interaction slopes are cross-sectional, not temporal trajectories. Rate denominators and age share tree geometry; raw disparity/count check reduces that algebraic dependence. Projected reproductive/visitor context not observed local interactions.','carrier':rec,'panels':[]}
    def save(axis,scope,kind,d,ys,xs,cv=False):
        p=fit(d,ys,xs,kind,cv)
        out['panels'].append({'axis':axis,'scope':scope,'kind':kind,'family':scope+'_'+kind,'fit':p})
        print(axis,scope,kind,p['support'],p['result']['status'],flush=True)
    for dd in prev['panels']:
        axis=dd['axis']
        if dd['kind']!='dated':continue
        d=pd.read_csv(dest/(axis+'.csv.gz'),dtype={'island_id':str})
        d['native_accumulation']=d.log_n_species
        x=dd['x'];y=dd['y'];raw=['native_accumulation','climate_disparity','climate_rel_disparity']+(['functional_disparity'] if axis!='coordinate_only' else [])
        save(axis,'geo_age','dated',d,y,x+[AGE],True)
        # Main all-driver cohort; all control covariates and species kept fixed.
        z,extra=vf.join(d,contexts,['projected_auto','projected_FD'])
        xx=x+extra+[AGE];z=r.v.clean(z,y+raw,xx)
        save(axis,'joint_age','dated',z,y,xx,True)
        save(axis,'joint_age','accumulation',z,raw,xx,True)
        zz,ix=interactions(z,DRIVERS)
        save(axis,'joint_phase','dated',zz,y,xx+ix,True)
        save(axis,'joint_phase','accumulation',zz,raw,xx+ix,True)
        if axis in ('coordinate_only','height_max','seed_mass_mean','reported_guild'):
            zh=z.merge(hist,on='island_id',validate='many_to_one')
            save(axis,'no_LGM_age','dated',zh[zh.no_lgm_connection.eq(1)],y,xx)
        if axis=='coordinate_only':
            za,xa=vf.join(d,contexts,['SC_proxy','projected_FD'])
            save(axis,'SC_age','dated',za,y,x+xa+[AGE])
            # Reference Mismatch uses climate availability only, not the
            # observed focal clade outcomes, to avoid circular predictor.
            re=[REF,'ref_species','ref_islands','ref_steps','ref_log_age','ref_uncertainty']
            zr=r.v.clean(z,y+raw,xx+re) if REF in z else z.iloc[:0]
            if len(zr):
                save(axis,'reference_matched_baseline','dated',zr,y,xx)
                save(axis,'reference_adjusted','dated',zr,y,xx+re,True)
                save(axis,'reference_adjusted','accumulation',zr,raw,xx+re,True)
                zp,i=interactions(zr,[REF])
                save(axis,'reference_phase','dated',zp,y,xx+re+i)
                zq=zr.copy();zq[REF]=zq.reference_mean_mismatch
                save(axis,'reference_mean_sensitivity','dated',zq,y,xx+re)
                save(axis,'immediate_sister','dated',zr[zr.ref_steps.eq(1)],y,xx+[k for k in re if k!='ref_steps'])
            # Broader geography-only reference: avoid prerequisite for documentary
            # biotic coverage in estimating external-clade climate relationship.
            zg=r.v.clean(d,y+raw,x+[AGE]+re) if REF in d else d.iloc[:0]
            if len(zg):
                save(axis,'reference_geo','dated',zg,y,x+[AGE]+re,True)
                save(axis,'reference_geo','accumulation',zg,raw,x+[AGE]+re,True)
    ledger=json.loads((private/'v167_ledger_age.json').read_text())
    assert len(ledger['panels'])==4
    out['ledger_tree_age']=ledger['coverage']
    out['panels'].extend(ledger['panels'])
    vf.holm(out)
    output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda o:o.item() if isinstance(o,np.generic) else str(o)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);a=p.parse_args();main(pathlib.Path(a.private),pathlib.Path(a.output))
