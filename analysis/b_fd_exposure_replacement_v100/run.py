"""v100: bridge fd experimental network shocks to island-B regional recording slopes.
Species supports are exact-name reconciled; no raw flora, trait or predicted rows are exported.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from model import evaluate
from measured_exclusion import add_traits
# Reuse B-v86 estimator, accepted-name reconciliation and pinned trait loaders.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_fabaceae_control_v86'))
import run as v86
v67=v86.v67
MODES=('all','noBombus','no4')

def reconciled(table,mapping):
    table=table.copy();table['acc']=v67.norm(table.plant).map(mapping)
    # Reject collisions across source names, independent of mode or omitted source.
    k=table[['plant','acc']].dropna().drop_duplicates()
    allowed=k[~k.acc.duplicated(keep=False)].acc
    return table[table.acc.isin(allowed)].copy()

def trait_inputs(a,mapping):
    j,ja=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,
                       {'Hydrochory','Zoochory','Autochory','Anemochory'})
    traits,audit=v86.source_traits(a,mapping);audit['dispersal']=ja
    if a.selfing.exists():
        l=pd.read_csv(a.selfing,dtype=str)
        assert {'accepted_species','trait_name','normalized_value','resolution_status','selected_quality'}<=set(l)
        l=l[l.resolution_status.eq('resolved')&l.selected_quality.str.lower().isin(['high','medium'])]
        for key,axis,states in [('auto','autonomous_selfing_capacity',{'autonomous':1.,'delayed':1.,'absent':0.}),
             ('sc','self_incompatibility',{'SC':1.,'SI':0.}),('mating','mating_system',{'predominantly_selfing':1.,'obligate_selfing':1.,'predominantly_outcrossing':0.})]:
            q=l[l.trait_name.eq(axis)].copy();q['v']=q.normalized_value.map(states)
            z,log=v67.reconcile(q,'accepted_species','v',mapping,{0.,1.})
            traits[key]=z.set_index('accepted_species').v;audit[key]=log
    traits,audit=add_traits(traits,audit,v67.norm,mapping,a.crop)
    return j.set_index('Accepted_Name').Seed_Dispersal_Category,traits,audit

def prepare(a,mapping):
    native=pd.read_pickle(a.native);native=native[native.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    native=native.drop_duplicates(['island_id','acc'])
    N=native.groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v86.v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(N.rename('N'))
    geo=geo[geo.analysis_regime.eq('northern_midlatitude')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    geo=geo.join(native[['island_id','l3']].drop_duplicates().set_index('island_id'),how='inner')
    assert geo.index.is_unique
    geo['li']=np.log10(1+geo.distance_to_continent_km);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    C=pd.read_csv(a.fd/'FD_PLANT_COV.csv',index_col=0);assert list(C.index)==list(C.columns)
    tx=pd.DataFrame({'raw':C.index});tx['acc']=v67.norm(tx.raw).map(mapping)
    tx=tx[tx.acc.notna()&~tx.acc.duplicated(keep=False)].set_index('acc')
    C=C.loc[tx.raw,tx.raw];C.index=tx.index;C.columns=tx.index
    return native,geo,C

def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','dispersal','selfing','wcvp','fd','output','raz','floraveg','pc','crop']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    w=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(w[next(iter(w))]);del w
    disp,traits,audit=trait_inputs(a,mapping);native,geo,C=prepare(a,mapping)
    fmap=v67.unique_map(native,'acc','wfam')
    out={'source_audit':audit,'panels':{}}
    queue=[]
    for ptype,source_panel,min_webs,min_sources in [('fixed','fixed',3,2),('degree2_fixed','degree2_fixed',3,2),
            ('fixed_2web_2source_sensitivity','fixed',2,2),('fixed_3web_1source_sensitivity','fixed',3,1)]:
        table=reconciled(pd.read_csv(a.fd/source_panel/'species.csv'),mapping)
        loo=reconciled(pd.read_csv(a.fd/source_panel/'source_loo.csv'),mapping)
        # Hold all-mode species roster fixed across exclusion modes.
        admitted=set(table.loc[table['mode'].eq('all')&table.webs.ge(min_webs)&table.sources.ge(min_sources),'acc'])
        for region in ['europe','north_midlatitude']:
            h=geo.copy()
            if region=='europe':h=h[h.island_latitude.between(35,60)&h.island_longitude.between(-30,45)].copy()
            reg=h.groupby('l3').li.agg(['size','nunique']);h=h[h.l3.isin(reg[(reg['size']>=5)&(reg['nunique']>=2)].index)].copy()
            h['li']=(h.li-h.li.mean())/h.li.std(ddof=0)
            o=native[native.island_id.isin(h.index)]
            pools={};rec=[]
            for plant in sorted(admitted&set(o.acc)&set(C.index)):
                z=o[o.acc.eq(plant)];hh=h[h.l3.isin(z.l3.unique())];yy=np.asarray(hh.index.isin(z.island_id))
                slope=v86.stage1(hh,yy)
                if not np.isfinite(slope):continue
                pools[plant]=(hh,yy);rec.append((plant,slope,plant.split()[0]))
            d=pd.DataFrame(rec,columns=['acc','score','genus']).set_index('acc')
            d['family_wcvp']=d.index.map(fmap);d['disp']=d.index.map(disp)
            for t in sorted(set(traits)|{'auto','af_fs','af_sfl','distance','sc','mating','pc','experimental_af_any','experimental_exclusion_any','auto_plus_experimental','rodger_exclusion_open','experimental_exclusion_plus_island'}):
                d[t]=d.index.map(traits[t]) if t in traits else np.nan
            panel={'n_islands':len(h),'blocks':int(h.spatial_block.nunique()),'species_admitted':len(admitted),
                   'species_stage1_tree':len(d),'roster_gate':{'webs':min_webs,'sources':min_sources,'source_panel':source_panel},'modes':{}}
            # Leave spatial blocks out at stage one, retaining exact species and scaling.
            blocks=sorted(set().union(*(set(hh.spatial_block) for hh,yy in pools.values())))
            slopes={}
            for b in blocks:
                sl={}
                for plant,(hh,yy) in pools.items():
                    keep=hh.spatial_block.ne(b).to_numpy();sl[plant]=v86.stage1(hh[keep],yy[keep])
                slopes[b]=pd.Series(sl,dtype=float)
            for mode in MODES:
                tab=table[table['mode'].eq(mode)].set_index('acc')
                x=d.join(tab,how='inner')
                assert x.index.is_unique
                # No silently mismatched family names or taxonomy.
                x=x[x.family_wcvp.str.casefold().eq(x.family.str.casefold())&x.symmetry.isin([0,1])].copy()
                x['family']=x.family.str.casefold()
                # Evidence acquisition queue: only public FD species names/family
                # that need paired quantitative AF evidence; no island records,
                # outcome slopes, network scores, or trait values are exported.
                if mode=='all' and region=='europe' and ptype in ['fixed','fixed_2web_2source_sensitivity']:
                    need_evidence=x.distance.notna() & x.targeted_cross_mixed.isna()
                    for sp,fam in x.loc[need_evidence,'family'].items():
                        queue.append({'species':sp,'family':fam,'roster':ptype,
                            'priority':0 if fam=='fabaceae' else 1})
                    pd.DataFrame(queue,columns=['species','family','roster','priority']).sort_values(['priority','roster','species']).to_csv(a.output/'EVIDENCE_QUEUE.csv',index=False)
                    print('B1006_EVIDENCE_QUEUE',ptype,int(need_evidence.sum()),int((need_evidence&x.family.eq('fabaceae')).sum()),flush=True)
                source={i:g.set_index('acc') for i,g in loo[loo['mode'].eq(mode)].groupby('omit')}
                modeout={'n_taxonomy_matched':len(x),'complete_case_counts':{},'models':{}}
                panels=[('distance', ['distance'],None),('dispersal_mode',['disp'],None),
                    ('distance_auto',['distance','self'],'auto'),('dispersal_auto',['disp','self'],'auto'),
                    ('distance_af_fs',['distance','self'],'af_fs'),('distance_af_sfl',['distance','self'],'af_sfl'),
                    ('distance_sc_proxy',['distance','self'],'sc'),('distance_mating_proxy',['distance','self'],'mating')]
                # Same biological endpoints, different dispersal controls; keep missing
                # panels visible rather than filling with proxies or mixing endpoints.
                for axis in ['af_fs','af_sfl','experimental_af_any','experimental_exclusion_any','auto_plus_experimental','rodger_exclusion_open','experimental_exclusion_plus_island']:
                    if axis not in ['af_fs','af_sfl']:panels.append(('distance_'+axis,['distance','self'],axis))
                    panels.append(('dispersal_'+axis,['disp','self'],axis))
                for axis in ['af_sfl_extended','af_fs_extended','af_cross_positive','prior_cross_seedset','rodger_tur_exclusion_open','tur_exclusion_open']:
                    panels.extend([('distance_'+axis,['distance','self'],axis),('dispersal_'+axis,['disp','self'],axis)])
                panels.extend([('distance_wild_mixed_ratio',['distance','self','assay'],'wild_mixed_ratio'),
                    ('dispersal_wild_mixed_ratio',['disp','self','assay'],'wild_mixed_ratio'),
                    ('distance_af_cross_mixed',['distance','self','assay'],'af_cross_mixed'),
                    ('dispersal_af_cross_mixed',['disp','self','assay'],'af_cross_mixed')])
                for axis in ['targeted_sfl','targeted_cross_positive','targeted_binary']:
                    panels.extend([('distance_'+axis,['distance','self'],axis),('dispersal_'+axis,['disp','self'],axis)])
                for axis in ['targeted_cross_mixed','targeted_wild_total','targeted_lowrep','targeted_crop_sensitivity']:
                    panels.extend([('distance_'+axis,['distance','self','assay'],axis),('dispersal_'+axis,['disp','self','assay'],axis)])
                for axis in sorted(k for k in traits if k.startswith(('wild_seed_','crop_','pohnpei_','montane_'))):
                    panels.extend([('distance_'+axis,['distance','self'],axis),('dispersal_'+axis,['disp','self'],axis)])
                # Separate observed-category analysis, not a relaxation of the
                # four-category estimand: only classes with >=2 matched taxa.
                panels += [(label.replace('dispersal_','dispersal_supported_',1),
                     ['disp_supported' if k=='disp' else k for k in ctrl],axis)
                     for label,ctrl,axis in panels if 'disp' in ctrl]
                # Primary and sensitivity fits all on their respective identical complete cases;
                # proxy SC/mating is not direct autonomous selfing; PC is not selfing.
                for label,ctrl,axis in panels:
                    z=x.copy();z['self_value']=z[axis] if axis else 0.
                    need=['score','family','exposure','replacement','degree','singleton','symmetry']+(['distance'] if 'distance' in ctrl else [])+(['disp'] if 'disp' in ctrl or 'disp_supported' in ctrl else [])+(['self_value'] if axis else [])
                    if 'assay' in ctrl:
                        z['assay']=z[{'af_cross_mixed':'af_cross_assay','wild_mixed_ratio':'wild_mixed_assay','targeted_cross_mixed':'targeted_cross_assay'}.get(axis,axis+'_assay')]
                        need+=['assay']
                    z=z.dropna(subset=need).sort_index()
                    candidates={'species':len(z),'fab':int(z.family.eq('fabaceae').sum())}
                    if 'assay' in ctrl:
                        candidates['assay_counts']=z.assay.value_counts().to_dict()
                        count=z.assay.value_counts()
                        z=z[z.assay.isin(count[count.ge(2)].index)]
                    if 'disp_supported' in ctrl:
                        count=z.disp.value_counts()
                        z=z[z.disp.isin(count[count.ge(2)].index)]
                    modeout['complete_case_counts'][label]={'species':len(z),'fab':int(z.family.eq('fabaceae').sum()),'families':int(z.family.nunique()),'before_assay_filter':candidates}
                    for subset in ['all','nonfab','bilateral']:
                        zz=z if subset=='all' else z[z.family.ne('fabaceae')] if subset=='nonfab' else z[z.symmetry.eq(1)]
                        cc=ctrl+(['singleton'] if source_panel=='fixed' and zz.singleton.nunique()>1 else [])
                        # On each full selfing panel, fit reduced model on exactly same taxa.
                        for tag,controls in [('full',cc)]+([('same_sample_no_self',[k for k in cc if k!='self'])] if axis and subset=='all' else []):
                            # Source and spatial jackknifes for primary all-mode all-family only.
                            diagnostic=mode=='all' and subset=='all' and tag=='full' and label in ['distance','distance_auto','distance_af_fs','distance_af_sfl','distance_experimental_af_any','distance_experimental_exclusion_any','dispersal_experimental_exclusion_any','distance_auto_plus_experimental','distance_rodger_exclusion_open','distance_af_sfl_extended','distance_af_fs_extended','distance_wild_mixed_ratio','distance_af_cross_mixed','distance_af_cross_positive','distance_targeted_cross_mixed','distance_targeted_wild_total','distance_targeted_lowrep','distance_targeted_binary','dispersal_targeted_cross_mixed','dispersal_targeted_wild_total']
                            bs={b:s.reindex(zz.index).to_numpy() for b,s in slopes.items()} if diagnostic else None
                            r=evaluate(zz,C.loc[zz.index,zz.index].to_numpy(),controls,bs,source if diagnostic else None,
                                       bilateral=subset=='bilateral',full_specific=subset!='nonfab')
                            modeout['models'][label+'/'+subset+'/'+tag]=r
                panel['modes'][mode]=modeout
            out['panels'][ptype+'/'+region]=panel
            # Checkpoint aggregate-only results for resumability.
            (a.output/'DECISION.json').write_text(json.dumps(out,indent=2,allow_nan=False))
            print('B100_PANEL',ptype,region,json.dumps({m:{'counts':v['complete_case_counts'],'status':{k:r['status'] for k,r in v['models'].items()}} for m,v in panel['modes'].items()},allow_nan=False),flush=True)
            # Compact log: immutable numerical results accessible without artifact downloads.
            if ptype!='degree2_fixed':
                for label,count in panel['modes']['all']['complete_case_counts'].items():
                    r=panel['modes']['all']['models'][label+'/all/full']
                    m={k:w.get('coefficients',{}).get('0.5',{}) for k,w in r['models'].items() if k in ['additive','common','specific_additive','specific','common_two_buffers','FA_additive','FA_specific_additive']}
                    tests={k:w for k,w in r.get('nested_tests',{}).items() if k in ['exposure__additive','replacement__additive','additive__specific_additive','common__specific','common__common_two_buffers','FA_exposure__FA_additive','FA_replacement__FA_additive','FA_additive__FA_specific_additive','specific_additive__FA_specific_additive']}
                    cv={k:w for k,w in r.get('held_genus_pairwise',{}).items() if k in tests}
                    print('B1004_RESULT',ptype,region,label,json.dumps({'counts':count,'status':r['status'],'support':r['support'],'specific_stop':r.get('specific_stop'),'reason':r.get('reason'),'effects':m,'tests':tests,'cv':cv},allow_nan=False),flush=True)
    print('B1002_SOURCE_AUDIT',json.dumps(audit,allow_nan=False,default=str),flush=True)
    print('B100_DONE',flush=True)
if __name__=='__main__':main()
