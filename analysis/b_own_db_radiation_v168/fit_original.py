"""Confirm source-expanded models using verified original quantitative AF and
nonfocal plant biotic-pollination trait composition (not observed pollinator abundance)."""
import pathlib,sys,argparse,json,zipfile
import pandas as pd,numpy as np
from fit_context import h,vf,r,K,AUTO,FD,AGE,PL,mods,interactions,simple_slopes,holdout
from breeding_sources import context
A=['af_original_FS','af_original_SFL','assurance_rank_original','assurance_rank_all']
vf.BIO.extend(A);vf.GROUPS['reproductive_assurance'].extend(A)
for m in ['fd_log_visitors','biotic_fraction']:
    k='assurance_x_'+m;vf.BIO.append(k);vf.GROUPS[k]=[k]
vf.GROUPS['plant_biotic_fraction']=['biotic_fraction'];vf.BIO.append('biotic_fraction')
def plant_context(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        m=next(n for n in z.namelist() if n.endswith('/all_species_trait_value_channels.csv.gz'))
        d=pd.read_csv(z.open(m),compression='gzip',usecols=['species','field','reported_value'])
    q=d[d.field.eq('pollination_guild')].copy();biotic=['bees','birds','butterflies','flies','bumblebees','moths']
    q=q[q.reported_value.isin(biotic+['wind','self'])].copy()
    assert q.species.is_unique;q['biotic_fraction']=q.reported_value.isin(biotic).astype(float)
    n=pd.read_csv(p/'v161_carrier'/'native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier'/'known.csv.gz',dtype={'island_id':str})[K].drop_duplicates().reset_index(drop=True)
    z,a=context(n,k,q[['species','biotic_fraction']],'biotic_fraction','guild')
    return z,{**a,'reported_species':len(q),'ambiguous_mixed_excluded':True,'metric':'fraction among definitively reported animal versus wind/self native species, nonfocal; not realized pollination'}
def main(p,previous,output):
    out=json.loads(previous.read_text());new=p/'v168_context';old=p/'v166_context'
    out['original_source']=json.loads((new/'original_receipt.json').read_text())
    des={x['axis']:x for x in json.loads((p/'v166_carrier'/'receipt.json').read_text())['panels']}
    ctx={k:pd.read_csv(old/(k+'.csv.gz'),dtype={'island_id':str}) for k in ['projected_auto','projected_FD','projected_PL']}
    for k in ('original_AF_FS','original_AF_SFL','rank_union_original','rank_union_all_endpoints'):
        ctx[k]=pd.read_csv(new/(k+'.csv.gz'),dtype={'island_id':str})
    ctx['biotic_fraction'],out['plant_biotic_source']=plant_context(p)
    cd={k:pd.read_csv(p/'v167_history'/(k+'.csv.gz'),dtype={'island_id':str}) for k in ('coordinate_only','reported_guild','height_max','seed_mass_mean')}
    for d in cd.values():d['native_accumulation']=d.log_n_species
    def outputs(axis,kind):
        return des[axis]['y'] if kind=='dated' else ['native_accumulation','climate_disparity','climate_rel_disparity']+(['functional_disparity'] if axis!='coordinate_only' else [])
    def save(axis,scope,kind,z,y,x,a=None,moderators=(),cv=False):
        f=h.fit(z,y,x,kind,cv);q={'axis':axis,'scope':scope,'kind':kind,'family':scope+'_'+kind,'assurance_measure':a,'fit':f}
        if a and moderators:q['simple_slopes']=simple_slopes(f,z,a,moderators)
        out['panels'].append(q);print(axis,scope,kind,f['support'],f['result']['status'],flush=True)
    specs=[('original_AF_FS',A[0],'original_FS'),('original_AF_SFL',A[1],'original_SFL'),('rank_union_original',A[2],'original_rank_FS'),('rank_union_all_endpoints',A[3],'original_rank_all')]
    d=cd['coordinate_only'];x=des['coordinate_only']['x']+[AGE]
    g0,e=vf.join(cd['reported_guild'],ctx,['projected_auto','projected_FD'])
    g0=r.v.clean(g0,outputs('reported_guild','dated')+outputs('reported_guild','accumulation'),des['reported_guild']['x']+[AGE]+e);gi=set(g0.island_id)
    for src,a,lab in specs:
        z,e=vf.join(d,ctx,[src,'projected_FD']);xx=x+e
        z=r.v.clean(z,outputs('coordinate_only','dated')+outputs('coordinate_only','accumulation'),xx)
        zz,ix=interactions(z,a,mods)
        for kind in ('dated','accumulation'):
            y=outputs('coordinate_only',kind)
            save('coordinate_only',lab+'_additive',kind,z,y,xx,a,cv=lab=='original_rank_all')
            save('coordinate_only',lab+'_moderation',kind,zz,y,xx+ix,a,mods,cv=lab=='original_rank_all')
            if lab=='original_rank_all':
                out['island_holdout'][lab+'_'+kind+'_additive']=holdout(z,y,xx,a,gi)
                out['island_holdout'][lab+'_'+kind+'_moderation']=holdout(zz,y,xx+ix,a,gi)
    # The same plant-guild composition proxy and visitor richness as explicit biotic modifiers.
    # FD is always adjusted; richness is observational and effort-dependent.
    for src,a,lab in [('projected_auto',AUTO,'projected'),('rank_union_all_endpoints',A[3],'original_rank_all')]:
        z,e=vf.join(d,ctx,[src,'projected_FD','biotic_fraction']);xx=x+e
        z=r.v.clean(z,outputs('coordinate_only','dated')+outputs('coordinate_only','accumulation'),xx)
        mm=[FD,'fd_log_visitors','biotic_fraction'];zz,ix=interactions(z,a,mm)
        for kind in ('dated','accumulation'):
            save('coordinate_only',lab+'_biotic_moderation',kind,zz,outputs('coordinate_only',kind),xx+ix,a,mm,cv=True)
    # Separate protocol: augmented pollen adequacy/pollen limitation.
    z,e=vf.join(d,ctx,['rank_union_all_endpoints','projected_FD','projected_PL']);xx=x+e
    z=r.v.clean(z,outputs('coordinate_only','dated')+outputs('coordinate_only','accumulation'),xx)
    zz,ix=interactions(z,A[3],[PL])
    for kind in ('dated','accumulation'):save('coordinate_only','original_rank_all_PL',kind,zz,outputs('coordinate_only',kind),xx+ix,A[3],[PL],cv=True)
    # Repeat on exact trait-coherent rosters: one ecological response, one functional response.
    for axis in ('reported_guild','height_max','seed_mass_mean'):
        q=cd[axis];xx0=des[axis]['x']+[AGE];z,e=vf.join(q,ctx,['rank_union_all_endpoints','projected_FD']);xx=xx0+e
        z=r.v.clean(z,outputs(axis,'dated')+outputs(axis,'accumulation'),xx);zz,ix=interactions(z,A[3],mods)
        for kind in ('dated','accumulation'):
            save(axis,'original_rank_all_moderation',kind,zz,outputs(axis,kind),xx+ix,A[3],mods)
    # Full status ledger independent of coordinate/data-specific coverage.
    d=pd.read_csv(p/'v166_carrier'/'full_ledger_counts.csv.gz',dtype={'island_id':str});x=des['full_ledger_counts']['x'];y=des['full_ledger_counts']['y']
    for src,a,lab in specs:
        z,e=vf.join(d,ctx,[src,'projected_FD']);xx=x+e;z=r.v.clean(z,y,xx);zz,ix=interactions(z,a,mods)
        save('full_ledger_counts',lab+'_moderation','count',zz,y,xx+ix,a)
    vf.holm(out)
    output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda o:o.item() if isinstance(o,np.generic) else str(o)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--previous',required=True);p.add_argument('--output',required=True);a=p.parse_args();main(pathlib.Path(a.private),pathlib.Path(a.previous),pathlib.Path(a.output))
