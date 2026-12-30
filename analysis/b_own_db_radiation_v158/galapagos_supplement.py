"""Explicit Table 1 facts, scoped to the Galapagos archipelago.
No distribution status copied from the review; own exact names/status only.
No conversion of failed autonomous selfing to self-incompatibility.
"""
import argparse,hashlib,json,pathlib
import pandas as pd
from trait_ontology import load_centroids,source_traits,cover,model,f,j,v,KEYS
FIELDS=['sex_system','autonomous_selfing_capacity','self_incompatibility']
PIN='a571fb65d1cdc255bcad96a1b55ae936ab9d29d94e93bf46957a533fd1732dd5'
def main(a):
    raw=pathlib.Path(a.source).read_bytes();assert hashlib.sha256(raw).hexdigest()==PIN
    records=pd.DataFrame(json.loads(raw));assert len(records)==81 and records.species.nunique()==45 and not records.duplicated(['species','trait']).any()
    records['norm']=records.value.map(lambda x:(x,))
    P=records.pivot(index='species',columns='trait',values='norm')
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)]
    # Conservative archipelago geographic window, no species elsewhere labelled regional
    # and no claim of the exact site or island for the original experiment.
    gal=set(g[g.island_latitude.between(-1.7,1.8)&g.island_longitude.between(-92.3,-89.0)].island_id)
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE;ys=['endemic','raw','excess']
    q=v.clean(q,ys,xs);assert len(q)==1858
    base=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    N,audit=source_traits(a.traits)
    out={'scope':'Chamorro et al. Galapagos review PMC3489146 Table 1, explicit unqualified native/endemic binomial positive SC, autonomous Yes/No, or plain dioecious record. Footnoted conflicts and ambiguous statements excluded. Exact name and Galapagos bounding region own island matched. Regional records describe species in the archipelago, not each focal island. No override of existing nonmissing direct values.','source_sha256':PIN,'source_records':len(records),'source_species':int(records.species.nunique()),'source_endemic_label_species':int(records[records.origin.eq('En')].species.nunique()),'own_native_exact_species_in_region':int(known[known.island_id.isin(gal)&known.species.isin(P.index)].species.nunique()),'fixed_coordinate_region_species':int(base[base.island_id.isin(gal)&base.species.isin(P.index)].species.nunique()),'panels':[]}
    for k in FIELDS:
        z=base.merge(N[[k]],left_on='species',right_index=True,how='left',validate='many_to_one').merge(P[[k]].rename(columns={k:'regional'}),left_on='species',right_index=True,how='left',validate='many_to_one')
        z.loc[~z.island_id.isin(gal),'regional']=None
        available=z.regional.notna()
        conflict=available&z[k].notna()&~pd.Series([x==y for x,y in zip(z[k],z.regional)],index=z.index)
        new=available&z[k].isna()
        zz=z.copy();zz.loc[new,k]=zz.loc[new,'regional']
        rec={'axis':k,'regional_matched_rows':int(available.sum()),'regional_matched_endemic_rows':int((available&z.is_endemic.eq(1)).sum()),'new_rows':int(new.sum()),'new_endemic_rows':int((new&z.is_endemic.eq(1)).sum()),'conflict_rows':int(conflict.sum()),'coverage_before':cover(z,k),'coverage_after':cover(zz,k)}
        # Freeze all prior observations; the supplemental source is explicitly regional.
        if new.any():
            for k0,dd in [('before',z),('after',zz)]:
                qq,sp=j.build(dd,m['env'],c,(k,),3)
                rec[k0]={'carrier':sp,'global':model(f.attach(qq,g,s,T['reported']),ys+['functional'],xs+['trait_coverage'],v.GROUPS,False) if not qq.empty else None}
        print(k,rec['regional_matched_rows'],rec['new_rows'],rec['new_endemic_rows'],flush=True);out['panels'].append(rec)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,pd.api.extensions.ExtensionArray) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed-zip','recovery-zip','source','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
