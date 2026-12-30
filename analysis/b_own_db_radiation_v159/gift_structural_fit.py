"""Exact original-name public GIFT traits, no derived, restricted or uncertain observations."""
import argparse,collections,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v159'));sys.path.insert(0,str(ROOT/'b_own_db_radiation_v158'))
import raster_availability as ra
from trait_ontology import f,j,v,KEYS,load_centroids,model,cover
from seal import decrypt
SPECS={'1.1.1':('woodiness',{'woody','non-woody'}),'1.2.2':('growth_form',{'herb','graminoid','forb','subshrub','shrub','tree','palm','other'}),'1.6.2':('height_max',None),'3.2.3':('seed_mass_mean',None),'3.3.2':('dispersal',{'anemochorous','anthropochorous','autochorous','endozoochorous','epizoochorous','hydrochorous','myrmecochorous','unspecialized','zoochorous'}),'4.1.3':('SLA_mean',None)}
PIN='7816ca0ec5710c337ee113d4d7ffd93427e37130ba2ac055fff99cdf8d281194'
def source(a,known):
    b=pathlib.Path(a.gift).read_bytes();assert hashlib.sha256(b).hexdigest()==PIN
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        outer=json.loads(z.read('receipt.json'));sealed=z.read('gift_structural_raw.sealed')
    assert outer['complete'] and outer['planned_queries']==outer['successful_queries']==1189 and hashlib.sha256(sealed).hexdigest()==outer['sealed_sha256']
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),None)
    names=set(known.species);data=[];audit=collections.defaultdict(collections.Counter)
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,key))) as z:
        refs={str(r['ref_ID']):r for r in json.loads(z.read('references.json'))}
        for n in z.namelist():
            if not n.startswith('raw/'):continue
            _,tid,rid=n.split('/');rid=rid.removesuffix('.json')
            if tid not in SPECS:continue
            A=audit[tid];D=json.loads(z.read(n));A['raw_rows']+=len(D)
            ref=refs.get(rid,{})
            # Even if public endpoint returned rows, exclude restricted bibliographic sources.
            if str(ref.get('restricted'))!='0' or not ref.get('ref_long'):
                A['restricted_or_unverified_reference']+=len(D);continue
            for r in D:
                if str(r.get('derived'))!='0' or str(r.get('bias_deriv'))!='0' or str(r.get('matched'))!='1' or str(r.get('resolved'))!='1' or r.get('subtaxon') not in ('',None) or any(str(r.get(k))!='0' for k in ('cf_genus','cf_species','aff_species')) or not r.get('genus') or not r.get('species_epithet'):
                    A['taxonomy_or_derivation_exclusion']+=1;continue
                nm=str(r['genus'])+' '+str(r['species_epithet'])
                if nm not in names:A['not_exact_own_name']+=1;continue
                val=r.get('trait_value');allowed=SPECS[tid][1]
                if allowed is None:
                    try:x=float(val)
                    except (ValueError,TypeError):A['invalid_value']+=1;continue
                    if not np.isfinite(x) or x<=0:A['invalid_value']+=1;continue
                    x=float(np.log(x))
                else:
                    if not isinstance(val,str):A['invalid_value']+=1;continue
                    x=tuple(sorted(set(val.split('/'))))
                    if not set(x)<=allowed:A['invalid_value']+=1;continue
                data.append((tid,nm,rid,x));A['eligible_rows']+=1
    d=pd.DataFrame(data,columns=['trait','species','reference','value']).drop_duplicates()
    out={}
    for tid,(name,cat) in SPECS.items():
        q=d[d.trait.eq(tid)]
        if cat is None:
            agg=q.groupby(['species','reference']).value.apply(lambda x:float(np.median(x.to_numpy(float)))).reset_index()
            r=agg.groupby('species').value.median().rename('value').to_frame();r['refs']=agg.groupby('species').reference.nunique()
        else:
            r=q.groupby('species').value.agg(lambda x:x.iloc[0] if len(set(x))==1 else None).rename('value').to_frame()
            r['refs']=q.groupby('species').reference.nunique();r=r[r.value.notna()]
        audit[tid].update({'unambiguous_species':len(r),'distinct_exact_refs':int(q.reference.nunique())})
        out[name]=r
    return out,{SPECS[k][0]:dict(a) for k,a in audit.items()},outer
def main(a):
    s,known,c,T,g=f.load_public_own(a);panels,_,_=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    q=v.clean(q,['endemic','raw','excess'],xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    roster=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    ctx=q[KEYS+['block','group']+[x for x in xs if x not in ['mean_log_cells','coordinate_coverage','status_coverage','log_pool']]].copy()
    op,rr=ra.opportunity(a,m['sd'])
    D,audit,receipt=source(a,known)
    out={'scope':'Public nonrestricted GIFT bibliographic species records; exact original binomial match, no synonym inference, uncertain taxonomy, derivations or biased reference; conflicts excluded for categorical traits, equal-reference-weight medians of log-positive numeric values. Numeric disparity is mean squared log trait difference; categorical Jaccard disparity. No imputed values. Numeric source observations not individually verified experiments; species-wide trait means not realized island-local niches. All endpoints on same matched species. Fixed v157 support; polygon climate correction as v159.','source_pin':PIN,'source_query_counts':{'planned':receipt['planned_queries'],'successful':receipt['successful_queries'],'rows_by_trait':receipt['rows_by_trait']},'raster':rr,'source_audit':audit,'reference':{'rows':1858,'species_island_rows':10132,'endemic_rows':622},'panels':[]}
    for tid,(axis,cat) in SPECS.items():
        for mins in [1,2]:
            tr=D[axis];tr=tr[tr.refs.ge(mins)]
            base=roster.merge(tr,left_on='species',right_index=True,how='left',validate='many_to_one')
            z=base.dropna(subset=['value']).copy()
            coverage=cover(base,'value')
            if z.empty:out['panels'].append({'axis':axis,'min_refs':mins,'coverage':coverage,'model':None});continue
            if cat is not None:
                q0,_=j.build(base,m['env'],c,('value',),3)
            else:
                z['value']=z.value.astype(float)
                q0,_=j.build(z,m['env'],c,(),3)
                if not q0.empty:
                    alln=base.groupby(KEYS).size().rename('n_coord_full')
                    q0=q0.merge(alln,on=KEYS,validate='one_to_one');q0['coordinate_coverage']=q0.n_coord_full/q0.known_n;q0['trait_coverage']=q0.n_species/q0.n_coord_full
                    q0=q0.merge((2*z.groupby(KEYS).value.var(ddof=1)).rename('functional'),on=KEYS,validate='one_to_one')
            if q0.empty:out['panels'].append({'axis':axis,'min_refs':mins,'coverage':coverage,'model':None});continue
            # Reference count is sampling effort, not biological interaction diversity.
            refs=z.assign(log_refs=np.log1p(z.refs)).groupby(KEYS).log_refs.mean().reset_index()
            q0=q0.merge(refs,on=KEYS,validate='one_to_one').merge(ctx,on=KEYS,validate='one_to_one').merge(op,on='island_id',validate='many_to_one')
            q0=ra.endpoints(q0)
            xx=xs+['trait_coverage','log_refs']
            # If source depth is constant, omit constant ascertainment covariate only.
            xx=[k for k in xx if k not in ['trait_coverage','log_refs'] or q0[k].nunique()>1]
            mo=model(q0,['endemic','raw','excess','raster_excess','raster_excess_absolute','functional'],xx,v.GROUPS,True)
            out['panels'].append({'axis':axis,'min_refs':mins,'coverage':coverage,'model':mo})
            print(axis,mins,coverage['endemic']['covered'],mo['support'],mo['result']['status'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','gift','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
