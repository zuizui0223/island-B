"""Owner-local v161 paired rate drivers. Only anonymous whole-panel moments leave owner environment."""
import argparse,hashlib,json,pathlib,sys
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'b_own_db_radiation_v160'))
import rates as r
from metrics import G,M,E,union,context,prep_traits,selftest
def read(path):return pd.read_csv(path,dtype={'island_id':str},keep_default_na=False)
def older(root,kind):
    p=root/('v155_'+kind+'_matched.csv.gz');rec=json.loads((root/('v155_'+kind+'_receipt.json')).read_text())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['exact_match']['matched_csv_sha256']
    d=read(p);assert len(d)==rec['exact_match']['positive_site_link_claims'];return d
def native_context(d,native):
    a=d.merge(native[['island_id','plant_key','genus']],on=['island_id','plant_key'],validate='many_to_one')
    return a[a.plant_genus.eq(a.genus)].drop(columns='genus')
def audit(d):
    u=union(d)
    return {'positive_claims':len(d),'unique_edges':len(u),'islands':int(u.island_id.nunique()),'plant_species':int(u.plant_key.nunique()),'partner_species':int(u.visitor_key.nunique()),'plant_island_pairs':len(u[['island_id','plant_key']].drop_duplicates()),'classified_unique_edges':int(u.guild.ne('unresolved').sum())}
def align(d,y,x,m,eff):
    z=r.v.clean(d,y,x+m+eff)
    # If an effort column is constant remove it (no predictor removed).
    eff=[k for k in eff if z[k].nunique()>1]
    # Some baseline drivers can be constant after local matching. Keep the declared
    # rates and targets; only omit explicitly constant nuisance/driver fields.
    xx=[k for k in x if z[k].nunique()>1] if len(z) else x
    gg={k:[u for u in vals if u in xx] for k,vals in r.v.GROUPS.items()};gg={k:v for k,v in gg.items() if v}
    group={**gg,**{k:[k] for k in m}}
    return {'baseline':r.model(z,y,xx+eff,gg,True),'extended':r.model(z,y,xx+eff+m,group,True),'groups':group,'baseline_groups':gg,'effort':eff,'constant_base_removed':[k for k in x if k not in xx]}
def main(a):
    selftest();private=pathlib.Path(a.private);s=pathlib.Path(a.sources);c=pathlib.Path(a.carrier)
    rec=json.loads((c/'receipt.json').read_text());src=json.loads((s/'parse_receipt.json').read_text())
    native=read(c/'native.csv.gz');native=native[['island_id','plant_key','genus']].drop_duplicates();assert not native.duplicated(['island_id','plant_key']).any()
    q={x['axis']:pd.read_csv(c/(x['axis']+'.csv.gz'),dtype={'island_id':str}) for x in rec['panels']}
    ids=pd.concat([x[['island_id','genus']] for x in q.values()]).drop_duplicates()
    traits,fields=prep_traits(pd.read_csv(s/'visitor_traits.csv.gz'))
    flower=pd.concat([older(private,k) for k in ['flower','eu','wol']],ignore_index=True)
    flower=flower[['island_id','plant_key','plant_genus','visitor_key','guild','study','provider']]
    noori=read(s/'noori_local.csv.gz')
    new=[noori]
    for p in [s/'fontaine_local.csv.gz',s/'additional_flower.csv.gz']:
        if p.exists():new.append(read(p))
    expanded=pd.concat([flower,*new],ignore_index=True)
    prevnative=native_context(flower,native);expnative=native_context(expanded,native)
    # Non-flower relations separately: source order is taxonomic diversity
    # proxy, not true role traits. Do not pool distinct interaction types.
    old=older(private,'nonflower')
    old['guild']=np.where(old.partner_order.ne(''),old.partner_kingdom+'|'+old.partner_order,'unresolved')
    old=old.rename(columns={'partner_key':'visitor_key'})
    data={'flower_old_native':prevnative,'flower_expanded_native':expnative,'flower_expanded_all':expanded}
    for rel in ['plant_consumption','pathogen','parasite','explicit_dispersal']:
        z=old[old.relation.eq(rel)].copy()
        data[rel+'_native']=native_context(z,native)
        if rel=='explicit_dispersal':data[rel+'_all']=z
    # Whole global documentary partner portfolios *not local interactions*;
    # use only as potential ecological context of the resident flora.
    po=pd.concat([read(s/'globi_global.csv.gz'),read(s/'noori_global.csv.gz'),read(s/'fontaine_positive.csv.gz')],ignore_index=True)
    po=po[['plant_key','plant_genus','visitor_key','guild','study','provider']].drop_duplicates()
    zz=native[native.island_id.isin(ids.island_id)].merge(po,on='plant_key',validate='many_to_many')
    zz=zz[zz.genus.eq(zz.plant_genus)].drop(columns='genus');data['global_documented_potential_not_local']=zz
    out={'scope':'v160.1 fixed 2026 dated carrier. Nonfocal island networks deduplicated by species-pair island (all positive observed claims; no exact frequencies inferred); rarefied20 expected species richness, observed binary KL-based specialization, guild pairwise diversity, same-plant guild replacement potential. Measured mass+ITD FD/nearest similarity separate, >=50% measured species. Global plant portfolios explicitly nonlocal potential, not actual island links. Separate relation types; nonflower orders taxonomic proxies only. Joint standardized predictors and paired BM/OU10 rate outcomes, not causal or true geographic speciation rates.','source_receipt':src,'carrier':rec,'strict_clades_total':295,'network_audit':{},'panels':[]}
    clades=read(c/'strict_clades.csv.gz')
    for name,d in data.items():
        out['network_audit'][name]=audit(d)
        use_traits=name.startswith('flower') or name.startswith('global_')
        ctx=context(d,ids,traits if use_traits else None,fields)
        cl=clades.merge(ctx,on=['island_id','genus'])
        out['network_audit'][name]['strict_candidate_clade_support']={'clades':len(cl),'islands':int(cl.island_id.nunique()),'genera':int(cl.genus.nunique()),'status':'insufficient global island support' if cl.island_id.nunique()<30 else 'requires dedicated clade model'}
        print(name,out['network_audit'][name], 'context',len(ctx),ctx.island_id.nunique(),flush=True)
        for spec in rec['panels']:
            axis=spec['axis'];x=spec['x'];y=spec['y'];base=q[axis];d0=base.merge(ctx,on=['island_id','genus'],validate='one_to_one')
            for mname,m,eff in [('guild_or_taxon',G,E)]+([('measured_mass_itd',M,E+['morph_coverage'])] if use_traits else []):
                # Keep target metric values as missing rather than interpreting no data as 0.
                for k in m+eff:d0[k]=pd.to_numeric(d0[k],errors='coerce')
                result=align(d0,y,x,m,eff)
                print(name,axis,mname,result['extended']['support'],result['extended']['result']['status'],flush=True)
                out['panels'].append({'source_scope':name,'axis':axis,'metric_family':mname,'paired':result})
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['private','sources','carrier','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
