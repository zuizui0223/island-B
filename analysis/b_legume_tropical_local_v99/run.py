"""v99: source-separated tropical network replacement. Morphological opportunity, not pollen delivery."""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, t
ROOT=Path(__file__).resolve().parents[1]
def load():
    p=ROOT/'b_legume_tropical_networks_v98'/'run.py'
    s=importlib.util.spec_from_file_location('v98',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def log(key,obj):print(key,json.dumps(obj,allow_nan=False),flush=True)
def save(out,name,obj):(out/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def loo(a,tol):
    d=np.max(np.abs(a[:,None,:]-a[None,:,:]),axis=2)
    np.fill_diagonal(d,np.inf)
    return (d.min(axis=1)>tol).astype(float)
def rows(q,carrier,fam,sym,endpoint,complete,tol):
    flow={'classified':0,'eligible':0};ans=[];keys=set(carrier)
    for (ref,site),s in q.groupby(['reference','site']):
        local_bees=set(s.bee)
        for plant,g in s.groupby('plant'):
            family=fam.get(plant)
            if not family or pd.isna(family):continue
            flow['classified']+=1
            focal=set(g.bee);ff=sorted(focal&keys);n,k=len(focal),len(ff)
            if k<(2 if endpoint=='loo' else 3) or k/n<.5 or (complete and k!=n):continue
            a=np.array([carrier[b] for b in ff])
            if endpoint=='loo':
                iso=loo(a,tol);gap=float(iso.mean())
                # Unknown focal traits may be isolated or not; unknown alternatives may replace any known visitor.
                lo=float(iso.sum()/n) if k==n else 0.
                hi=float((iso.sum()+n-k)/n)
                big=a[:,0]==a[:,0].max();large=float(iso[big].mean())
            else:
                bg=local_bees-focal;bb=sorted(bg&keys)
                if len(bb)<5 or len(bb)/len(bg)<.5:continue
                b=np.array([carrier[z] for z in bb])
                close=(np.max(np.abs(a[:,None,:]-b[None,:,:]),axis=2)<=tol).sum(axis=1)
                gap=float(hypergeom.pmf(0,len(b),close,5).mean())
                # Bounds only defined for LOO; don't pretend missing alternative traits are bounded here.
                lo=hi=large=np.nan
            ans.append(dict(reference=ref,site=site,plant=plant,genus=plant.split()[0],family=family,fab=family=='Fabaceae',
                            symmetry=sym.get(plant,np.nan),degree=n,measured=k,gap=gap,lower=lo,upper=hi,large_gap=large))
            flow['eligible']+=1
    return pd.DataFrame(ans),flow
def compare(d,endpoint,control):
    # Identical recorded and measured degree within the exact same study and location.
    if d.empty:return {'status':'insufficient_support','references':0,'sites':0,'strata':0}
    if control=='bilateral':d=d[d.symmetry.eq(1)]
    elif control=='radial':d=d[d.symmetry.eq(0)]
    strata=['reference','site','degree','measured']
    parts=[];used=[]
    for _,g in d.groupby(strata):
        if not g.fab.any() or g.fab.all():continue
        f=g[g.fab];o=g[~g.fab]
        # Equal plant weights, then equal degree-strata, sites, references.
        x=dict(reference=g.reference.iloc[0],site=g.site.iloc[0],delta=float(f.gap.mean()-o.gap.mean()))
        if endpoint=='loo':x.update(lower=float(f.lower.mean()-o.upper.mean()),upper=float(f.upper.mean()-o.lower.mean()),large=float(f.large_gap.mean()-o.large_gap.mean()))
        parts.append(x);used.append(g)
    if not parts:return {'status':'insufficient_support','references':0,'sites':0,'strata':0}
    a=pd.DataFrame(parts);u=pd.concat(used);per=a.groupby(['reference','site']).mean(numeric_only=True).groupby(level=0).mean()
    cnt={str(k):dict(species=int(g.plant.nunique()),genera=int(g.genus.nunique()),units=len(g),families=int(g.family.nunique())) for k,g in u.groupby('fab')}
    n=len(per);res=dict(status='descriptive',references=n,sites=int(a[['reference','site']].drop_duplicates().shape[0]),strata=len(a),support=cnt,delta=float(per.delta.mean()),positive_reference_fraction=float((per.delta>0).mean()))
    if endpoint=='loo':res.update(missing_trait_contrast_bounds=[float(per.lower.mean()),float(per.upper.mean())],large_visitor_delta=float(per.large.mean()))
    # Same minimum reference/site diversity as v98 for inference. A single study never provides replication.
    if n<10 or len(cnt)!=2 or any(g['species']<10 or g['genera']<6 for g in cnt.values()):return res
    se=per.delta.std(ddof=1)/np.sqrt(n);z=t.ppf(.975,n-1)*se
    res.update(status='reference_cluster_exploratory',ci95=[float(per.delta.mean()-z),float(per.delta.mean()+z)])
    # Sensitivity to repeated use of the same plant genera across studies.
    changes=[]
    for genus in sorted(u.genus.unique()):
        sub=u[u.genus.ne(genus)]
        tmp=[]
        for _,g in sub.groupby(strata):
            if g.fab.any() and not g.fab.all():tmp.append(dict(reference=g.reference.iloc[0],site=g.site.iloc[0],delta=float(g[g.fab].gap.mean()-g[~g.fab].gap.mean())))
        if tmp:
            p=pd.DataFrame(tmp).groupby(['reference','site']).delta.mean().groupby(level=0).mean()
            if len(p)>=10:changes.append(float(p.mean()))
    res['leave_one_genus_range']=[min(changes),max(changes)] if changes else None
    return res
def self_test():
    a=np.array([[0.],[.2],[1.]])
    assert np.array_equal(loo(a,.25),[0,0,1])
    q=pd.DataFrame([('r','s','Genus a','x'),('r','s','Genus a','y'),('r','s','Other b','x'),('r','s','Other b','z')],columns=['reference','site','plant','bee'])
    carrier={'x':np.array([0.]),'y':np.array([1.]),'z':np.array([.1])}
    d,_=rows(q,carrier,{'Genus a':'Fabaceae','Other b':'Otheraceae'},{'Genus a':1,'Other b':1},'loo',True,.25)
    c=compare(d,'loo','all');assert c['delta']==1 and c['missing_trait_contrast_bounds']==[1,1] and c['status']=='descriptive'
    assert compare(d.assign(measured=[2,3]),'loo','all')['strata']==0
    print('V99_SELF_TEST_PASS')
def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ['fd','wcvp','symmetry','output']:p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test();return
    a.output.mkdir(parents=True,exist_ok=True);h=load();v=h.v;v.retry_urlopen()
    import pyreadr
    wn=pyreadr.read_r(str(a.wcvp));wn=wn[next(iter(wn))]
    mapping=h.tax.registry(wn);fam=h.tax.unique_map(wn[wn.taxon_rank.eq('Species')&wn.taxon_status.eq('Accepted')],'taxon_name','family').to_dict();del wn
    ss,sa=h.tax.reconcile(pd.read_csv(a.symmetry,low_memory=False),'accepted_species','raw_symmetry',mapping,{'BiSymmetry','RadSymmetry'})
    sym=ss.set_index('accepted_species').raw_symmetry.map({'BiSymmetry':1,'RadSymmetry':0}).to_dict()
    v.kendall=h.kendall_fixed
    ec,ke,ea,ka,oa=v.new_sources(a.output)
    ost,osau=v.safe_source(h.ostwald_direct);ki,kiau=v.safe_source(h.kili_measured);me,mau=v.safe_source(h.melin_measured)
    bb,ba=v.safe_source(v.bbtd);br,bra=v.safe_source(v.borges)
    ew={**ec.get('female',{}),**ec.get('worker',{})};kw=ke.get('worker',{});kf=ke.get('female_unknown_caste',{})
    core={**kw,**{k:x[:1] for k,x in ew.items()},**bb}
    extended={**{k:x[:1] for k,x in me.items()},**ki,**ost.get('size',{}),**kf,**br,**core}
    joint_ext={**me,**ost.get('joint',{}),**ew}
    traits={'primary_size':core,'primary_joint':ew,'unknown_caste_size':extended,'unknown_caste_joint':joint_ext}
    sources={'taxonomy':sa,'ecuador':ea,'kendall':ka,'ostwald':osau,'KiLi':kiau,'Melin':mau,'BBTD':ba,'Borges':bra,'networks':{}}
    try:
        f=v.profile(a.fd);s0=f['size'][0];j0=f['joint'][0]
        traits.update(FD_size={**core,**s0},FD_joint={**ew,**j0},FD_extended_size={**extended,**s0},FD_extended_joint={**joint_ext,**j0})
        sources['FD']={'status':'verified','size_species':len(s0),'joint_species':len(j0)}
    except Exception as e:sources['FD']={'status':'blocked','error':repr(e)[:500]}
    raw={}
    for name,fn in [('WOL',h.wol),('Atlantic',h.atlantic),('KiLi',h.kili_network)]:
        try:
            q,au=fn(mapping);raw[name]=q;sources['networks'][name]={'status':'verified',**au,**h.count(q)}
        except Exception as e:sources['networks'][name]={'status':'blocked','error':repr(e)[:500]}
        log('V99_NETWORK',{'source':name,**sources['networks'][name]})
    save(a.output,'V99_SOURCES',sources)
    if not raw:raise RuntimeError('no network source retrieved')
    if 'Atlantic' in raw:
        q=raw['Atlantic'];raw['Atlantic_contact']=q[q.behavior.isin(['effective pollinator','pollinator','occasional pollinator','touched reproductive structures'])]
    results=[];replay=[]
    for name,q in raw.items():
        for mode,carrier in traits.items():
            for nob in [False,True]:
                x=q[~q.bee.str.startswith('bombus ')] if nob else q
                r=h.local(x,carrier,fam,sym)
                replay.append(dict(source=name,mode=mode,noBombus=nob,**r))
                for endpoint,complete,tol in [('loo',True,.25),('loo',False,.25),('loo',True,.5),('other_flower_fixed5',False,.25)]:
                    d,flow=rows(x,carrier,fam,sym,endpoint,complete,tol)
                    for control in ['all','bilateral','radial']:
                        row=dict(source=name,mode=mode,noBombus=nob,endpoint=endpoint,complete=complete,tolerance=tol,control=control,flow=flow,**compare(d,endpoint,control))
                        results.append(row);log('V99_PANEL',row)
            # Save frequently, not only at successful completion.
            save(a.output,'V99_PANELS',results);save(a.output,'V98_STRICT_REPLAY',replay)
    # Replication of a directional exploratory contrast, never count contact subset as another study.
    primary=[r for r in results if r['mode']=='FD_size' and not r['noBombus'] and r['endpoint']=='loo' and r['complete'] and r['tolerance']==.25 and r['control']=='all' and r['source']!='Atlantic_contact']
    supported=[r['source'] for r in primary if r.get('ci95',[0,0])[0]>0]
    save(a.output,'V99_SUMMARY',{'primary':primary,'positive_supported_sources':supported,'status':'source_consistent_positive' if len(supported)>=2 else 'not_established','caveat':'source-level consistency only; study overlap between sources not excluded; recorded visitors and morphology only, no realized pollination or establishment'})
    log('V99_SUMMARY',{'positive_supported_sources':supported,'primary':primary})
if __name__=='__main__':main()
