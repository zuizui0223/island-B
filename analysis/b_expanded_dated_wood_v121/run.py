"""v121: taxonomically reconciled molecular-tree replication."""
import argparse,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_dated_wood_origin_v120'))
import numpy as np
import pandas as pd
import pyreadr,dendropy
from run import decompose,holm
from prepare import build,canon
from ctmc import infer,connection

def make_alias(n,q):
    required={'plant_name_id','accepted_plant_name_id','taxon_rank','taxon_status','taxon_name'}
    if not required<=set(n):raise ValueError(f'WCVP fields missing: {required-set(n)}')
    n=n[n.taxon_rank.eq('Species')].copy()
    n['name']=n.taxon_name.map(canon)
    n=n[n.name.str.count(' ').eq(1)]
    ids=pd.Series(q.index,index=q.plant_name_id.astype(float))
    ids=ids[~ids.index.duplicated(keep=False)]
    n['id']=pd.to_numeric(n.plant_name_id,errors='coerce')
    n['aid']=pd.to_numeric(n.accepted_plant_name_id,errors='coerce')
    n=n[n.taxon_status.isin(['Accepted','Synonym'])]
    n['target']=n.aid.map(ids).where(n.taxon_status.eq('Synonym'),n.id.map(ids))
    # Reject names with conflicting or unresolved taxonomic records.
    groups=n.groupby('name').target
    good=groups.agg(lambda x:x.notna().all() and x.nunique()==1)
    aliases=n[n.name.map(good)].drop_duplicates('name').set_index('name').target
    return aliases

def reconcile(tips,data,aliases):
    exact=tips.where(tips.isin(data['q'].index))
    resolved=tips.map(aliases)
    # Exact accepted-name conflicts with recorded synonyms are excluded.
    conflict=exact.notna() & resolved.notna() & exact.ne(resolved)
    resolved=exact.combine_first(resolved).mask(conflict)
    a=pd.DataFrame({'sp':resolved,'exact':exact.notna()}).dropna(subset=['sp'])
    a['priority']=a.groupby('sp').exact.transform('max')
    a=a[a.exact.eq(a.priority)]
    a=a[~a.sp.duplicated(keep=False)]
    return a

def model(path,label,data,aliases,ard=False,direct=None):
    with open(path,'rb') as fh: header=fh.read(100).lstrip().upper()
    schema='nexus' if header.startswith(b'#NEXUS') else 'newick'
    tr=dendropy.Tree.get(path=str(path),schema=schema,preserve_underscores=True,rooting='force-rooted')
    nodes=list(tr.preorder_node_iter()); ix={n:i for i,n in enumerate(nodes)}
    p=np.array([-1 if n.parent_node is None else ix[n.parent_node] for n in nodes])
    l=np.array([0. if n.parent_node is None else (float(n.edge.length) if n.edge.length is not None else np.nan) for n in nodes])
    if not np.isfinite(l).all() or (l<0).any():raise ValueError('missing or negative tree edge')
    tips=pd.Series({i:canon(n.taxon.label) for i,n in enumerate(nodes) if n.is_leaf() and n.taxon is not None})
    depth=np.zeros(len(p))
    for i in range(1,len(p)):depth[i]=depth[p[i]]+l[i]
    spread=np.percentile(depth[tips.index],[1,50,99])
    if len(tips)<(110000 if label.startswith('CARR') else 79000) or spread[1]<=0 or spread[2]-spread[0]>max(.5,spread[1]*.01):raise ValueError(f'invalid dated tree {len(tips)} {spread}')
    a=reconcile(tips,data,aliases)
    obs=np.full(len(p),np.nan)
    train=a.sp.isin(set(data['c'].sp))
    if direct is not None:train &= a.sp.isin(direct)
    obs[a.index]=a.sp.map(data['wd']).where(train).to_numpy()
    if np.isfinite(obs).sum()<1000:raise ValueError('continental support <1000')
    fit=infer(p,l,obs,ard)
    vals=np.array([connection(fit,int(i)) for i in a.index])
    m=pd.Series(vals[:,0],index=a.sp);age=pd.Series(vals[:,2],index=a.sp)
    end=data['s'].loc[data['s'].end,'sp'].drop_duplicates()
    end=end[data['K'].reindex(end).fillna(False).to_numpy()]
    if set(end)&set(data['c'].sp):raise ValueError('endemic/continental overlap')
    e=pd.DataFrame({'y':data['wd'].reindex(end),'m':m.reindex(end)})
    w=e[e.y.eq(1)]; h=e[e.y.eq(0)]
    aud=dict(tips=len(tips),mapped_species=len(a),exact=int(a.exact.sum()),synonym=int((~a.exact).sum()),training=int(np.isfinite(obs).sum()),rates=fit['rates'],boundary=fit['boundary'],root_tip_quantiles=spread.tolist(),woody_known=len(w),woody_matched=int(w.m.notna().sum()),woody_ancestor=int(w.m.ge(.8).sum()),herb_ancestor=int(w.m.le(.2).sum()),uncertain=int(w.m.between(.2,.8,inclusive='neither').sum()),herb_endemic_known=len(h),herb_endemic_matched=int(h.m.notna().sum()))
    print(label,aud,flush=True);return m,age,aud,set(a.sp)

def main():
    pa=argparse.ArgumentParser()
    for s in ('pre','wgs','geo','isl','gbotb','gbmb','names','out'):pa.add_argument('--'+s,required=True)
    pa.add_argument('--carr');pa.add_argument('--allotb')
    args=pa.parse_args();out=Path(args.out);out.mkdir(exist_ok=True,parents=True)
    data=build(args);(out/'ROSTER.json').write_text(json.dumps(data['audit'],indent=2))
    names=pyreadr.read_r(args.names);aliases=make_alias(next(iter(names.values())),data['q'])
    print('WCVP uniquely resolved names',len(aliases),flush=True)
    rows=[];coverage=[];audits={};panels={};errors={}
    def add(m,a,label,**kw):
        r,c,p=decompose(data,m,a,label,**kw);rows.extend(r);coverage.extend(c);return p
    def run(path,label,ard=False,direct=None):
        m,a,aud,matched=model(path,label,data,aliases,ard,direct)
        audits[label]=aud;panels[label]=(m,a)
        add(m,a,label)
        if label in ('GBOTB_synonym_ER','CARR_ER'):
            for suffix,kw in [('all_residual',dict(fill='all_residual')),('all_lineage',dict(fill='all_lineage')),('no_Hawaii',dict(without_hawaii=True)),('one_genus',dict(vote=True)),('strict',dict(strict=True)),('age_le50',dict(maxage=50))]:
                add(m,a,label+'_'+suffix,**kw)
        return matched
    direct=run(args.gbotb,'GBOTB_synonym_ER')
    run(args.gbmb,'GBMB_synonym_ER')
    for path,label,ard,training in [(args.carr,'CARR_ER',False,None),(args.carr,'CARR_ARD',True,None),(args.allotb,'ALLOTB_taxonomic_sensitivity',False,direct)]:
        if not path or not Path(path).is_file():errors[label]='source unavailable';continue
        try:run(path,label,ard,training)
        except Exception as e:errors[label]=repr(e);print(label,errors[label],flush=True)
    if 'CARR_ER' in panels:
        m,a=panels['GBOTB_synonym_ER'];n,b=panels['CARR_ER']
        common=m.reindex(data['q'].index).notna() & n.reindex(data['q'].index).notna()
        add(m.reindex(common.index).where(common),a,'GBOTB_common_CARR')
        add(n.reindex(common.index).where(common),b,'CARR_common_GBOTB')
    R=pd.DataFrame(rows);R['holm']=np.nan
    for label in ('GBOTB_synonym_ER','CARR_ER'):
        i=R.index[(R.panel==label)&R.part.isin(['L','W','D'])&R.p.notna()]
        if len(i)==3:R.loc[i,'holm']=holm(R.loc[i,'p'])
    R.to_csv(out/'RESULTS.csv',index=False);pd.DataFrame(coverage).to_csv(out/'COVERAGE.csv',index=False)
    (out/'TREE_AUDIT.json').write_text(json.dumps(audits,indent=2));(out/'ERRORS.json').write_text(json.dumps(errors,indent=2))
    print(R.to_string(index=False),flush=True)
    print('Optional source/model errors',errors,flush=True)
if __name__=='__main__':main()
