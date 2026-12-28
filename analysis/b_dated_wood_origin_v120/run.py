"""v120: aggregate-only dated-tree decomposition."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
def holm(p):
    p=np.asarray(p,float); order=np.argsort(p); out=np.empty_like(p)
    out[order]=np.minimum(1.,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    return out
from ctmc import infer,connection,selftest
from prepare import build,canon

def tree_inputs(path,data):
    import dendropy
    tr=dendropy.Tree.get(path=str(path),schema='newick',preserve_underscores=True,rooting='force-rooted')
    nodes=list(tr.preorder_node_iter()); ix={n:i for i,n in enumerate(nodes)}
    parent=np.array([-1 if n.parent_node is None else ix[n.parent_node] for n in nodes])
    length=np.array([0. if n.parent_node is None else (float(n.edge.length) if n.edge.length is not None else np.nan) for n in nodes])
    if not np.all(np.isfinite(length)) or np.any(length<0):raise ValueError('missing or negative tree edge')
    tip=pd.Series({i:canon(n.taxon.label) for i,n in enumerate(nodes) if n.is_leaf() and n.taxon is not None})
    depth=np.zeros(len(nodes))
    for i in range(1,len(nodes)):depth[i]=depth[parent[i]]+length[i]
    spread=np.percentile(depth[tip.index],[0,1,50,99,100])
    expected=79881 if 'gbotb' in Path(path).name.lower() else 79874
    if len(tip)!=expected or spread[2]<=0 or spread[3]-spread[1]>max(.5,spread[2]*.01):raise ValueError(f'not expected large dated ultrametric tree: {len(tip)}, {spread}')
    tips=tip[~tip.duplicated(keep=False)&tip.str.count(' ').eq(1)]
    wd=data['wd'];cont=set(data['c'].sp)
    y=tips.map(wd).where(tips.isin(cont)); obs=np.full(len(nodes),np.nan);obs[y.index]=y.to_numpy()
    if np.isfinite(obs).sum()<1000:raise ValueError('continental tip support <1000')
    return parent,length,tips,obs,dict(tips=len(tip),unique_binomials=len(tips),training_continental=int(np.isfinite(obs).sum()),root_tip_depth_quantiles=spread.tolist())

def summarize(P,label):
    rows=[]
    for k in ('L','W','D','T'):
        y=P[k].to_numpy();g=P.region.to_numpy();groups=np.unique(g)
        n=len(y);G=len(groups)
        if n<15 or G<6:rows.append(dict(panel=label,part=k,units=n,regions=G,est=None,lo=None,hi=None,p=None,status='support_stop'));continue
        b=y.mean();se=np.sqrt(sum((y[g==j]-b).sum()**2 for j in groups)*G/(G-1))/n
        if not np.isfinite(se) or se<=0:rows.append(dict(panel=label,part=k,units=n,regions=G,est=float(b),lo=None,hi=None,p=None,status='variance_stop'));continue
        q=t.ppf(.975,G-1);rows.append(dict(panel=label,part=k,units=n,regions=G,est=float(b),lo=float(b-q*se),hi=float(b+q*se),p=float(2*t.sf(abs(b/se),G-1)),status='estimated'))
    return rows

def decompose(data,m,age,label,*,strict=False,vote=False,without_hawaii=False,far=False,maxage=None,old=False,fill=None):
    q,wd,s,c,pool,K,at,reg,ages=[data[x] for x in ('q','strict' if strict else 'wd','s','c','pool','K','at','reg','ages')]
    m=m.reindex(q.index); age=age.reindex(q.index);wd=wd.reindex(q.index)
    if fill=='all_residual':m=m.fillna(0)
    if fill=='all_lineage':m=m.fillna(wd)
    rows=[];cover=[]
    for u,z in s.groupby('u'):
        if without_hawaii and u=='HAW':continue
        if far and at.km.get(u,0)<=300:continue
        if old and (u not in ages.index or not np.isfinite(ages[u])):continue
        base=pool[u]
        def part(names):
            x=pd.DataFrame({'y':wd.reindex(names),'m':m.reindex(names),'age':age.reindex(names),'g':q.genus.reindex(names)}).loc[lambda x:K.reindex(x.index).fillna(False)].dropna(subset=['y'])
            before=len(x);x=x.dropna(subset=['m'])
            if maxage is not None:x=x[x.age.le(maxage)]
            if old:x=x[x.age.gt(ages[u]+5)]
            after=len(x)
            if vote:x=x.groupby('g')[['y','m']].mean()
            return x,before,after
        names=[z.sp[z.end],z.sp[~z.end],base.sp[~base.wide],base.sp[base.wide]]
        x=[part(v) for v in names]; E,A,N,W=[v[0] for v in x]
        cover.append(dict(panel=label,unit=u,region=reg.get(u),**{k+suffix:v[i] for k,v in zip(('end','arrival','narrow','wide'),x) for suffix,i in [('_known',1),('_matched',2)]}))
        if any(len(v)<n for v,n in zip((E,A,N,W),(10,20,10,10))) or pd.isna(reg.get(u)):continue
        def contrast(v):return float(100*(E[v].mean()-A[v].mean()-N[v].mean()+W[v].mean()))
        L=contrast('m');T=contrast('y');R=T-L
        rows.append(dict(unit=u,region=str(reg[u]),L=L,W=R,D=L-R,T=T,ne=len(E),na=len(A)))
    p=pd.DataFrame(rows,columns=['unit','region','L','W','D','T','ne','na'])
    return summarize(p,label),cover,p

def main():
    pa=argparse.ArgumentParser()
    for s in ('pre','wgs','geo','isl','gbotb','gbmb','out'):pa.add_argument('--'+s,required=True)
    args=pa.parse_args();out=Path(args.out);out.mkdir(exist_ok=True,parents=True)
    data=build(args); audit=data['audit'];print('ROSTER',audit,flush=True)
    (out/'ROSTER.json').write_text(json.dumps(audit,indent=2))
    if audit['mapped_island_entities']<100 or audit['matched_archipelagos']<15:raise RuntimeError('public roster insufficient')
    rows=[];coverage=[];models={}
    def eval_model(path,key,ard):
        p,l,tips,y,aud=tree_inputs(path,data);f=infer(p,l,y,ard)
        vals=np.array([connection(f,int(i)) for i in tips.index])
        m=pd.Series(vals[:,0],index=tips.to_numpy());age=pd.Series(vals[:,2],index=tips.to_numpy())
        target=data['wd'].reindex(tips.to_numpy())
        train=pd.Series(np.isfinite(y[tips.index]),index=tips.to_numpy())
        known=train&target.notna()&m.notna()
        # Descriptive continental diagnostic, not independent held-out model fit.
        end=data['s'].loc[data['s'].end,'sp'].drop_duplicates()
        end=end[data['K'].reindex(end).fillna(False).to_numpy()]
        endemic=pd.DataFrame({'y':data['wd'].reindex(end),'m':m.reindex(end),'age':age.reindex(end)})
        woody=endemic[endemic.y.eq(1)]
        leak=set(end)&set(data['c'].sp)
        if leak:raise RuntimeError('endemic label conflicts with continental occurrence')
        aud.update(rates=f['rates'],boundary=f['boundary'],loglik=f['loglik'],continental_matched=int(known.sum()),continental_ancestral_state_agreement=float(((m[known]>=.5)==target[known]).mean()),woody_endemic_known=int(len(woody)),woody_endemic_matched=int(woody.m.notna().sum()),woody_endemic_ancestral_woody=int(woody.m.ge(.8).sum()),woody_endemic_ancestral_herb=int(woody.m.le(.2).sum()),woody_endemic_ambiguous=int(woody.m.between(.2,.8,inclusive='neither').sum()))
        models[key]=aud
        print(key,aud,flush=True)
        return m,age
    def add(m,age,label,**kw):
        a,b,p=decompose(data,m,age,label,**kw);rows.extend(a);coverage.extend(b);return p
    m,age=eval_model(args.gbotb,'GBOTB_ER',False)
    primary=add(m,age,'GBOTB_ER')
    # Matched genus-based decomposition, exact tree support retained.
    gm=data['gm'];g=data['q'].genus.map(gm['mean'].where(gm['size']>=2));common=m.reindex(g.index).notna()&g.notna()
    add(m.reindex(g.index).where(common),age,'GBOTB_ER_common_genus')
    add(g.where(common),age,'v119_genus_on_tree_common')
    for label,kw in [('age_le20',dict(maxage=20)),('age_le50',dict(maxage=50)),('one_genus',dict(vote=True)),('no_Hawaii',dict(without_hawaii=True)),('far_300',dict(far=True)),('strict_form',dict(strict=True)),('predates_geological_age',dict(old=True)),('unmatched_all_residual',dict(fill='all_residual')),('unmatched_all_lineage',dict(fill='all_lineage'))]:
        add(m,age,label,**kw)
    m2,a2=eval_model(args.gbotb,'GBOTB_ARD',True);add(m2,a2,'GBOTB_ARD')
    m3,a3=eval_model(args.gbmb,'GBMB_ER',False);add(m3,a3,'GBMB_ER')
    # Common-roster backbone check avoids comparing on different taxon samples.
    common=m.notna()&m3.reindex(m.index).notna()
    add(m.where(common),age,'GBOTB_ER_backbone_common')
    add(m3.reindex(m.index).where(common),a3,'GBMB_ER_backbone_common')
    R=pd.DataFrame(rows);R['holm_primary']=np.nan
    i=R.index[(R.panel=='GBOTB_ER')&R.part.isin(['L','W','D'])&R.p.notna()]
    if len(i)==3:R.loc[i,'holm_primary']=holm(R.loc[i,'p'])
    R.to_csv(out/'RESULTS.csv',index=False)
    pd.DataFrame(coverage).to_csv(out/'COVERAGE.csv',index=False)
    primary.to_csv(out/'PRIMARY_ARCHIPELAGO.csv',index=False)
    (out/'TREE_AUDIT.json').write_text(json.dumps(models,indent=2))
    status='estimated' if len(i)==3 else 'support_stop'
    (out/'DECISION.json').write_text(json.dumps(dict(status=status,primary_units=len(primary),roster_identity=audit['roster_identity'],limitations='Ancestral association not timing of colonization, in-situ transition, or diversification rate; missing tips may be nonrandom.'),indent=2))
    print(R.to_string(index=False),flush=True)
if __name__=='__main__':main()
