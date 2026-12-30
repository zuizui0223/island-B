"""V169: separate terrain, climate availability, and reproductive context.
Owner-side only; export aggregate cross-products and sandwich covariance, no keys.
"""
import argparse,json,pathlib,hashlib
import numpy as np,pandas as pd
from scipy.stats import t
K=['island_id','genus']
A='assurance_rank_all';F='within_fragment';H='within_climate';FD='partner_guild_fd'
T=['outer_gap','inner_gap',F,H,FD]
N='native_accumulation'; E='endemic_accumulation'
ABS='absolute_climate';REL='relative_climate'
L='log_absolute';O='log_opportunity';R='log_relative'
BASE_TARGETS=[A,F,H,FD,'within_relief','outer_gap','inner_gap']
def read(p):return pd.read_csv(p,dtype={'island_id':str})
def clean(d,cols):
    q=d.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+['block','genus']).copy()
    return q[q.genus.isin(q.genus.value_counts().loc[lambda x:x>=2].index)].copy()
def weights(d):return (1/d.groupby('island_id').island_id.transform('size')).to_numpy()
def scale(a,w):
    mu=np.average(a,axis=0,weights=w);sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
    return mu,sd
def z(d,k):
    a=d[k].to_numpy(float);m,s=scale(a,weights(d));return (a-m)/s
def prepare(d,x,y):
    w=weights(d);w=w*len(d)/w.sum()
    a=d[x+y].to_numpy(float);m,s=scale(a,w)
    assert np.all(s>1e-10)
    a=(a-m)/s
    gg=pd.factorize(d.genus)[0];bb=pd.factorize(d.block)[0]
    su=np.zeros((gg.max()+1,a.shape[1]));np.add.at(su,gg,a*w[:,None]);a=(a-su[gg]/np.bincount(gg,weights=w)[gg,None])*np.sqrt(w)[:,None]
    return a,gg,bb,w,s
def build(d,x,assay=A,conditional=False,extra=False,fragment='frag250'):
    d=d.copy();x=x.copy()
    if fragment!='frag250':d[F]=d[fragment]
    mods=[m for m in T if m in x]
    if conditional:
        # Replace the earlier differently scaled climate heterogeneity summary
        # with the actual opportunity denominator, including nonlinear response.
        x=[k for k in x if k!=H]+[O,'opportunity_sq']
        d['opportunity_sq']=z(d,O)**2;mods=[m if m!=H else O for m in mods]+['opportunity_sq']
    if extra:mods+=['within_relief']
    for m in mods if assay is not None else []:
        a='assurance_x_'+m; d[a]=z(d,assay)*z(d,m);x.append(a)
    if conditional or extra:
        m=O if conditional else H
        d['fragment_x_environment']=z(d,F)*z(d,m);x.append('fragment_x_environment')
    return d,x
def support(d):
    return dict(rows=len(d),islands=int(d.island_id.nunique()),genera=int(d.genus.nunique()),blocks=int(d.block.nunique()),species_island_rows=int(d.n_species.sum()),endemic_species_island_rows=int(d.endemic_n_matched.sum()))
def model(d,x,y,pairs,assay=A,cv=False):
    d=clean(d,x+y);x=[k for k in x if d[k].nunique()>1];n=len(d);su=support(d)
    if min(su['islands'],su['blocks'])<15 or n<200:return {'support':su,'status':'insufficient'}
    a,gg,bb,w,sd=prepare(d,x,y);k=len(x);X,Y=a[:,:k],a[:,k:];M=a.T@a
    if np.linalg.matrix_rank(X)<k:return {'support':su,'status':'rank failure','predictors':x}
    B=np.linalg.solve(M[:k,:k],M[:k,k:]);bread=np.linalg.inv(M[:k,:k]);ng=gg.max()+1;nb=bb.max()+1;df=min(ng,nb)-1
    targets=[v for v in x if v in BASE_TARGETS+[assay,O] or v.startswith('assurance_x_') or v=='fragment_x_environment']
    cov={};tests=[]
    for response,vec in [(v,np.eye(len(y))[i]) for i,v in enumerate(y)]+[(u+' minus '+v,np.eye(len(y))[y.index(u)]-np.eye(len(y))[y.index(v)]) for u,v in pairs]:
        b=B@vec;score=X*(Y@vec-X@b)[:,None]
        def meat(labels):
            lab=pd.factorize(labels)[0];G=lab.max()+1;s=np.zeros((G,k));np.add.at(s,lab,score)
            return G/(G-1)*(n-1)/(n-k-ng)*(s.T@s)
        m=meat(gg)+meat(bb)-meat(gg*(nb+1)+bb);V=bread@m@bread
        # Only target variances and anonymous pooled covariance needed to verify.
        cov[response]=m.tolist()
        for v in targets:
            i=x.index(v);q=dict(predictor=v,response=response,beta=float(b[i]))
            if V[i,i]>0:
                se=np.sqrt(V[i,i]);p=float(2*t.sf(abs(b[i]/se),df))
                q.update(se=float(se),p=p,lo=float(b[i]-t.ppf(.975,df)*se),hi=float(b[i]+t.ppf(.975,df)*se))
            tests.append(q)
    out=dict(status='fit',support=su,predictors=x,responses=y,pairs=pairs,response_sd=dict(zip(y,sd[k:].tolist())),matrix=M.tolist(),df=int(df),pooled_cov=cov,tests=tests,condition_number=float(np.linalg.cond(X)))
    if cv:out['cv']=held(d,x,y,pairs);out['deletion']=delete_blocks(d,x,y,pairs)
    return out
def held(d,x,y,pairs):
    # 5 balanced folds of entire geographical blocks. All scaling and genus
    # intercept estimated in training; evaluate only repeated training genera.
    a=d.groupby('block').island_id.nunique();loads=[0]*5;assign={}
    for g in sorted(a.index,key=lambda g:(-a[g],str(g))):
        i=int(np.argmin(loads));loads[i]+=int(a[g]);assign[g]=i
    f=d.block.map(assign);records=[]
    terms=['assurance_x_'+F,'assurance_x_'+H,'assurance_x_'+O,'fragment_x_environment']
    for i in range(5):
        tr=d[f.ne(i)].copy();te=d[f.eq(i)].copy();tr=clean(tr,x+y);te=te[te.genus.isin(tr.genus)]
        if len(tr)<200 or len(te)<30:continue
        w=weights(tr);a=tr[x+y].to_numpy(float);b=te[x+y].to_numpy(float);mu,sd=scale(a,w)
        if np.min(sd)<=1e-10:continue
        a=(a-mu)/sd;b=(b-mu)/sd;tmp=pd.DataFrame(a*w[:,None],index=tr.index)
        g=tmp.groupby(tr.genus).sum().div(pd.Series(w,index=tr.index).groupby(tr.genus).sum(),axis=0)
        a-=g.reindex(tr.genus).to_numpy();b-=g.reindex(te.genus).to_numpy();k=len(x);X=a[:,:k]*np.sqrt(w)[:,None];Y=a[:,k:]*np.sqrt(w)[:,None]
        if np.linalg.matrix_rank(X)<k:continue
        def loss(keep):
            co=np.linalg.lstsq(X[:,keep],Y,rcond=None)[0];res=b[:,k:]-b[:,keep]@co
            return np.array([np.average((res[:,y.index(u)]-res[:,y.index(v)])**2,weights=weights(te)) for u,v in pairs])
        full=loss(list(range(k)));rec={'rows':len(te),'islands':int(te.island_id.nunique()),'gain':{}}
        for term in terms:
            if term in x:rec['gain'][term]=(loss([i for i,k in enumerate(x) if k!=term])-full).tolist()
        records.append(rec)
    return {'pairs':pairs,'folds':records}
def delete_blocks(d,x,y,pairs):
    term='assurance_x_'+F;out=[]
    if term not in x:return {}
    for g in d.block.unique():
        q=clean(d[d.block.ne(g)],x+y)
        if len(q)<200:continue
        try:a,_,_,_,_=prepare(q,x,y)
        except AssertionError:continue
        k=len(x);X=a[:,:k];Y=a[:,k:]
        if np.linalg.matrix_rank(X)<k:continue
        b=np.linalg.lstsq(X,Y,rcond=None)[0][x.index(term)]
        out.append([float(b[y.index(u)]-b[y.index(v)]) for u,v in pairs])
    return {'pairs':pairs,'n':len(out),'min':np.min(out,axis=0).tolist(),'max':np.max(out,axis=0).tolist(),'negative_n':np.sum(np.array(out)<0,axis=0).tolist()} if out else {}
def main(p,out):
    des={x['axis']:x for x in json.loads((p/'v166_carrier/receipt.json').read_text())['panels']}
    un=read(p/'v166_carrier/undated_climate.csv.gz')
    op=un[['island_id','raster_V']].drop_duplicates();assert not op.island_id.duplicated().any()
    ras=read(p/'island_raster_metrics_v1461.csv.gz')[['island_id','frag250','frag500','frag250_4','max_native_stride','n_dem_cells','n_climate_cells']]
    rank=read(p/'v168_context/rank_union_all_endpoints.csv.gz');fd=read(p/'v166_context/projected_FD.csv.gz')
    # Freeze matched v168 roster before any sensitivity fits.
    rx=[k for k in rank if k not in K];fx=[k for k in fd if k not in K]
    res={'scope':'Same-species dated and expanded undated carriers; standardized equal-island weighted genus FE; two-way spatial/genus clustered contrasts. Projected nonfocal assays, not island-local experiments. Terrain fragmentation = disconnected same-band land patches, not measured gene flow. Relative climate disparity denominator = 2 times polygon climate variance trace. Distinguish raw dispersion from ratio and availability-conditioned absolute response. All source protocols overlap.','panels':[]}
    def add(panel,protocol,d,x,y,pairs,conditional=False,extra=False,fragment='frag250',cv=False,assay=A):
        d,x=build(d,x,assay,conditional,extra,fragment);q=model(d,x,y,pairs,assay,cv)
        res['panels'].append(dict(panel=panel,protocol=protocol,fragment=fragment,assay=assay,fit=q));print(panel,protocol,fragment,q['support'],q['status'],flush=True)
    def carrier(axis):
        if axis=='undated':
            d=un.drop(columns=['raster_V','frag500','frag250_4','max_native_stride','n_dem_cells','n_climate_cells'])
            x=des['undated_climate']['x'].copy()
            d[ABS]=np.log1p(d.raw);d[REL]=np.log1p(d.raster_relative)
        else:
            d=read(p/'v167_history'/(axis+'.csv.gz'));x=des[axis]['x']+['crown_age']
            d[ABS]=d.climate_disparity;d[REL]=d.climate_rel_disparity
        d=d.merge(op,on='island_id',validate='many_to_one').merge(ras,on='island_id',validate='many_to_one');assert np.allclose(d[F],d.frag250)
        d[N]=d.log_n_species;d[E]=np.log1p(d.endemic_n_matched);d[L]=np.log(np.expm1(d[ABS]));d[O]=np.log(2*d.raster_V);d[R]=d[L]-d[O]
        assert np.allclose(d[REL],np.logaddexp(0,d[R]),atol=1e-10)
        return d,x
    mainy=[N,E,ABS,REL];mainpairs=[(N,ABS),(N,REL),(E,ABS),(E,REL)]
    for axis in ['coordinate_only','undated']:
        d,x=carrier(axis)
        # Wider geography-only scope (no assay or interaction-document gate).
        add(axis,'geography_only_all',clean(d,x+mainy),x,mainy,mainpairs,assay=None)
        if axis=='undated':
            d['null_excess_absolute']=np.arcsinh(d.raw-2*d.raster_V*d.mean_inv_cells)
            d['null_excess_relative']=np.arcsinh(d.raster_relative-d.mean_inv_cells)
            d['raw_untransformed']=np.arcsinh(d.raw)
            ny=[N,E,'raw_untransformed','null_excess_absolute','null_excess_relative']
            npairs=[(N,v) for v in ny[2:]]+[(E,v) for v in ny[2:]]
            add(axis,'geography_only_null_adjusted',clean(d,x+ny),x,ny,npairs,assay=None)
        d=d.merge(rank,on=K,validate='one_to_one');base=clean(d,x+rx+mainy+[L,O,R,'frag500','frag250_4']);q=base.merge(fd,on=K,validate='one_to_one');xjoint=x+rx+fx;q=clean(q,xjoint+mainy+[L,O,R])
        add(axis,'v168_joint',q,xjoint,mainy,mainpairs,cv=True)
        if axis=='undated':
            add(axis,'joint_null_adjusted',q,xjoint,ny,npairs)
        add(axis,'exact_log_decomposition',q,xjoint,[N,L,O,R],[(N,L),(N,R)],cv=False)
        # Common support, exact availability in the predictor set, not a divisive outcome.
        add(axis,'opportunity_conditioned',q,xjoint,[N,E,ABS,L,R],[(N,ABS),(N,L),(E,ABS),(E,L)],conditional=True,extra=True,cv=True)
        for frag in ('frag500','frag250_4'):
            add(axis,'opportunity_conditioned',q,xjoint,[N,E,ABS,L,R],[(N,ABS),(N,L),(E,ABS),(E,L)],conditional=True,extra=True,fragment=frag)
            add(axis,'v168_joint',q,xjoint,mainy,mainpairs,fragment=frag)
        add(axis,'no_FD_same_keys',q,x+rx,mainy,mainpairs)
        add(axis,'no_FD_expanded',base,x+rx,mainy,mainpairs)
        add(axis,'no_FD_expanded_conditioned',base,x+rx,[N,E,ABS,L,R],[(N,ABS),(N,L),(E,ABS),(E,L)],conditional=True,extra=True)
        if axis=='coordinate_only':
            # No LGM land link is a historical stratum rather than proof of oceanic origin.
            hs=read(p/'v155_past_matched.csv');qh=q.merge(hs,on='island_id',validate='many_to_one')
            add(axis,'no_LGM_joint',qh[qh.no_lgm_connection.eq(1)],xjoint,mainy,mainpairs)
            yy=des[axis]['y'];add(axis,'dated_rates_joint',q,xjoint,yy,[(yy[0],v) for v in yy[1:]])
            # Numerator-only source fruit assay, same complete support for original vs new.
            fruit=read(p/'v168_context/original_AF_FS.csv.gz');a='af_original_FS';sx=[k for k in fruit if k not in K]
            qr=q.merge(fruit,on=K,validate='one_to_one');qr=clean(qr,x+sx+fx+mainy)
            add(axis,'fruit_assay_joint',qr,x+sx+fx,mainy,mainpairs,assay=a)
            add(axis,'fruit_assay_conditioned',qr,x+sx+fx,[N,E,ABS,L,R],[(N,ABS),(N,L),(E,ABS),(E,L)],conditional=True,extra=True,assay=a)
    for axis in ['reported_guild','height_max','seed_mass_mean']:
        d,x=carrier(axis);q=d.merge(rank,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one')
        y=mainy+['functional_disparity'];q=clean(q,x+rx+fx+y)
        add(axis,'functional_joint',q,x+rx+fx,y,mainpairs+[(N,'functional_disparity'),(ABS,'functional_disparity')])
        yy=des[axis]['y'];add(axis,'functional_dated_joint',q,x+rx+fx,yy,[(yy[0],v) for v in yy[1:]]+[(yy[1],yy[-2]),(yy[2],yy[-1])])
    # Full known-status flora: independent coverage from coordinate and tree carriers.
    d=read(p/'v166_carrier/full_ledger_counts.csv.gz');x=des['full_ledger_counts']['x'];yy=des['full_ledger_counts']['y'];pairs=[tuple(yy)]
    add('full_ledger','geography_only_all',d,x,yy,pairs,assay=None)
    q=d.merge(rank,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one')
    add('full_ledger','joint_rank',q,x+rx+fx,yy,pairs)
    fruit=read(p/'v168_context/original_AF_FS.csv.gz');sx=[k for k in fruit if k not in K]
    q=d.merge(fruit,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one')
    add('full_ledger','joint_fruit',q,x+sx+fx,yy,pairs,assay='af_original_FS')
    # Holm controls predeclared contrasts separately by panel/model. Primary paired
    # family = terrain, heterogeneity, assurance and interaction terms for all paired responses.
    for p0 in res['panels']:
        q=p0['fit']
        if q['status']!='fit':continue
        for typ in ('slope','contrast'):
            tests=[b for b in q['tests'] if (' minus ' in b['response'])==(typ=='contrast') and 'p' in b]
            h=0
            for i,b in enumerate(sorted(tests,key=lambda v:v['p'])):
                h=max(h,min(1,(len(tests)-i)*b['p']));b['p_holm_panel']=h
    out.write_text(json.dumps(res,separators=(',',':'),allow_nan=False))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);q=a.parse_args();main(q.private,q.output)
