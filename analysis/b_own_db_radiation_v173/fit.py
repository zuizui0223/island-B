"""Targeted fragmentation moderation: separate suppression, promotion and paired niche contrasts."""
import argparse,importlib.util,json,pathlib,sys
import numpy as np,pandas as pd
from scipy.stats import t
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v172fit',ROOT/'b_own_db_radiation_v172'/'fit.py');r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
v=r.v;K=['island_id','genus'];A='assurance';D='guild_fd';F='within_fragment';H='within_climate'
E='entry_rate';M='movement_rate';S='split_rate';Y=[E,M,S]
PRIMARY=['F_x_A','F_x_D','F_x_A_x_D']
# Full hierarchy plus alternative geographic moderation terms. A and D source values
# are separately standardized on the fixed complete panel, never averaged raw across sources.
TERMS={'F_x_A':[F,A],'F_x_D':[F,D],'A_x_D':[A,D],'F_x_A_x_D':[F,A,D],
       'A_x_gap':['inner_gap',A],'D_x_gap':['inner_gap',D],
       'A_x_outer':['outer_gap',A],'D_x_outer':['outer_gap',D],
       'A_x_H':[H,A],'D_x_H':[H,D],'F_x_H':[F,H]}
G=[x for x in r.G if x!='clim_coverage']
BASE_TARGETS=[F,A,D]+PRIMARY
def weights(q):return v.weights(q)
def scale(q,cols):
    a=q[cols].to_numpy(float);return v.scale(a,weights(q))
def expand(q,mu=None,sd=None,cols=None):
    q=q.copy();cols=sorted(set(x for m in TERMS.values() for x in m)) if cols is None else cols
    if mu is None:mu,sd=scale(q,cols)
    assert np.all(sd>1e-12)
    z=(q[cols].to_numpy(float)-mu)/sd;zz=pd.DataFrame(z,index=q.index,columns=cols)
    for name,mm in TERMS.items():q[name]=zz[mm].prod(axis=1)
    return q,zz,mu,sd,cols
def holm(tests):
    for family in sorted(set(z['family'] for z in tests)):
        x=[z for z in tests if z['family']==family and 'p' in z];h=0
        for i,z in enumerate(sorted(x,key=lambda z:z['p'])):
            h=max(h,min(1,(len(x)-i)*z['p']));z['p_holm']=h
def context(p,d,dist,mode):
    z=p/'v173_context'
    if mode=='legacy':
        q=d.copy();q[A]=q.assurance_rank_all;q[D]=q.partner_guild_fd
        x=[k for k in r.B if k not in ['assurance_rank_all','partner_guild_fd']]
        return q,x
    am,dm={'regional':('rank_nonfocal','FD_global'),'core':('rank_nonfocal','FD_core'),'local_FD':('rank_nonfocal','FD_local'),'local_both':('local_auto','FD_local'),'focal':('rank_focal','FD_focal'),'focal_single':('rank_focal_single','FD_focal'),'focal_local_FD':('rank_focal','FD_local_focal'),'FS':('FS_nonfocal','FD_global')}[mode]
    a=pd.read_csv(z/f'{am}_{dist}.csv.gz');f=pd.read_csv(z/f'{dm}_{dist}.csv.gz')
    ac={'local_auto':'autonomous_capacity','FS_nonfocal':'af_FS'}.get(am,'assurance_rank_all')
    a=a.rename(columns={i:(A if i==ac else 'ctx_'+i) for i in a if i not in K})
    f=f.rename(columns={i:(D if i=='partner_guild_fd' else 'ctx_'+i) for i in f if i not in K})
    x=[i for i in list(a)+list(f) if i not in K+[A,D]]
    return d.merge(a,on=K,validate='many_to_one').merge(f,on=K,validate='many_to_one'),x
def held(raw,base,x,y,pairs):
    cnt=raw.groupby('block').island_id.nunique();loads=[0]*5;assign={}
    for k in sorted(cnt.index,key=lambda a:(-cnt[a],str(a))):
        i=int(np.argmin(loads));assign[k]=i;loads[i]+=int(cnt[k])
    f=raw.block.map(assign);out=[]
    labels=y+[a+' minus '+b for a,b in pairs]
    for i in range(5):
        tr=raw[f.ne(i)];te=raw[f.eq(i)];rep=tr.genus.value_counts();rep=rep[rep.ge(2)].index
        tr=tr[tr.genus.isin(rep)];te=te[te.genus.isin(rep)]
        if len(tr)<200 or len(te)<30 or te.island_id.nunique()<5:continue
        try:
            a,_,mu,sd,cols=expand(tr);b,_,_,_,_=expand(te,mu,sd,cols)
            w=weights(a);aa=a[x+y].to_numpy(float);bb=b[x+y].to_numpy(float);m,s=v.scale(aa,w)
            if np.min(s)<=1e-10:continue
            aa=(aa-m)/s;bb=(bb-m)/s
            gg=pd.DataFrame(aa*w[:,None],index=a.index).groupby(a.genus).sum().div(pd.Series(w,index=a.index).groupby(a.genus).sum(),axis=0)
            aa-=gg.reindex(a.genus).to_numpy();bb-=gg.reindex(b.genus).to_numpy();k=len(x)
            X,Y0=aa[:,:k]*np.sqrt(w)[:,None],aa[:,k:]*np.sqrt(w)[:,None]
            if np.linalg.matrix_rank(X)<k:continue
            def losses(ix):
                beta=np.linalg.lstsq(X[:,ix],Y0,rcond=None)[0];e=bb[:,k:]-bb[:,ix]@beta;z=np.c_[e,*[e[:,y.index(u)]-e[:,y.index(vv)] for u,vv in pairs]]
                return np.average(z*z,axis=0,weights=weights(b))
            full=losses(list(range(k)));reduced=losses([j for j,t0 in enumerate(x) if t0 not in PRIMARY])
            out.append({'rows':len(te),'regions':int(te.island_id.nunique()),'full_mse':full.tolist(),'without_fragment_moderation_mse':reduced.tolist(),'gain':(reduced-full).tolist()})
        except (AssertionError,np.linalg.LinAlgError):continue
    return {'labels':labels,'folds':out}
def model(d,base,y,pairs,cv=False):
    base=list(dict.fromkeys(base+[A,D]))
    raw=v.clean(d,base+y).copy()
    su=v.support(raw)
    if len(raw)<120 or su['islands']<15 or su['blocks']<8:return {'status':'insufficient','support':su}
    tier='main' if len(raw)>=200 and su['blocks']>=15 else 'exploratory_low_blocks'
    # Constant nuisance is removed, but constant model-defining variables are not fabricated.
    if any(raw[k].nunique()<2 for k in [A,D,F,H,'outer_gap','inner_gap']+y):return {'status':'constant target/outcome','support':su}
    q,zz,_,_,_=expand(raw);x=BASE_TARGETS+['A_x_D']+[k for k in TERMS if k not in PRIMARY+['A_x_D']]+[k for k in base if k not in BASE_TARGETS]
    x=list(dict.fromkeys(k for k in x if q[k].nunique()>1 and q[k].std()>1e-10))
    mat,_,_,_,_=v.prepare(q,x,y);X=mat[:,:len(x)];ke=[];drop=[]
    for j,k in enumerate(x):
        a=X[:,ke+[j]]
        if np.linalg.matrix_rank(a,tol=np.linalg.norm(a,ord=2)*1e-10)>len(ke):ke.append(j)
        else:drop.append(k)
    x=[x[j] for j in ke]
    if not all(k in x for k in BASE_TARGETS):return {'status':'target collinearity','support':su,'dropped':drop}
    a,gg,bb,w,sd=v.prepare(q,x,y);k=len(x);X,Y0=a[:,:k],a[:,k:];M0=a.T@a;ng=gg.max()+1;nb=bb.max()+1;n=len(q);df=min(ng,nb)-1
    if n-k-ng<=20:return {'status':'insufficient residual df','support':su}
    condition=float(np.linalg.cond(X))
    if condition>1e4:return {'status':'ill-conditioned','support':su,'condition':condition,'dropped':drop}
    if condition>1e3:tier='exploratory_high_condition'
    B=np.linalg.solve(M0[:k,:k],M0[:k,k:]);bread=np.linalg.inv(M0[:k,:k]);tests=[];cov={};joint=[]
    sx=dict(zip(x,sd[:k]));sy=dict(zip(y,sd[k:]))
    # Slope with respect to one regional SD of fragmentation at the four low/high
    # A and D combinations, all other standardized modifiers centered.
    regimes={}
    for aa in [-1,1]:
        for dd in [-1,1]:
            label=f'A{aa:+d}_D{dd:+d}'
            mask=(np.abs(zz[A]-aa)<=.75)&(np.abs(zz[D]-dd)<=.75)
            z=q.loc[mask];regimes[label]={'A':aa,'D':dd,'rows':len(z),'regions':int(z.island_id.nunique()),'fragment_z_range':None if len(z)<2 else float(zz.loc[mask,F].quantile(.9)-zz.loc[mask,F].quantile(.1))}
    def meat(score,lab):
        l=pd.factorize(lab)[0];g=l.max()+1;su0=np.zeros((g,k));np.add.at(su0,l,score)
        return g/(g-1)*(n-1)/(n-k-ng)*(su0.T@su0)
    def unit(k0):a0=np.zeros(k);a0[x.index(k0)]=1.;return a0
    labels=[(s0,np.eye(len(y))[i]) for i,s0 in enumerate(y)]+[(u+' minus '+v0,np.eye(len(y))[y.index(u)]-np.eye(len(y))[y.index(v0)]) for u,v0 in pairs]
    for lab,vec in labels:
        b=B@vec;score=X*(Y0@vec-X@b)[:,None];C=meat(score,gg)+meat(score,bb)-meat(score,gg*(nb+1)+bb);V=bread@C@bread;cov[lab]=C.tolist()
        def test(name,coef,family,reg=None):
            beta=float(coef@b);var=float(coef@V@coef);z={'test':name,'response':lab,'family':family,'weights':{x[i]:float(c0) for i,c0 in enumerate(coef) if c0!=0},'beta':beta}
            if reg is not None:z['regime']=reg
            if var>0:
                se=np.sqrt(var);z.update(se=float(se),p=float(2*t.sf(abs(beta/se),df)),lo=float(beta-t.ppf(.975,df)*se),hi=float(beta+t.ppf(.975,df)*se))
            tests.append(z)
        for name in BASE_TARGETS:
            family=('modifier_contrast' if ' minus ' in lab else 'modifier_outcome') if name in PRIMARY else ('main_contrast' if ' minus ' in lab else 'main_outcome')
            test(name,unit(name),family)
        for name,reg in regimes.items():
            aa=reg['A'];dd=reg['D']
            c0=unit(F)+aa*unit('F_x_A')/sx['F_x_A']+dd*unit('F_x_D')/sx['F_x_D']+aa*dd*unit('F_x_A_x_D')/sx['F_x_A_x_D']
            # Evaluate all four regimes; insufficient quadrant support explicitly flagged.
            test('fragment_slope_'+name,c0,'regime_contrast' if ' minus ' in lab else 'regime_outcome',name)
    holm(tests);look={(z['test'],z['response']):z for z in tests}
    # Intersection-union: a relative contrast is NOT evidence of both processes.
    if 'split_rate' in y and 'movement_rate' in y:
        for tag in PRIMARY+['fragment_slope_'+k0 for k0 in regimes]:
            m=look[tag,'movement_rate'];s0=look[tag,'split_rate']
            if 'se' not in m or 'se' not in s0:continue
            j={'test':tag,'family':'IUT_regime' if tag.startswith('fragment_slope') else 'IUT_moderator','movement_beta':m['beta'],'split_beta':s0['beta'],'p_suppression':float(t.cdf(m['beta']/m['se'],df)),'p_promotion':float(t.sf(s0['beta']/s0['se'],df))}
            j['p']=max(j['p_suppression'],j['p_promotion']);joint.append(j)
    holm(joint)
    out={'status':'fit','tier':tier,'support':su,'predictors':x,'responses':y,'pairs':pairs,'matrix':M0.tolist(),'pooled_cov':cov,'df':int(df),'response_sd':sy,'predictor_sd':sx,'dropped':drop,'condition':condition,'tests':tests,'joint':joint,'regimes':regimes}
    if cv:out['held']=held(raw,base,x,y,pairs)
    return out
def main(p,out):
    rg=r.ready(pd.read_csv(p/'v172_ranges/recon.csv.gz'));mt=r.ready(pd.read_csv(p/'v172_matched/recon.csv.gz'));fu=r.ready(pd.read_csv(p/'v172_functional/recon.csv.gz'))
    result={'scope':'Fixed v172 multi-area endpoint lineage exposure carrier; new region-deduplicated nonfocal and focal source contexts. Predeclared F x A and F x D and hierarchical triple interaction; F within-island same-elevation patch fragmentation, not measured migration. Conditional on geographic isolation, climate heterogeneity and documented interaction effort. Outcome-specific rates and paired standardized differences; IUT separately asks negative movement and positive split. Climate and functional BM/OU same local species per matched group. Source-relative assurance rank, guild FD positive observed links, not pollination efficacy; projected vs direct local contexts distinguished. Group residual dependence and two-way clusters; low block models exploratory. No causal inference.','context':json.loads((p/'v173_context/receipt.json').read_text()),'panels':[]}
    if (p/'v173_context/focal_single_receipt.json').exists():result['focal_single_context']=json.loads((p/'v173_context/focal_single_receipt.json').read_text())
    def add(axis,protocol,q,dist,mode,y,pairs,extra=(),frag='frag250',cv=False,sub=None):
        q=q.copy();q,eff=context(p,q,dist,mode)
        if frag!='frag250':
            t0=pd.read_csv(p/'v173_context'/f'terrain_{dist}.csv.gz');q=q.merge(t0[['island_id',frag+'_regional']],on='island_id',validate='many_to_one');q[F]=q[frag+'_regional']
        if sub=='remote':q=q[q.outer_gap.ge(np.log1p(300))]
        if sub=='covered':q=q[q.island_coverage.ge(.5)]
        f=model(q,G+eff+list(extra),y,pairs,cv)
        result['panels'].append({'axis':axis,'protocol':protocol,'source_scope':mode,'fragment':frag,'fit':f})
        print(axis,protocol,mode,frag,f['status'],f.get('tier'),f['support'],flush=True)
    P=[(M,E),(S,E),(S,M)]
    for axis,q in rg.groupby('protocol'):
        dist=500 if axis=='range500' else 250
        q['balance']=np.log((q.regional_split+.5)/(q.local_gains+.5))
        q['movement_per_target']=np.log1p(q.local_gains.clip(lower=0)/(q.local_time*(q.n_islands-1))/.01)
        q['log_local_exposure']=np.log(q.local_time);q['log_outside_exposure']=np.log(q.total_time-q.local_time)
        add(axis,'primary_rate_balance',q,dist,'regional',Y+['balance'],P,cv=axis in ['range250','range500'])
        if axis not in ['range250','range500']:continue
        for mode in ['legacy','core','local_FD','local_both','focal','focal_single','focal_local_FD','FS']:
            add(axis,'source_sensitivity',q,dist,mode,Y+['balance'],P,cv=mode=='local_FD')
        for frag in ['frag500','frag250_4']:add(axis,'alternate_terrain',q,dist,'regional',Y+['balance'],P,frag=frag)
        for sub in ['remote','covered']:add(axis,sub,q,dist,'regional',Y+['balance'],P,sub=sub)
        add(axis,'count_conditioned',q,dist,'regional',Y+['balance'],P,extra=['log_n_species'])
        add(axis,'per_target_gain',q,dist,'regional',[E,'movement_per_target',S],[(S,'movement_per_target'),('movement_per_target',E)])
        add(axis,'counts_exposure_adjusted',q,dist,'regional',['log_entry','log_local_gains','log_regional_split'],[('log_regional_split','log_local_gains'),('log_local_gains','log_entry')],extra=['log_local_exposure','log_outside_exposure'])
    for axis,q in mt.groupby('protocol'):
        dist=int(axis.split('_')[-1]);functional=q.axis.iloc[0]!='coordinate_only'
        x=['coordinate_coverage','crown_age']+(['trait_coverage','log_trait_refs'] if functional else [])
        y=Y+['climate_BM','climate_OU10']+(['functional_BM','functional_OU10'] if functional else [])
        pairs=P+[(a,b) for a in [S,M] for b in y[3:]]+([('climate_BM','functional_BM'),('climate_OU10','functional_OU10')] if functional else [])
        add(axis,'same_species_rates',q,dist,'regional',y,pairs,x,cv=not functional)
        if not functional:
            for mode in ['legacy','local_FD','focal','focal_single']:
                add(axis,'same_species_source',q,dist,mode,y,pairs,x)
            z=Y+['climate_relative_BM','climate_relative_OU10'];add(axis,'opportunity_scaled',q,dist,'regional',z,P+[(a,b) for a in [S,M] for b in z[3:]],x)
        if q.axis.iloc[0] in ['height_max','seed_mass_mean']:add(axis,'same_species_local_FD',q,dist,'local_FD',y,pairs,x)
    for axis,q in fu.groupby('protocol'):
        dist=int(axis.split('_')[-1]);x=['trait_coverage','crown_age','log_trait_refs']
        y=Y+['functional_BM','functional_OU10'];pairs=P+[(a,b) for a in [S,M] for b in y[3:]]
        add(axis,'functional_rates',q,dist,'regional',y,pairs,x)
        if q.axis.iloc[0] in ['height_max','seed_mass_mean','partner_portfolio']:add(axis,'functional_local_FD',q,dist,'local_FD',y,pairs,x)
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);a=p.parse_args();main(a.private,a.output)
