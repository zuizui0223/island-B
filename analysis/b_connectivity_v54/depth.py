"""Outcome-blind completeness audit; do not construct any graphs."""
import argparse,hashlib,json,os,pickle,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix

def match(a,b,min_groups=10,min_pairs=30):
    a=a.sort_index();b=b.sort_index()
    X=np.log(a[['iq','dq']].to_numpy());Y=np.log(b[['iq','dq']].to_numpy())
    delta=np.abs(X[:,None,:]-Y[None,:,:]);good=(delta<=np.log(1.25)+1e-12).all(2)
    ii,jj=np.where(good);m=len(ii)
    if m==0:return a.iloc[:0],b.iloc[:0],'infeasible'
    rows=[];cols=[];data=[];lo=[];hi=[];nv=m
    def constraint(ix,values,lb,ub):
        k=len(lo);rows.extend([k]*len(ix));cols.extend(ix);data.extend(values);lo.append(lb);hi.append(ub)
    for side,ind in [(a,ii),(b,jj)]:
        for i in range(len(side)):
            v=np.flatnonzero(ind==i).tolist()
            constraint(v,[1]*len(v),0,1)
        for key in ['block','source']:
            indicator=[]
            for group in sorted(side[key].unique(),key=str):
                nodes=np.flatnonzero(side[key].eq(group).to_numpy())
                v=np.flatnonzero(np.isin(ind,nodes)).tolist()
                if not v:continue
                indicator.append(nv);nv+=1
                constraint(v+[indicator[-1]],[1]*len(v)+[-1],0,np.inf)
            constraint(indicator,[1]*len(indicator),min_groups,np.inf)
    constraint(list(range(m)),[1]*m,min_pairs,np.inf)
    def solve(cost):
        M=coo_matrix((data,(rows,cols)),shape=(len(lo),nv)).tocsc()
        return milp(cost,integrality=np.ones(nv),bounds=Bounds(0,1),constraints=LinearConstraint(M,lo,hi),options={'time_limit':60,'mip_rel_gap':0})
    c=np.zeros(nv);c[:m]=-1
    first=solve(c)
    if first.status==2:return a.iloc[:0],b.iloc[:0],'infeasible'
    if first.status!=0: return a.iloc[:0],b.iloc[:0],'unresolved_cardinality'
    count=int(np.rint(first.x[:m].sum()))
    constraint(list(range(m)),[1]*m,count,count)
    c[:m]=delta[ii,jj].sum(1)
    second=solve(c)
    if second.status!=0:return a.iloc[:0],b.iloc[:0],'unresolved_cost'
    keep=second.x[:m]>.5
    aa,bb=a.iloc[ii[keep]],b.iloc[jj[keep]]
    assert len(aa)==count and aa.index.is_unique and bb.index.is_unique
    assert good[ii[keep],jj[keep]].all()
    assert min(aa.block.nunique(),aa.source.nunique(),bb.block.nunique(),bb.source.nunique())>=min_groups
    return aa,bb,'optimal'

def fixture():
    a=pd.DataFrame({'iq':[.1,.2],'dq':[.2,.3],'block':['a','b'],'source':['c','d']})
    b=pd.DataFrame({'iq':[.11,.19,.4],'dq':[.22,.31,.6],'block':['e','f','g'],'source':['h','i','j']})
    aa,bb,status=match(a,b,2,2);assert len(aa)==len(bb)==2 and status=='optimal'
    assert match(a,b,3,2)[2]=='infeasible'
    print('Cluster constrained matching fixtures passed.')
def run(p,archive,out):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ARCHIVE
    ids,_,_,_,_,focus,donors,_,env,_=pickle.load(open(p,'rb'))
    assert len(ids)==2234 and len(focus)==848
    with zipfile.ZipFile(archive) as z:
        def read(path,cols):return pd.read_csv(z.open(path),compression='gzip',usecols=cols)
        ledger=read('fixed/source/current/evidence/direct_only_trait_ledger.csv.gz',['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality'])
        flora=read('fixed/canonical/input/chapter1_status_flora.csv.gz',['island_id','accepted_species'])
        main=read('fixed/source/source/gift_native_mainland_flora.csv.gz',['entity_ID','work_species'])
    axes=['flower_primary_color','floral_form','floral_symmetry']
    t=ledger[ledger.trait_name.isin(axes)&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna()&~ledger.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    wide=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value')
    full=set(wide.dropna(subset=axes).index);two=set(wide.dropna(subset=axes[1:]).index)
    assert full==set(ids) and full<=two
    island=flora.groupby('island_id').accepted_species.agg(set).to_dict();main=main.groupby('entity_ID').work_species.agg(set).to_dict()
    north=env.loc[focus].query("analysis_regime=='northern_midlatitude'").copy()
    assert len(north)==742 and north.log_island_area_km2.notna().all()
    # Rank-based quartiles with stable island ID tie-break; exactly floor(n/4) per extreme.
    order=north.sort_index().sort_values('log_island_area_km2',kind='stable').index
    low=set(order[:len(north)//4]);high=set(order[-(len(north)//4):])
    report=[];summary=[];balance=[]
    for panel,known in [('three_axis',full),('two_axis',two)]:
        rows=[]
        for i in north.index:
            I=island[i];D=set().union(*(main[j] for j in donors[i]));ni=len(I&known);nd=len(D&known)
            iq=ni/len(I);dq=nd/len(D)
            rows.append(dict(island=i,area='small' if i in low else 'large' if i in high else 'middle',ic=ni,dc=nd,ir=len(I),dr=len(D),iq=iq,dq=dq,block=north.at[i,'spatial_block'],source=donors[i][0]))
        d=pd.DataFrame(rows).set_index('island')
        counts=d.ic.ge(30)&d.dc.ge(30)
        cover=np.maximum(d.iq,d.dq)<=1.25*np.minimum(d.iq,d.dq)+1e-12
        e=d[counts&cover];a,b,status=match(e[e.area.eq('small')],e[e.area.eq('large')])
        stats=lambda x:(len(x),x.block.nunique(),x.source.nunique())
        ne,be,se=stats(e);ns,bs,ss=stats(a);nl,bl,sl=stats(b)
        gate=ne>=100 and min(be,se)>=20 and ns>=30 and min(bs,ss,bl,sl)>=10
        report.append(dict(panel=panel,reference_species=len(known),north_total=len(d),count_eligible=int(counts.sum()),coverage_count_eligible=ne,eligible_blocks=be,eligible_donors=se,small_large_pairs=ns,small_blocks=bs,small_donors=ss,large_blocks=bl,large_donors=sl,depth_gate=gate,solver_status=status))
        for label,x in [('all',d),('eligible',e),('small_all',d[d.area.eq('small')]),('large_all',d[d.area.eq('large')]),('small_matched',a),('large_matched',b)]:
            n,blocks,sources=stats(x)
            s=dict(panel=panel,group=label,n=n,blocks=blocks,sources=sources)
            for col in ['ic','dc','ir','dr','iq','dq']:
                for metric,q in [('min',0),('median',.5),('max',1)]:s[f'{col}_{metric}']=x[col].quantile(q) if n else np.nan
            summary.append(s)
        if ns:
            for col in ['iq','dq']:
                ratio=np.maximum(a[col].to_numpy(),b[col].to_numpy())/np.minimum(a[col].to_numpy(),b[col].to_numpy())
                balance.append(dict(panel=panel,coverage=col,pairs=ns,max_ratio=ratio.max(),median_ratio=np.median(ratio)))
        # Keep the fallback's graph outcomes and selection untouched when primary passes.
        if gate:
            with (out.parent/'eligible_private.pkl').open('wb') as f:pickle.dump((panel,wide.dropna(subset=axes if panel=='three_axis' else axes[1:])[axes if panel=='three_axis' else axes[1:]],e,a,b,island,main,donors),f)
            break
    pp=pd.DataFrame(report);pp.to_csv(out/'DEPTH.csv',index=False);pd.DataFrame(summary).to_csv(out/'COVERAGE.csv',index=False);pd.DataFrame(balance).to_csv(out/'BALANCE.csv',index=False)
    status='depth_pass_'+pp.iloc[-1].panel if pp.iloc[-1].depth_gate else 'depth_fail'
    (out/'DECISION.json').write_text(json.dumps({'status':status,'three_axis_reference_species':len(full),'two_axis_reference_species':len(two),'graph_outcomes_calculated':False},indent=2)+'\n')
    print(pp.to_string(index=False));print(pd.DataFrame(summary)[['panel','group','n','ic_median','dc_median','iq_median','dq_median']].to_string(index=False));print(status)
if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--output',type=Path);v=a.parse_args()
    if v.private_pickle:run(v.private_pickle,v.archive,v.output)
