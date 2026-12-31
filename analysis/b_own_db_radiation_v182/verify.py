"""Independent aggregate replay of v182 coefficient, interval, Holm and contrast algebra."""
import ast,gzip,itertools,json,pathlib
import numpy as np
from scipy.stats import t
ROOT=pathlib.Path(__file__).parent
def check_kernel():
    # Independently enumerate reassignment of exclusive visitors, retaining the
    # shared partner identities. Avoid importing private ingestion modules.
    ns={'np':np,'itertools':itertools}
    for file,names in [(ROOT.parent/'b_own_db_radiation_v180/calibrate.py',{'alpha','beta','conditional_null'}),(ROOT.parent/'b_own_db_radiation_v181/context.py',{'compare'})]:
        tree=ast.parse(file.read_text())
        exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),'pure','exec'),ns)
    vg=np.array([0,0,1,1,2,2,3,3])
    for A in itertools.combinations(range(len(vg)),4):
        A=np.array(A)
        B=np.array([0,2,5,7])
        a=np.bincount(vg[A],minlength=4).astype(float);b=np.bincount(vg[B],minlength=4).astype(float)
        z=ns['compare'](A,B,a,b,vg)
        shared=set(A)&set(B);exc=set(A)^set(B);x=len(set(A)-shared)
        vals=[]
        for aa in itertools.combinations(sorted(exc),x):
            av=np.array(sorted(shared|set(aa)),dtype=int);bv=np.array(sorted(shared|(exc-set(aa))),dtype=int)
            # Direct enumeration of ordered pairs of distinct visitors by guild.
            C=sum(vg[i]!=vg[j] for i in av for j in bv)/(len(av)*len(bv))
            W=[sum(vg[i]!=vg[j] for i,j in itertools.permutations(v,2))/(len(v)*(len(v)-1)) for v in [av,bv]]
            vals.append(C-np.mean(W))
        assert np.isclose(z[0],len(exc)/len(set(A)|set(B))) and np.isclose(z[2],np.mean(vals))
        assert np.isclose(z[3],z[1]-z[2])
    print('PASS 70 shared-identity conditional-null kernel cases')
def load(P,kind):
    a={}
    for path in sorted(P.glob(kind+'_*.json.gz')):
        with gzip.open(path,'rt') as f:x=json.load(f)
        assert not set(x)&set(a);a.update(x)
    return a
def check(P):
    q=json.loads((P/'receipt.json').read_text());r=load(P,'results');m=load(P,'moments')
    assert set(m)=={k for k,v in r.items() if v['status']=='fit'}
    assert len(m)==q['models']['fitted'] and len(r)==q['models']['attempted']
    assert q['records']==2633 and q['native_species']<=q['unambiguous_species']
    for z in q['paired_support'].values():
        assert z['new_both_not_old']<=z['new_both_binary_rows']<=z['rows']
    o=json.loads((P/'observed_receipt.json').read_text())
    assert o['new_claims']-o['old_claims']==o['new_exact_native_links']
    assert o['new_exact_native_links']<=o['recovered_located_native_records']
    assert o['old_islands']<=o['new_islands']
    for z in o['ogasawara']['native_island_summaries']:
        assert 0<=z['classified_visits']<=z['original_visits']
    l=json.loads((P/'local_receipt.json').read_text())
    assert l['fixed_rows']==5424
    for z in l['supports'].values():
        assert z['informative_rows']<=z['pair_rows']<=l['fixed_rows']
        assert z['informative_geographic_blocks']<=z['informative_regions']
    checks=0
    for key,z in m.items():
        a=r[key];A=np.array(z['xx']);u=np.array(z['xy']);assert np.allclose(A,A.T)
        L=np.linalg.cholesky(A);b=np.linalg.solve(L.T,np.linalg.solve(L,u));I=np.linalg.solve(A,np.eye(len(b)))
        v=[]
        for tag in ['block','genus','intersection']:
            x=np.array(z['meat'][tag]);g=z['clusters'][tag];assert np.allclose(x,x.T) and np.linalg.eigvalsh(x).min()>-1e-5
            v.append(I@x@I*g/(g-1)*(z['n']-1)/(z['n']-len(b)))
        V=[v[0],v[1],v[0]+v[1]-v[2]]
        names=z['columns'];contr={k:np.eye(len(b))[i] for i,k in enumerate(names)}
        for k in names:
            if ':' not in k:continue
            f,g=k.split(':')
            for tag,w in [('low',-1),('high',1)]:contr[f+'_slope_at_'+g+'_'+tag]=contr[f]+w*contr[k]
            if f in ['geo_jaccard','disjoint']:
                for tag,w in ([('overlap',0),('nonoverlap',1)] if f=='disjoint' else [('low',-1),('high',1),('overlap',z['geo_z0']),('nonoverlap',z['geo_z1'])]):
                    contr[g+'_slope_at_'+f+'_'+tag]=contr[g]+w*contr[k]
        assert set(contr)==set(a['coefficients'])
        df=min(z['clusters']['block'],z['clusters']['genus'])-1
        for k,c in contr.items():
            x=float(c@b);se=np.sqrt(max(0,*[c@v@c for v in V]));ci=t.ppf(.975,df)*se;p=2*t.sf(abs(x/se),df) if se>0 else 1.
            assert np.allclose([x,se,x-ci,x+ci,p],[a['coefficients'][k][x] for x in ['beta','se','lower','upper','p']],rtol=1e-6,atol=1e-7),(key,k)
            checks+=5
        assert z['n']==a['n'] and z['pairs']==a['unique_pairs'] and z['disjoint']==a['disjoint']
        assert z['within_pair_fixed_effects'] in [0,z['pairs']]
    for keys in q['decompositions']:
        a,b,c=[m[k] for k in keys];assert a['columns']==b['columns']==c['columns']
        assert a['n']==b['n']==c['n']
        assert np.allclose(a['xx'],b['xx']) and np.allclose(a['xx'],c['xx'])
        assert np.allclose(np.array(a['xy'])-np.array(b['xy']),c['xy'],atol=1e-7)
        for term in a['columns']:
            x,y,z=[r[k]['coefficients'][term]['beta'] for k in keys]
            assert np.isclose(x-y,z,atol=1e-8)
            checks+=1
    for fam,items in q['holm_families'].items():
        ordered=sorted([r[k]['coefficients'][t] for k,t in items],key=lambda c:c['p']);last=0
        for i,c in enumerate(ordered):
            last=max(last,min(1,(len(ordered)-i)*c['p']))
            assert np.isclose(last,c['holm'])
            checks+=1
    print(P.name,'Verified',len(m),'models,',len(q['decompositions']),'exact outcome decompositions and',checks,'numerical fields.')
if __name__=='__main__':
    check_kernel();check(ROOT/'results')
