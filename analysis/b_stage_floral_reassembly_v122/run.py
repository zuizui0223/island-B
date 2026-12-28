"""B v122: species-disjoint, region-held-out floral profile shift decomposition."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_dated_wood_origin_v120'))
from prepare import build,canon
def holm(p):
    p=np.asarray(p,float);order=np.argsort(p);out=np.empty_like(p)
    out[order]=np.minimum(1.,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    return out

AX=['flower_primary_color','floral_form','floral_symmetry']
MODELS={'mutualism':['poll','am'],'wood':['wood'],'full':['poll','am','wood'],'family':['family'],'family_full':['family','poll','am','wood'],'sea_full':['poll','am','wood','sea']}
def unique(df,key,val):
    z=df[[key,val]].dropna().drop_duplicates()
    return z[~z[key].duplicated(False)].set_index(key)[val]
def norm(x):
    return x.astype(str).map(canon)
def load_traits(a,d):
    q=d['q']; T=pd.DataFrame(index=q.index)
    # Pinned resolved species-direct ledger, reject conflicts and multistate.
    f=pd.read_csv(a.flower,low_memory=False,dtype=str)
    print('flower source columns',list(f.columns),flush=True)
    f=f[f.trait_name.isin(AX)].copy()
    if 'evidence_scope' in f:f=f[f.evidence_scope.str.lower().eq('species_direct')]
    if 'evidence_quality' in f:f=f[f.evidence_quality.str.lower().isin(['high','medium'])]
    f['sp']=norm(f.accepted_species);f['value']=f.normalized_value.str.strip().str.lower()
    f=f[f.value.notna()&~f.value.str.contains(r'\||;|multi|variable|unknown|unresolved|^other$|^na$|^none$',regex=True,na=True)]
    for k in AX:T[k]=unique(f[f.trait_name.eq(k)],'sp','value').reindex(T.index)
    w=pd.read_csv(a.wang,dtype=str,low_memory=False);w['sp']=norm(w.accepted_species)
    w['v']=w.raw_symmetry.map({'BiSymmetry':'zygomorphic','RadSymmetry':'actinomorphic'})
    T['wang']=unique(w,'sp','v').reindex(T.index)
    # Harmonize only explicitly known equivalent states.
    T[AX[2]]=T[AX[2]].replace({'radial':'actinomorphic','bilateral':'zygomorphic'})
    T['sym2']=T[AX[2]].where(T[AX[2]].isin(['actinomorphic','zygomorphic'])).combine_first(T.wang)
    T.loc[T[AX[2]].notna()&T.wang.notna()&T[AX[2]].ne(T.wang),'sym2']=np.nan
    P=Path(a.gift)
    p=pd.read_csv(P/'gift_poll_disp_traits.csv',low_memory=False)
    p['sp']=norm(p.work_species);p['v']=p['trait_value_3.6.1'].map({'biotic':1.,'abiotic':0.})
    T['poll_direct']=unique(p,'sp','v').reindex(T.index)
    x=pd.read_csv(P/'gift_poll_disp_traits_tax.csv',low_memory=False)
    x=x[x.trait_ID.astype(str).eq('3.6.1')&x.taxon_lvl.eq('family')].copy()
    x['v']=x.trait_value.map({'biotic':1.,'abiotic':0.})
    T['poll']=T.poll_direct.combine_first(q.family.map(unique(x,'taxon_name','v')))
    s=pd.read_csv(P/'Funroot_species_08092021.csv');s['sp']=norm(s.latin)
    g=pd.read_csv(P/'Funroot_genus_08092021.csv');mc={'AM':1.,'AMNM':1.,'AMEM':1.,'NM':0.}
    s['v']=s.myc.map(mc);g['v']=g.myc.map(mc)
    T['am_direct']=unique(s,'sp','v').reindex(T.index)
    T['am']=T.am_direct.combine_first(q.genus.map(unique(g,'genus','v')))
    T['wood']=d['wd'];T['family']=q.family;T['genus']=q.genus
    T['sea']=q['mode'].map(lambda x: float(x=='Hydrochory') if pd.notna(x) else np.nan)
    print('trait coverage',T.notna().sum().to_dict(),flush=True)
    return T
def dist(F,n):
    return np.bincount(F,minlength=n)/len(F)
def fit(train,cols,n,base=None):
    # Preset shrinkage: 20 pseudo-observations toward less complex training-only reference.
    glob=dist(train.f.to_numpy(),n)
    tab={}
    for key,z in train.groupby(cols,sort=False):
        key=key if isinstance(key,tuple) else (key,)
        prior=base(key) if base else glob
        tab[key]=(np.bincount(z.f,minlength=n)+20*prior)/(len(z)+20)
    return lambda key:tab.get(key,base(key) if base else glob)
def probabilities(z,cols,m,n):
    count=z.groupby(cols,sort=False).size()
    result=np.zeros(n)
    for key,c in count.items():
        key=key if isinstance(key,tuple) else (key,)
        result+=c*m(key)
    return result/count.sum()
def neighbor_score(p,M,rare,common,r):
    if not rare.any() or not common.any():return np.nan
    hit=1-np.clip(1-M[r]@p,0,1)**10
    return float(hit[rare].mean()-hit[common].mean())
def contrasts(P):
    return {'arrival':P['A']-P['C'],'endemic_raw':P['E']-P['A'],'continental':P['N']-P['W'],'endemic_adjusted':P['E']-P['A']-P['N']+P['W']}
def compare(y,p):
    return dict(gain=float(np.sum(y*y)-np.sum((y-p)**2)),baseline=float(np.sum(y*y)),model_error=float(np.sum((y-p)**2)),alignment=float(y@p),tv_obs=float(.5*np.abs(y).sum()),tv_pred=float(.5*np.abs(p).sum()))
def summary(R):
    out=[]
    for (panel,stage,model,metric),z in R.groupby(['panel','stage','model','metric']):
        z=z.dropna(subset=['value']);y=z.value.to_numpy();g=z.region.to_numpy();G=len(set(g));n=len(y)
        row=dict(panel=panel,stage=stage,model=model,metric=metric,units=n,regions=G,estimate=None,lo=None,hi=None,p=None,status='support_stop')
        if n>=15 and G>=6:
            b=y.mean();se=np.sqrt(sum((y[g==j]-b).sum()**2 for j in set(g))*G/(G-1))/n
            if se>0:
                h=t.ppf(.975,G-1)*se;row.update(estimate=float(b),lo=float(b-h),hi=float(b+h),p=float(2*t.sf(abs(b/se),G-1)),status='estimated')
        out.append(row)
    return pd.DataFrame(out)
def panel(T,d,axes,label,*,direct=False,sea=False,genus=False,mincov=0,biotic=False,out=None):
    S=T.copy()
    if direct:S['poll']=S.poll_direct;S['am']=S.am_direct
    cols=AX if axes=='triple' else [AX[0],'sym2'] if axes=='pair' else ['wang']
    req=cols+['poll','am','wood','family','genus']+(['sea'] if sea else [])
    eligible=pd.Series(True,index=S.index) if sea else d['K'].reindex(S.index).fillna(False)
    if biotic:eligible &= S.poll.eq(1)
    S=S[eligible].dropna(subset=req)
    if not len(S):return [],[],[]
    # Enumerate exclusively observed labels; no held-out frequency used to learn mapping.
    cats=sorted(set(map(tuple,S[cols].itertuples(index=False,name=None))))
    ix={x:i for i,x in enumerate(cats)}
    S['f']=[ix[x] for x in S[cols].itertuples(index=False,name=None)]
    n=len(cats);mat=np.array([[sum(x!=y for x,y in zip(a,b)) for b in cats] for a in cats])
    M={r:(mat<=r).astype(float) for r in [0,1]}
    groups={};cover=[]
    for u,z in d['s'].groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u]; ids={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp),'N':set(b.sp[~b.wide]),'W':set(b.sp[b.wide])}
        # Exclude focal island names from continental pools; avoids same-species baseline.
        for k in ['C','N','W']:ids[k]-=ids['A']|ids['E']
        roster={k:sorted(v&set(S.index)) for k,v in ids.items()}
        full={k:len(v&set(eligible.index[eligible])) for k,v in ids.items()}
        c={k:len(v) for k,v in roster.items()}
        if genus:
            # deterministic one species per genus per group; no outcome-based choice
            roster={k:S.loc[v].reset_index().sort_values('sp').drop_duplicates('genus').sp.tolist() for k,v in roster.items()}
        counts={k:len(v) for k,v in roster.items()}
        ok=all(counts[k]>=m and c[k]/max(full[k],1)>=mincov for k,m in dict(A=20,E=10,C=30,N=10,W=10).items())
        cover.append(dict(panel=label,unit=u,region=str(rg),pass_gate=ok,**{k+'_typed':c[k] for k in c},**{k+'_total':full[k] for k in full}))
        if ok:groups[u]=(str(rg),roster)
    rows=[];folds=[]
    continent=set(d['c'].sp)&set(S.index)
    mods={k:v for k,v in MODELS.items() if sea or k!='sea_full'}
    for rg in sorted({v[0] for v in groups.values()}):
        test={u:rs for u,(r,rs) in groups.items() if r==rg}
        # Purge every test-group species from continental training, incl. donor species.
        purge=set().union(*(set(v) for rs in test.values() for v in rs.values()))
        train=S.loc[sorted(continent-purge)]
        folds.append(dict(panel=label,region=rg,training=len(train),test_units=len(test),purged=len(continent&purge)))
        if len(train)<200 or train.genus.nunique()<30:continue
        learned={}
        for mod,vs in mods.items():
            base=None
            if mod=='family_full':
                fam=learned['family'];full=learned['full']
                base=lambda key:(fam((key[0],))+full(key[1:]))/2
            learned[mod]=fit(train,vs,n,base)
        freq=train.groupby('f').genus.nunique().reindex(range(n),fill_value=0).to_numpy()
        rare=(freq>0)&(freq<=2);common=freq>=26
        for u,rs in test.items():
            obs={k:dist(S.loc[v,'f'].to_numpy(),n) for k,v in rs.items()}
            pred={m:{k:probabilities(S.loc[v],vs,learned[m],n) for k,v in rs.items()} for m,vs in mods.items()}
            O=contrasts(obs);P={m:contrasts(p) for m,p in pred.items()}
            def emit(stage,mod,metric,val):rows.append(dict(panel=label,unit=u,region=rg,stage=stage,model=mod,metric=metric,value=val))
            for st,y in O.items():
                gain={}
                for mod,z in P.items():
                    vals=compare(y,z[st]);gain[mod]=vals['gain']
                    for met,value in vals.items():emit(st,mod,met,value)
                emit(st,'full_vs_family','gain',gain['family_full']-gain['family'])
                if sea:emit(st,'sea_increment','gain',gain['sea_full']-gain['full'])
                emit(st,'mutualism_vs_wood','gain',gain['mutualism']-gain['wood'])
                for rad in [0,1]:
                    yy=contrasts({k:neighbor_score(p,M,rare,common,rad) for k,p in obs.items()})[st]
                    for mod,p in pred.items():
                        zz=contrasts({k:neighbor_score(v,M,rare,common,rad) for k,v in p.items()})[st]
                        emit(st,mod,'neighbor_gain_r'+str(rad),yy*yy-(yy-zz)**2)
                        emit(st,mod,'neighbor_observed_r'+str(rad),yy)
            # Positive if mutualism better at arrival AND wood relatively better at endemism.
            def g(st,m):return compare(O[st],P[m][st])['gain']
            emit('stage_interaction','mutualism_arrival_wood_endemic','gain',g('arrival','mutualism')-g('arrival','wood')-g('endemic_adjusted','mutualism')+g('endemic_adjusted','wood'))
    print(label,'eligible units',len(groups),'folds',len(folds),'scored units',len(set(r['unit'] for r in rows)),flush=True)
    return rows,cover,folds
def main():
    pa=argparse.ArgumentParser()
    for s in ('pre','wgs','geo','isl','gift','flower','wang','out'):pa.add_argument('--'+s,required=True)
    a=pa.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);(out/'ROSTER.json').write_text(json.dumps(d['audit'],indent=2));T=load_traits(a,d)
    R=[];C=[];F=[]
    for axes,label,kw in [('triple','triple_primary',{}),('pair','pair_sensitivity',{}),('sym','wang_symmetry',{}),('triple','triple_direct_partners',dict(direct=True)),('triple','triple_sea_all_habitats',dict(sea=True)),('triple','triple_genus_equal',dict(genus=True)),('triple','triple_coverage10',dict(mincov=.1)),('triple','triple_animal_pollinated',dict(biotic=True))]:
        r,c,f=panel(T,d,axes,label,**kw);R+=r;C+=c;F+=f
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False);pd.DataFrame(F).to_csv(out/'FOLDS.csv',index=False)
    cols=['panel','unit','region','stage','model','metric','value'];df=pd.DataFrame(R,columns=cols)
    res=summary(df)
    if res.empty:
        (out/'DECISION.json').write_text(json.dumps({'status':'no_scored_panels'}));return
    res['holm_primary']=np.nan
    mask=res.panel.eq('triple_primary')&res.metric.eq('gain')&((res.model.eq('full')&res.stage.isin(['arrival','endemic_adjusted']))|res.stage.eq('stage_interaction')|(res.model.eq('full_vs_family')&res.stage.isin(['arrival','endemic_adjusted'])))
    i=res.index[mask&res.p.notna()]
    if len(i)==5:res.loc[i,'holm_primary']=holm(res.loc[i,'p'])
    res.to_csv(out/'RESULTS.csv',index=False)
    z=res.loc[mask,['stage','model','units','regions','estimate','lo','hi','holm_primary','status']]
    print(z.to_string(index=False),flush=True)
    (out/'DECISION.json').write_text(json.dumps({'primary_estimable':len(i)==5,'tests':json.loads(z.to_json(orient='records')),'interpretation':'Held-region, disjoint-species conditional compositional prediction; observed stage composition of filters is supplied, no demographic causation. Neighborhoods categorical, not demonstrated equivalent functional niches.'},indent=2))
def selftest():
    x=pd.DataFrame({'f':[0,0,1,1],'wood':[0,0,1,1]})
    m=fit(x,['wood'],2);assert probabilities(x,['wood'],m,2).sum()==1
    a={'C':np.array([.5,.5]),'A':np.array([.6,.4]),'E':np.array([.8,.2]),'N':np.array([.6,.4]),'W':np.array([.5,.5])}
    y=contrasts(a);assert np.allclose(y['endemic_adjusted'],[.1,-.1])
    assert compare(y['arrival'],y['arrival'])['gain']>0
    assert compare(y['arrival'],-y['arrival'])['gain']<0
    print('v122 synthetic decomposition, probability and scoring PASS')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
