import sys,re,numpy as np,pandas as pd,pyreadr,dendropy
from pathlib import Path
nat,pk,diaz,wang,tr,wc,geoj,tree,out=sys.argv[1:];H=Path(__file__).parent;rng=np.random.default_rng(105);PC=[f'climate_pc{i}' for i in range(1,5)]
Q=pd.read_pickle(pk);m=Q['m'];m=m[m.analysis_regime.eq('tropical')];o=pd.read_pickle(nat);o=o[o.origin_status.eq('native')&o.acc.notna()&o.island_id.isin(m.index)].copy();o['g']=o.acc.str.split().str[0];o=o[['island_id','g','wfam']].drop_duplicates(['island_id','g'])
gn=o.g.value_counts();keep=gn.index[gn>=10];fam=o.drop_duplicates('g').set_index('g').wfam
# pools, all families
import json
l2={u['LEVEL3_COD']:str(u['LEVEL2_COD']) for u in [{a.upper():b for a,b in f['properties'].items()} for f in json.load(open(geoj))['features']]}
R=wc.rstrip('/')+'/data/';nm=pyreadr.read_r(R+'wcvp_names.rda');nm=nm[list(nm)[0]];dd=pyreadr.read_r(R+'wcvp_distributions.rda');dd=dd[list(dd)[0]];nm=nm[nm.taxon_rank.eq('Species')&nm.taxon_status.eq('Accepted')][['plant_name_id','genus']].dropna()
for c in['introduced','extinct','location_doubtful']:dd=dd[dd[c].astype(float).eq(0)]
nm['plant_name_id']=nm.plant_name_id.astype(float);dd=dd.assign(plant_name_id=dd.plant_name_id.astype(float)).merge(nm,on='plant_name_id').dropna(subset=['area_code_l3']);PG=dd.assign(l2=dd.area_code_l3.map(l2)).groupby('l2').genus.agg(set).to_dict()
pool={k:set().union(*(PG.get(z,set()) for z in k.split('|'))) for k in m.P3.unique()}
# traits
D=pd.read_excel(diaz);k='Species name standardized against TPL';D=D.drop_duplicates(k).set_index(k);gx=lambda s:s.groupby(s.index.str.split().str[0].values).mean();lg=lambda c:np.log10(pd.to_numeric(D[c],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna()
T=pd.DataFrame({'seed':gx(lg('Diaspore mass (mg)')),'height':gx(lg('Plant height (m)')),'woody':gx(D.Woodiness.map({'woody':1.,'non-woody':0.}).dropna())})
w=pd.read_csv(wang,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species').raw_symmetry.map({'BiSymmetry':1.,'RadSymmetry':0.}).dropna();b=gx(w);T=T.join(b[(b>=.9)|(b<=.1)].round().rename('sym'),how='outer')
t=pd.read_csv(tr,low_memory=False);t=t[t.trait_name.eq('flower_primary_color')&~t.normalized_value.astype(str).str.contains(r'\||multi')].drop_duplicates('accepted_species');cg=t.groupby(t.accepted_species.str.split().str[0]).normalized_value.agg(lambda x:x.value_counts().index[0] if x.value_counts(normalize=True).iloc[0]>=.6 else None).dropna();T=T.join(cg.rename('col'),how='outer');T['sea']=Q['T'].hydro.reindex(T.index)
WF=set('Poaceae Cyperaceae Juncaceae Typhaceae Restionaceae Fagaceae Betulaceae Juglandaceae Casuarinaceae Myricaceae Urticaceae Moraceae Cannabaceae Ulmaceae Amaranthaceae Pandanaceae Potamogetonaceae Ruppiaceae Zosteraceae Haloragaceae Euphorbiaceae Plantaginaceae Polygonaceae Hydrocharitaceae Cymodoceaceae Salicaceae Eriocaulaceae'.split())
base=T.loc[T.index.isin(keep)&T[['seed','height','woody']].notna().all(axis=1)];leg=[g for g in base.index if fam.get(g)=='Fabaceae'];oth=[g for g in base.index if fam.get(g) not in WF|{'Fabaceae'} and pd.notna(base.sym[g]) and pd.notna(base.col[g])]
rz=pd.read_csv(H/'rhizobia_by_genus.csv').set_index('genus').rhizobia.str.split('|').map(set);NOD=Q['T'].nod;A=[g for g in leg if g in rz.index and NOD.get(g)==1];Lf=[g for g in leg if pd.notna(base.sym[g]) and pd.notna(base.col[g])];print('below: genera',len(A),'above: legumes',len(Lf),'others',len(oth))
# residuals
z=lambda s:(s-s.mean())/s.std();I=pd.concat([z(m.x),z(m.x)**2,z(m.la),z(m.ln)]+[z(m[c]) for c in PC],axis=1).to_numpy();I=np.column_stack([np.ones(len(m)),I]);pr=set(zip(o.island_id,o.g));ids=list(m.index);al=sorted(set(leg)|set(oth));E=np.full((len(ids),len(al)),np.nan)
for j,g in enumerate(al):
    ok=np.array([g in pool[k] for k in m.P3]);y=np.array([(i,g) in pr for i in ids])*1.
    if ok.sum()<50 or y[ok].sum()<8:continue
    X,Y=I[ok],y[ok];bb=np.zeros(X.shape[1]);L=np.r_[1e-4,np.full(X.shape[1]-1,.5)]
    for _ in range(50):
        p=1/(1+np.exp(-np.clip(X@bb,-25,25)));s=np.linalg.solve((X*(p*(1-p))[:,None]).T@X+np.diag(L),X.T@(Y-p)-L*bb);bb+=s
        if abs(s).max()<1e-7:break
    p=np.clip(1/(1+np.exp(-X@bb)),.005,.995);E[ok,j]=np.clip((Y-p)/np.sqrt(p*(1-p)),-6,6)
E-=np.nanmean(E,axis=1,keepdims=True);ix={g:j for j,g in enumerate(al)};km=m.distance_to_continent_km.to_numpy()
def assoc(r,c,mask):
    P,S=E[mask][:,[ix[g] for g in r]],E[mask][:,[ix[g] for g in c]];a,b_=~np.isnan(P),~np.isnan(S);P0,S0=np.nan_to_num(P),np.nan_to_num(S);n=a.T.astype(float)@b_;v=(P0.T@S0)/np.sqrt(((P0**2).T@b_)*(a.T.astype(float)@(S0**2))+1e-12);v=np.arctanh(np.clip(v,-.98,.98));v[n<50]=np.nan;return v
# tree
tt=dendropy.Tree.get(path=tree,schema='newick',preserve_underscores=True);tip={}
for l in tt.leaf_node_iter():
    p=re.split('_',l.taxon.label);k_=[i for i,x in enumerate(p) if re.fullmatch('[A-Z][a-z]+',x)]
    if k_:tip.setdefault(p[k_[0]],l.taxon)
pdm=tt.phylogenetic_distance_matrix();RES=[]
def resid(Y,Xs,ok,symm):
    # genus effects plus covariates by least squares on observed cells
    r,c=np.nonzero(ok);n1,n2=ok.shape;F=np.zeros((len(r),n1 if symm else n1+n2));F[np.arange(len(r)),r]=1
    if symm:F[np.arange(len(r)),c]+=1
    else:F[np.arange(len(r)),n1+c]=1
    F=np.column_stack([F]+[x[r,c] for x in Xs]);q,_=np.linalg.qr(np.column_stack([np.ones(len(r)),F]));q2=q
    U,s,_=np.linalg.svd(np.column_stack([np.ones(len(r)),F]),full_matrices=False);U=U[:,s>s[0]*1e-9];y=Y[r,c];return y-U@(U.T@y),r,c,U
def test(lab,rows,cols,S,covs,mask,symm,B=1999):
    Y=assoc(rows,cols,mask);ok=~np.isnan(Y)
    if symm:ok&=np.tril(np.ones_like(ok),-1)>0
    ey,r,c,U=resid(Y,covs,ok,symm);x=S[r,c];sx=x.std();ex=x-U@(U.T@x);bt=(ex@ey)/(ex@ex);M=np.zeros(ok.shape);M[r,c]=ex
    if symm:M=M+M.T
    cnt=0;T0=abs(bt)*np.sqrt(ex@ex)
    for _ in range(B):
        if symm:p=rng.permutation(len(rows));xp=M[np.ix_(p,p)][r,c]
        else:xp=M[np.ix_(rng.permutation(len(rows)),rng.permutation(len(cols)))][r,c]
        xp=xp-U@(U.T@xp);cnt+=abs(xp@ey)/np.sqrt(xp@xp+1e-12)>=T0
    RES.append([lab,len(rows),len(cols),len(r),round(bt*sx,4),(cnt+1)/(B+1),Y[ok].mean().round(4)])
dm=lambda r,c,k:np.abs(np.subtract.outer(base.loc[r,k].to_numpy(float),base.loc[c,k].to_numpy(float)))
al_=np.ones(len(ids),bool);far=km>300
def below(gs,S,lab,mask,main='share'):
    sea=base.sea.reindex(gs).fillna(base.sea.reindex(gs).mean()).to_numpy();P=np.array([[pdm(tip[a],tip[b]) if a in tip and b in tip and a!=b else np.nan for b in gs] for a in gs]);miss=np.isnan(P)*1.;P=np.where(np.isnan(P),np.nanmean(P),P);C=[dm(gs,gs,k) for k in('seed','height','woody')]+[abs(np.subtract.outer(sea,sea)),P,miss]
    if main=='seed':test(lab,gs,gs,-C[0],C[1:],mask,True)
    elif main=='sea':test(lab,gs,gs,-C[3],C[:3]+C[4:],mask,True)
    elif main=='phylo':test(lab,gs,gs,-P,C[:4]+[miss],mask,True)
    else:test(lab,gs,gs,S,C,mask,True)
J=np.array([[len(rz[a]&rz[b])/len(rz[a]|rz[b]) for b in A] for a in A]);NB=np.array([[float(len((rz[a]&rz[b])-{'Bradyrhizobium'})>0) for b in A] for a in A])

# POST HOC: remove regional differences, then look at influence
E0=E.copy();L1=m.L1.astype(str).to_numpy();print('level-1 regions',pd.Series(L1).value_counts().to_dict())
def within(lab):
    X=E0.copy()
    for g in np.unique(lab):
        k=lab==g;X[k]-=np.nanmean(X[k],axis=0,keepdims=True) if k.sum()>1 else X[k]
    return X
Sf=np.array([[float(base.sym[a]==base.sym[b])+float(base.col[a]==base.col[b]) for b in oth] for a in Lf]);Co=[dm(Lf,oth,k) for k in('seed','height','woody')]
L2=m.P1.astype(str).to_numpy()
for nm_,lab in(('within level-1 region',L1),('within nearest mainland region',L2)):
    E=within(lab)
    below(A,J,'P1 '+nm_,al_);below(A,J,'P1 far, '+nm_,far);below(A,J,'P1 near, '+nm_,~far);test('P2 '+nm_,Lf,oth,Sf,Co,al_,False);test('P2 far, '+nm_,Lf,oth,Sf,Co,far,False);below(leg,None,'CHECK seed far, '+nm_,far,'seed');below(leg,None,'sea far, '+nm_,far,'sea')
E=E0
# genera with few studies look specialised: hold the number of recorded rhizobial genera equal through >=2 partners
A2=[g for g in A if len(rz[g])>=2];below(A2,np.array([[len(rz[a]&rz[b])/len(rz[a]|rz[b]) for b in A2] for a in A2]),'P1 hosts with >=2 partners',al_)
def one(gs):
    J_=np.array([[len(rz[a]&rz[b])/len(rz[a]|rz[b]) for b in gs] for a in gs]);n=len(RES);below(gs,J_,'x',al_);return RES.pop()[4:6]
lo={}
_t=test
def test(lab,rows,cols,S,covs,mask,symm,B=199):return _t(lab,rows,cols,S,covs,mask,symm,B)
for g in A:lo[g]=one([x for x in A if x!=g])
v=sorted((a[0],a[1],g) for g,a in lo.items());print('leave one genus out, slope range',v[:3],v[-2:])
Z=pd.DataFrame(RES,columns='test rows cols pairs slope_per_SD P mean_association'.split());Z.to_csv(out,index=False);pd.set_option('display.width',200);print(Z.to_string(index=False))
