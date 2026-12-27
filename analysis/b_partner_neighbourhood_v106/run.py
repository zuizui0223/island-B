"""argv as v105 run.py (nat, pickle, diaz, wang, traits, wcvp, geojson, tree, out) plus v59 script and a label."""
import sys,re
from pathlib import Path
A_=Path(__file__).resolve().parents[1];s59,lab=sys.argv[10],sys.argv[11];sys.argv=sys.argv[:10]
src=(A_/'b_partner_neighbourhood_v105/run.py').read_text().split("below(A,J,'P1 BELOW: shared rhizobia',al_)")[0].replace("H=Path(__file__).parent","H=A_/'b_partner_neighbourhood_v105'");exec(src)
N_=pyreadr.read_r(R+'wcvp_names.rda');N_=N_[list(N_)[0]];N_=N_[N_.family.eq('Fabaceae')&N_.taxon_rank.eq('Species')&N_.taxon_status.eq('Accepted')]
cl=pd.crosstab(N_.genus,N_.climate_description.replace('',np.nan));cl=cl.div(cl.sum(axis=1),axis=0);lf=N_.lifeform_description.fillna('').str.lower()
G=pd.DataFrame({'tree':lf.str.contains('tree|phanerophyte'),'shrub':lf.str.contains('shrub|nanophan'),'climb':lf.str.contains('climb|liana'),'annual':lf.str.contains('annual'),'per':lf.str.contains('perennial|herb')})[lf.ne('')].astype(float).groupby(N_.genus).mean()
DR=set(re.search(r'DRIFT=set\("([^"]+)"',open(s59).read()).group(1).split());eu=lambda T_,g:np.sqrt(((T_.reindex(g).fillna(T_.mean()).to_numpy()[:,None]-T_.reindex(g).fillna(T_.mean()).to_numpy()[None])**2).sum(2))
print(lab,'islands',len(m),'far',int(far.sum()),'below genera',len(A),'with climate profile',cl.index.isin(A).sum(),'drift',sorted(set(A)&DR))
def go(gs,l,mask,habitat=True,main='share'):
    sea=base.sea.reindex(gs).fillna(base.sea.reindex(gs).mean()).to_numpy();P=np.array([[pdm(tip[a],tip[b]) if a in tip and b in tip and a!=b else np.nan for b in gs] for a in gs]);ms=np.isnan(P)*1.;P=np.where(np.isnan(P),np.nanmean(P),P);d=np.array([g in DR for g in gs])*1.
    C=[dm(gs,gs,k) for k in('seed','height','woody')]+[abs(np.subtract.outer(sea,sea)),P,ms];hb=[eu(cl,gs),eu(G,gs),abs(np.subtract.outer(d,d)),np.outer(d,d)]
    if habitat:C=C+hb
    S=np.array([[len(rz[a]&rz[b])/len(rz[a]|rz[b]) for b in gs] for a in gs]) if main=='share' else None
    if main=='seed':S,C=-C[0],C[1:]
    if main=='climate':S,C=-hb[0],C[:6]+hb[1:]
    if main=='share':
        x=S[np.tril_indices(len(gs),-1)];print('   similarity of rhizobia against habitat distances',[round(np.corrcoef(x,q[np.tril_indices(len(gs),-1)])[0,1],2) for q in hb]) if l.startswith('DEC') else None
    test(l,gs,gs,S,C,mask,True)
go(A,'as v105, no habitat',al_,False);go(A,'DECISION: habitat held',al_)
[go(A,l_,k_) if k_.sum()>=50 else print(l_,'too few islands',int(k_.sum())) for l_,k_ in(('<=300 km',~far),('>300 km',far))];go(leg,'CHECK seed mass',al_,True,'seed');go(leg,'CHECK climate class',al_,True,'climate')
E0=E.copy();L1=m.L1.astype(str).to_numpy()
for g in np.unique(L1):
    k=L1==g;E[k]-=np.nanmean(E[k],axis=0,keepdims=True)
go(A,'habitat held, within region',al_)
Z=pd.DataFrame(RES,columns='test rows cols pairs slope_per_SD P mean_association'.split());Z.insert(0,'data',lab);Z.to_csv(out,index=False);pd.set_option('display.width',200);print('V106');print(Z.to_string(index=False))
