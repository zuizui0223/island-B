"""Species-coded floral symmetry, frozen strict endemic congener carrier.
Symmetry only; source includes taxonomic assignments, not uniformly direct
individual measurements. No phylogenetic sister claim."""
import pathlib,sys,gzip,json
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v191'))
from paired_excess import model
P=pathlib.Path('private_inputs');O=P/'v199_owner'
K=['island_id','genus','block'];I=['island_id','genus','sa','sb']
def coverage(q):
    return dict(pairs=len(q),units=len(q[K].drop_duplicates()),island_pairs=q.island_id.nunique(),genera=q.genus.nunique(),blocks=q.block.nunique())
def main():
    w=pd.read_csv(P/'v199_symmetry/dataset.csv.gz',low_memory=False)
    w=w[w.Symmtry.isin(['RadSymmetry','BiSymmetry'])&w.Species_E2.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',na=False)&~w.Note1.fillna('').str.contains(r'\*',regex=True)].copy()
    w=w[['Species_E2','Genus_E','Family_E','Symmtry']].drop_duplicates();w=w[~w.Species_E2.duplicated(keep=False)]
    # Mixed-genus sensitivity isolates groups with both published states.
    mixed=set(w.groupby('Genus_E').Symmtry.nunique().loc[lambda s:s>1].index)
    s=w.set_index('Species_E2');a=pd.read_csv(P/'v198_owner/pairs.csv.gz',low_memory=False);d=pd.read_csv(O/'pairs.csv.gz',low_memory=False)
    fixed=a.loc[a.strict,I].drop_duplicates();assert len(fixed)==19585
    fixed=d[d.strict].merge(fixed,on=I,validate='one_to_one')
    receipt={'source_rows':279877,'unambiguous_species':len(w),'mixed_genera':len(mixed),'frozen_pairs':19585,'retained_fixed':len(fixed),'new_strict_pairs':int(d.strict.sum())}
    out={};mom={};support={}
    for tag,q in [('fixed',fixed),('all',d[d.strict]),('observed',d[~d.conspecific&d.rare2.notna()])]:
        q=q.copy();q['a']=q.sa.map(s.Symmtry);q['b']=q.sb.map(s.Symmtry);q=q.dropna(subset=['a','b']).copy()
        q['symdiff']=q.a.ne(q.b).astype(int)
        q['mixed']=q.sa.map(s.Genus_E).isin(mixed)&q.sb.map(s.Genus_E).isin(mixed)
        q['noncomplex']=~q.sa.map(s.Family_E).isin(['Asteraceae','Poaceae','Apiaceae','Brassicaceae'])&~q.sb.map(s.Family_E).isin(['Asteraceae','Poaceae','Apiaceae','Brassicaceae'])
        for sub,z in [('all',q),('mixed_genus',q[q.mixed]),('noncomplex',q[q.noncomplex]),('mixed_noncomplex',q[q.mixed&q.noncomplex])]:
            k=tag+'/'+sub;support[k]=dict(coverage(z),different=int(z.symdiff.sum()),different_genera=z[z.symdiff.eq(1)].genus.nunique(),raw_pair_mean=float(z.symdiff.mean()) if len(z) else None,rare2=int(z.rare2.notna().sum()),rare3=int(z.rare3.notna().sum()))
            base=['fd','pool_turnover','log_distance','pool_log_visitors']
            geo=['area','outer_gap','nearest_island','fragment','climate_heterogeneity']
            z=z.copy()
            for c in ['local_backup','autofertility']:
                u=z.groupby(K)[['fd',c]].mean().dropna().reset_index()
                if not len(u):z['fd_'+c]=np.nan;continue
                wt=1/u.groupby('island_id').island_id.transform('size')
                def norm(t):
                    mu=np.average(u[t],weights=wt);sd=np.sqrt(np.average((u[t]-mu)**2,weights=wt));return (z[t]-mu)/sd if sd>1e-9 else np.nan
                z['fd_'+c]=norm('fd')*norm(c)
            terms=base+['local_backup','fd_local_backup','autofertility','fd_autofertility']
            def fit(label,x,y,tt):
                x=x.dropna(subset=[y]+tt).groupby(K)[[y]+tt].mean().reset_index()
                r,m=model(x,y,tt,['mean','fd','fd_local_backup','fd_autofertility','symdiff'])
                out[k+'/'+label]=r
                if m is not None:mom[k+'/'+label]=m
            if z.symdiff.nunique()==2:
                for spec,tt in [('fd',['fd']),('adjusted',base),('geography',base+geo),('channels',terms),('channels_geo',terms+geo)]:
                    fit(spec,z,'symdiff',tt)
                # Within-genus contrast, only genera represented by multiple island pairs.
                x=z.groupby(K)[['symdiff']+base].mean().reset_index();x=x[x.groupby('genus').island_id.transform('size').gt(1)].copy()
                for c in ['symdiff']+base:x[c]=x[c]-x.groupby('genus')[c].transform('mean')
                fit('genus_centered',x,'symdiff',base)
            for m in [2,3]:
                x=z.dropna(subset=['rare'+str(m)]).copy();x['excess']=x['rare'+str(m)]-x['poolrare'+str(m)]
                if x.symdiff.nunique()==2:
                    fit('niche'+str(m),x,'excess',base+['symdiff','log_degree'])
    # Independent source concordance on binary comparable traits.
    b=pd.read_csv(P/'v198_owner/bsdb_native.csv.gz');b=b.rename(columns={b.columns[0]:'species'})
    b['wang']=b.species.map(s.Symmtry);b['bs']=b.symmetry.map({'radial':'RadSymmetry','bilateral':'BiSymmetry','slightly zygomorphic':'BiSymmetry'})
    b=b.dropna(subset=['wang','bs']);receipt['bsdb_wang_overlap']=len(b);receipt['bsdb_wang_agree']=int(b.wang.eq(b.bs).sum())
    res=dict(receipt=receipt,support=support,results=out,moments=mom)
    (O/'symmetry.json.gz').write_bytes(gzip.compress(json.dumps(res,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print(receipt,support,'fits',len(mom),flush=True)
if __name__=='__main__':main()
