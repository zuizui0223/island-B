import sys,numpy as np,pandas as pd,statsmodels.api as sm
gl,dist,wang,tr,pk,out=sys.argv[1:]
d=pd.read_csv(gl,encoding='latin-1',low_memory=False);k=pd.read_csv(dist);rd=lambda a,b:a.round(4).astype(str)+'|'+b.round(4).astype(str)
k['s']=rd(k.latitude,k.longitude);d['s']=rd(d.Latitude,d.Longitude);d['km']=d.s.map(k.drop_duplicates('s').set_index('s').spherical_distance_km);print('distance matched',d.km.notna().mean().round(3))
d['sp']=d.Species_accepted_names.str.replace('_',' ').str.split().str[:2].str.join(' ');d['g']=d.sp.str.split().str[0];d['e']=pd.to_numeric(d.PL_Effect_Size,errors='coerce');d=d.dropna(subset=['e','km'])
d['NZ']=d.Latitude.between(-48,-34)&d.Longitude.between(166,179)
c=d.groupby(['unique_study_number','sp','g','Family','s','km','NZ','PL_Effect_Size_Type1','PL_Effect_Size_Type2'],as_index=False).e.mean();c['isl']=(c.km>0)*1.
w=pd.read_csv(wang,low_memory=False).drop_duplicates('accepted_species');w['g']=w.accepted_species.str.split().str[0];b=w.assign(b=w.raw_symmetry.map({'BiSymmetry':1.,'RadSymmetry':0.})).dropna(subset=['b']).groupby('g').b.mean();c['bil']=c.g.map(b.where((b>=.9)|(b<=.1)).round())
t=pd.read_csv(tr,low_memory=False);t=t[t.trait_name.eq('autonomous_selfing_capacity')];print('selfing states',t.normalized_value.value_counts().to_dict());A={'autonomous':1.,'delayed':1.,'absent':0.};t['a']=t.normalized_value.map(A);t=t.dropna(subset=['a']);auto=t.groupby('accepted_species').a.mean();auto=auto[auto.isin([0,1])];c['auto']=c.sp.map(auto)
R=[]
def go(lab,q,u='g',mod=None,mn=20):
    if mod:q=q.dropna(subset=[mod])
    n=q.groupby(u).isl.agg(['min','max']);q=q[q[u].isin(n.index[(n['min']==0)&(n['max']==1)])].copy();ng=q[u].nunique()
    if ng<mn or (mod and q.drop_duplicates(u)[mod].value_counts().min()<8):R.append([lab,ng,len(q),q.unique_study_number.nunique()]+[np.nan]*5+['support fails '+(str(q.drop_duplicates(u)[mod].value_counts().to_dict()) if mod else '')]);return
    X=pd.concat([q[['isl']]]+([(q.isl*(q[mod]-0)).rename('x')] if mod else [])+[pd.get_dummies(q[z],drop_first=True,dtype=float) for z in(u,'PL_Effect_Size_Type1','PL_Effect_Size_Type2')],axis=1);X=sm.add_constant(X)
    wt=1/q.groupby('unique_study_number').e.transform('size');f=sm.WLS(q.e,X,weights=wt).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q.unique_study_number)[0]});v='x' if mod else 'isl';lo,hi=f.conf_int().loc[v];R.append([lab,ng,len(q),q.unique_study_number.nunique(),f.params[v],lo,hi,np.average(q.e[q.isl>0],weights=wt[q.isl>0]),np.average(q.e[q.isl==0],weights=wt[q.isl==0]),''])
go('P1 island minus mainland, same genus',c);go('P2 x bilateral',c,mod='bil')
for z,n in((1,'bilateral genera only'),(0,'radial genera only')):go(n,c[c.bil.eq(z)],mn=10)
go('supplemental pollen only',c[c.PL_Effect_Size_Type2.eq('Sup')]);go('islands >200 km',c[(c.km==0)|(c.km>200)],mn=15);go('without New Zealand',c[~c.NZ]);go('same species',c,u='sp',mn=10)
x=c.dropna(subset=['auto'])
for z,n in((0,'species without autonomous selfing'),(1,'species with autonomous selfing')):go(n,x[x.auto.eq(z)],mn=10)
o=pd.DataFrame(R,columns='test units cells studies estimate lower upper island_mean mainland_mean note'.split());o.round(4).to_csv(out,index=False);pd.set_option('display.width',220);print(o.round(3).to_string(index=False))
L=c[c.Family.astype(str).str.contains('Fabac|Legum')];print('legumes: mainland mean',L[L.isl.eq(0)].e.mean().round(3),'median',L[L.isl.eq(0)].e.median().round(3),'species',L[L.isl.eq(0)].sp.nunique());print(L[L.isl.gt(0)].groupby(['sp','NZ']).agg(km=('km','median'),cells=('e','size'),effect=('e','mean')).assign(natural_pct_of_hand=lambda q:100*np.exp(-q.effect)).round(2).to_string());print(L[L.sp.isin(L[L.isl.gt(0)].sp)&L.isl.eq(0)].groupby('sp').e.agg(['size','mean']).round(2).to_string())
Q=pd.read_pickle(pk);T=Q['T'];ga=auto.groupby(auto.index.str.split().str[0]).max();tt=Q['nat'][Q['nat'].island_id.isin(Q['m'].index[Q['m'].analysis_regime.eq('tropical')])].g.value_counts();z=T[T.index.isin(tt.index[tt>=5])&T[['hydro','seed','height','woody','bil','nod']].notna().all(axis=1)];print('legume genera of 88 with selfing data',ga.reindex(z.index).value_counts().to_dict())
