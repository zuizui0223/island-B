import sys,numpy as np,pandas as pd
from scipy.stats import t as td
from statsmodels.stats.multitest import multipletests
isl,oc,pre,G,wang,out=sys.argv[1:]
o=pd.read_pickle(oc);o=o[~o.cont];s=pd.read_csv(isl,low_memory=False);A=pd.read_pickle(pre+'_arch.pkl');d=pd.read_pickle(pre+'_wd.pkl')
J={**{k:'NZ' for k in('NZN','NZS','CTM','ATP','KER')},**{k:'MASC' for k in('MAU','REU','ROD')},**{k:'OGASA' for k in('OGA','KZN','MCS')}};d['k']=d.area_code_l3.replace(J);nu=d.groupby('taxon_name').k.nunique();home=d.groupby('taxon_name').k.first()
s=s[(s.questionable!=1)&(s.quest_native!=1)].merge(o[['entity_ID','l3']],on='entity_ID');s['u']=s.l3.replace(J);s=s[s.work_species.isin(nu.index)].drop_duplicates(['u','work_species']);s['end']=(s.work_species.map(nu)==1)&(s.work_species.map(home)==s.u);fam=d.drop_duplicates('taxon_name').set_index('taxon_name').family
SP=fam.index;gen=pd.Series(SP.str.split().str[0],index=SP);T=pd.DataFrame(index=SP)
p=pd.read_csv(G+'gift_poll_disp_traits.csv',low_memory=False).drop_duplicates('work_species').set_index('work_species')['trait_value_3.6.1'];q=pd.read_csv(G+'gift_poll_disp_traits_tax.csv');q=q[q.trait_ID.astype(str).eq('3.6.1')&q.taxon_lvl.eq('family')].drop_duplicates('taxon_name').set_index('taxon_name').trait_value;T['poll']=pd.Series(SP,index=SP).map(p).fillna(fam.map(q)).map({'biotic':1.,'abiotic':0.})
ms=pd.read_csv(G+'Funroot_species_08092021.csv');ms=ms.assign(l=ms.latin.str.replace('_',' ')).drop_duplicates('l').set_index('l').myc;mg=pd.read_csv(G+'Funroot_genus_08092021.csv').drop_duplicates('genus').set_index('genus').myc;T['am']=pd.Series(SP,index=SP).map(ms).fillna(gen.map(mg)).map({'AM':1.,'AMNM':1.,'AMEM':1.,'NM':0.})
w=pd.read_csv(G+'Werner_NFix.csv',encoding='latin-1');w['y']=w.data_fixing.eq('Yes')*1.;w['g']=w.species.str.split().str[0];wg=w.groupby('g').y.mean();fx=set(w[w.y>0].family)|{'Fabaceae'};T['nfix']=pd.Series(SP,index=SP).map(w.drop_duplicates('species').set_index('species').y).fillna(gen.map(wg.where((wg<=.1)|(wg>=.9)).round()));T['nfix']=T.nfix.fillna(fam.isin(fx).map({False:0.,True:np.nan}))
wa=pd.read_csv(wang);m=wa.assign(z=wa.raw_symmetry.eq('BiSymmetry')*1.).groupby('genus').z.mean();T['bil']=gen.map(m.where((m>=.9)|(m<=.1)).round()).where(T.poll.eq(1)&fam.ne('Asteraceae'))
co=d[d.cont].copy();co['wide']=co.taxon_name.map(nu)>1;ang=set(s.family)|set(co.family[co.family.isin(set(q.index))]);GY=set('Pinaceae Cupressaceae Taxaceae Podocarpaceae Araucariaceae Cycadaceae Zamiaceae Ginkgoaceae Gnetaceae Ephedraceae Welwitschiaceae Sciadopityaceae'.split());co=co[co.family.isin(ang-GY)]
src={}
for u,r in A.assign(u=A.index.to_series().replace(J)).groupby('u'):src[u]=set(r.sort_values('area').src.iloc[-1].split('|'))
pool={u:co[co.l2.isin(src[u])].drop_duplicates('taxon_name') for u in s.u.unique()}
at=A.assign(u=A.index.to_series().replace(J)).groupby('u').agg(km=('km','min'),area=('area','sum'),lat=('lat','mean'));reg=d[d.area_code_l3.isin(A.index)].groupby('k').l2.first()
def tab(tr,keep=None):
    R=[];x=T[tr]
    if keep is not None:x=x.where(keep)
    def c(names):v=x.reindex(names).dropna();return v.sum(),len(v)-v.sum()
    lg=lambda a:(np.log((a[0]+.5)/(a[1]+.5)),1/(a[0]+.5)+1/(a[1]+.5))
    for u,z in s.groupby('u'):
        e,k=c(z.work_species[z.end]),c(z.work_species[~z.end]);P=pool[u];a,wd,nr=c(P.taxon_name),c(P.taxon_name[P.wide]),c(P.taxon_name[~P.wide]);l={n:lg(v) for n,v in dict(e=e,k=k,a=a,wd=wd,nr=nr,all=(e[0]+k[0],e[1]+k[1])).items()}
        R.append(dict(u=u,ne=sum(e),nk=sum(k),A=l['k'][0]-l['a'][0],vA=l['k'][1]+l['a'][1],Aw=l['k'][0]-l['wd'][0],vAw=l['k'][1]+l['wd'][1],raw=l['e'][0]-l['k'][0],vraw=l['e'][1]+l['k'][1],S=l['e'][0]-l['k'][0]-l['nr'][0]+l['wd'][0],vS=sum(l[i][1] for i in('e','k','nr','wd')),N=l['all'][0]-l['a'][0],vN=l['all'][1]+l['a'][1],ps=a[0]/sum(a),pk=k[0]/max(sum(k),1),pe=e[0]/max(sum(e),1)))
    return pd.DataFrame(R).set_index('u').join(at)
O=[]
def est(lab,q,y,x=None):
    q=q[(q.nk>=20)&((q['ne']>=10)|(y in('A','Aw','N')))];Y,v=q[y].to_numpy(),q['v'+y].to_numpy();X=np.ones((len(q),1)) if x is None else np.column_stack([np.ones(len(q))]+[(q[k]-q[k].mean())/q[k].std() for k in x]);g=pd.factorize(q.index.map(reg))[0];n=g.max()+1
    if len(q)<15 or n<6:O.append([lab,len(q),n]+[np.nan]*4+['support fails']);return
    w=1/v;H=lambda w:np.linalg.inv(X.T@(X*w[:,None]));b=H(w)@(X.T@(w*Y));Q=(w*(Y-X@b)**2).sum();tr_=w.sum()-np.trace(H(w)@(X.T@(X*(w**2)[:,None])));t2=max(0,(Q-(len(Y)-X.shape[1]))/tr_);w=1/(v+t2);V=H(w);b=V@(X.T@(w*Y));r=Y-X@b;U=np.array([X[g==i].T@(w*r)[g==i] for i in range(n)]);se=np.sqrt(np.diag(V@(U.T@U)@V)*n/(n-1));i=0 if x is None else 1;tq=td.ppf(.975,n-1);O.append([lab,len(q),n,b[i],b[i]-tq*se[i],b[i]+tq*se[i],2*td.sf(abs(b[i]/se[i]),n-1),f'source {100*q.ps.mean():.1f} colonist {100*q.pk.mean():.1f} endemic {100*q.pe[q['ne']>=10].mean():.1f}%'])
TB={k:tab(k) for k in('poll','am','nfix','bil')}
for k in('poll','am','nfix'):est(f'A {k}',TB[k],'A');est(f'S {k}',TB[k],'S')
print('PRIMARY Holm',dict(zip([r[0] for r in O],multipletests([r[6] for r in O],method='holm')[1].round(4))))
b=TB['bil'].copy();b['lk']=np.log10(b.km);b['la']=np.log10(b.area);est('CHECK bilateral S along distance',b,'S',['lk']);est('same, area held',b,'S',['lk','la']);est('A bil',b,'A');est('S bil',b,'S')
NG=~fam.isin(['Poaceae','Cyperaceae']);LG=fam.eq('Fabaceae')
for k in('poll','am','nfix'):
    q=TB[k].copy();q['lk']=np.log10(q.km);q['al']=q.lat.abs();est(f'{k} raw endemic v colonist',q,'raw');est(f'{k} A v wide source species',q,'Aw');est(f'{k} all natives v source',q,'N');h=q.drop(index='HAW');est(f'{k} S no HAW',h,'S')
    for y in 'AS':est(f'{k} {y} >300 km',q[q.km>300],y);est(f'{k} {y} along distance',q,y,['lk']);est(f'{k} {y} along latitude',q,y,['al'])
    z=tab(k,NG);est(f'{k} A no grasses sedges',z,'A');est(f'{k} S no grasses sedges',z,'S')
z=tab('nfix',LG);z=z[(z.nk>=5)];z['nk']=z.nk.clip(lower=20);est('nfix A within legumes',z,'A')
R=pd.DataFrame(O,columns='test units regions est lower upper p shares'.split());R.round(4).to_csv(out,index=False);pd.set_option('display.width',230);pd.set_option('display.max_colwidth',70);print(R.round(3).to_string(index=False))
