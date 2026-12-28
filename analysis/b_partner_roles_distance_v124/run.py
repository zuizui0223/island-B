import sys,io,contextlib
s_=open(sys.argv[1]).read().split("strat('1 woody")[0];OUTF=sys.argv[-1];sys.argv=['x']+sys.argv[2:-1]+['/tmp']
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
O.clear();FL=[]
def cov(q):q=q.copy();q['lk']=np.log10(q.km);q['la']=np.log10(q.area);q['al']=q.lat.abs();q['far']=(q.km>1000)*1.;return q
def hold(k,parts):
    t=[tab(k,p) for p in parts];w=[1/x.vA for x in t];r=t[0].copy();r['A']=sum(x.A*v for x,v in zip(t,w))/sum(w);r['vA']=1/sum(w);r['nk']=sum(x.nk for x in t);return r
def slope(lab,q,x=('lk','la','al'),flat=False):
    q=cov(q);q=q[q.nk>=20];est(lab,q,'A',list(x));r=O[-1]
    if flat and r[6]==r[6]:
        est('m',q,'A');m=O.pop()[3];g=(q.lk.quantile(.9)-q.lk.quantile(.1))/q.lk.std();FL.append((lab,'mean effect',round(m,2),'change over range',round(r[3]*g,2),[round(r[4]*g,2),round(r[5]*g,2)],'half the effect',round(abs(m)/2,2),'FLAT' if max(abs(r[4]*g),abs(r[5]*g))<abs(m)/2 else 'not flat or undecided'))
t={k:tab(k,K) for k in('poll','am','zoo')}
slope('1 pollination',t['poll'],flat=True);slope('2 AM fungi',t['am'],flat=True);slope('3 animal dispersal',t['zoo'],flat=True)
a,b=t['zoo'],t['poll'];i=a.index[(a.nk>=20)].intersection(b.index[b.nk>=20]);df=a.loc[i].copy();df['A']=a.A[i]-b.A[i];df['vA']=a.vA[i]+b.vA[i];slope('4 dispersal minus pollination',df,flat=True)
print('PRIMARY Holm',dict(zip('1234',multipletests([r[6] for r in O[:4]],method='holm')[1].round(4))));[print(*f) for f in FL]
hb=[K&herb,K&~herb&L.ne('')]
slope('pollination, growth form held',hold('poll',hb));slope('AM, growth form held',hold('am',hb));slope('dispersal, wood held',hold('zoo',[KN&W1,KN&W0]))
for k in t:slope(f'{k}, distance alone',t[k],('lk',));slope(f'{k}, beyond 1,000 km v nearer',t[k],('far','la','al'))
slope('woody arrival',tab('wd',K))
# islands as units
gi=pd.read_csv(geo).drop_duplicates('entity_ID').set_index('entity_ID');dc='distance' if 'distance' in gi else [c_ for c_ in gi if 'dist' in c_.lower()][0]
raw=pd.read_csv(isl,low_memory=False);raw=raw[(raw.questionable!=1)&(raw.quest_native!=1)].merge(o[['entity_ID','l3']],on='entity_ID');raw['a']=raw.l3.replace(J);raw=raw[raw.work_species.isin(nu.index)].drop_duplicates(['entity_ID','work_species']);raw['end']=(raw.work_species.map(nu)==1)&(raw.work_species.map(home)==raw.a)
s0,p0,at0,reg0=s,pool,at,reg;s=raw.assign(u=raw.entity_ID);e2a=raw.drop_duplicates('entity_ID').set_index('entity_ID').a;pool={u:p0[a_] for u,a_ in e2a.items() if a_ in p0};s=s[s.u.isin(pool)]
at=pd.DataFrame({'km':pd.to_numeric(gi[dc],errors='coerce'),'area':gi.area,'lat':gi.latitude});at=at[at.km>0];reg=e2a
for k in('poll','am','zoo'):q=tab(k,K);slope(f'islands: {k}',q.dropna(subset=['km','area','lat']))
s,pool,at,reg=s0,p0,at0,reg0
R=pd.DataFrame(O,columns='test units regions est lower upper p shares'.split());R.round(4).to_csv(OUTF+'/RESULTS.csv',index=False);pd.set_option('display.width',230);print(R.iloc[:,:7].round(3).to_string(index=False))
q=cov(t['poll']);q=q[q.nk>=20];z=cov(t['zoo']);z=z[z.nk>=20];w=cov(t['am']);w=w[w.nk>=20]
for lo_,hi_ in((0,500),(500,1000),(1000,2500),(2500,9999)):print(f'{lo_}-{hi_} km','; '.join(f'{n} {100*v.ps[(v.km>lo_)&(v.km<=hi_)].mean():.0f}>{100*v.pk[(v.km>lo_)&(v.km<=hi_)].mean():.0f}% ({((v.km>lo_)&(v.km<=hi_)).sum()})' for n,v in(('pollination',q),('AM',w),('dispersal',z))))
