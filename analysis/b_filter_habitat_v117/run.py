import sys,io,contextlib
src=open(sys.argv[1]).read();out=sys.argv[-1];geo=sys.argv[-2];sys.argv=['x']+sys.argv[2:-2]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(src)
O.clear();g_=pd.read_csv(geo).drop_duplicates('entity_ID').set_index('entity_ID');al=pd.read_csv(isl,low_memory=False);at_=set(al.work_species[al.entity_ID.map(g_.geology).eq('atoll')]);low=set(al.work_species[al.entity_ID.map(g_.range).le(20)])
u1=d.drop_duplicates('taxon_name').set_index('taxon_name');sea=u1['mode'].eq('Hydrochory');L=u1.lifeform_description.fillna('').str.lower();IX=pd.Series(SP,index=SP)
sf=fam.isin('Amaranthaceae Plumbaginaceae Aizoaceae Frankeniaceae Rhizophoraceae Zosteraceae Cymodoceaceae Ruppiaceae Posidoniaceae'.split());shore=IX.isin(at_)|sea|sf;wet=L.str.contains('hydro|helo')|fam.isin('Potamogetonaceae Hydrocharitaceae Nymphaeaceae Typhaceae Juncaginaceae Alismataceae Haloragaceae'.split());K=~(shore|wet)
woody=L.str.contains('tree|shrub')&~L.str.contains('subshrub');herb=L.ne('')&~L.str.contains('tree|shrub|liana|climb')
def go(lab,k,keep,y):est(lab,tab(k,keep),y)
go('P1 AM arrival, no shore or water plants','am',K,'A');go('P2 AM endemic step, no shore or water plants','am',K,'S');go('P3 AM endemic step, herbs','am',K&herb,'S');go('P4 AM endemic step, woody','am',K&woody,'S')
ok=[r for r in O if r[6]==r[6]];print('PRIMARY Holm',dict(zip([r[0][:2] for r in ok],multipletests([r[6] for r in ok],method='holm')[1].round(4))))
sg=set(gen[shore]);z=~gen.isin(sg)&~wet;NG=~fam.isin(['Poaceae','Cyperaceae']);LW=~(IX.isin(low)|sea|sf|wet)
for n,k in(('shore only',~shore),('water only',~wet),('low islands as shore list',LW),('genera with shore species removed',z),('and no grasses or sedges',K&NG)):
    go(f'AM A {n}','am',k,'A');go(f'AM S {n}','am',k,'S')
go('AM A herbs','am',K&herb,'A');go('AM A woody','am',K&woody,'A');go('AM S herbs, all habitats','am',herb,'S');go('AM S herbs, no grasses or sedges','am',K&herb&NG,'S');go('AM raw endemic v arrived, herbs','am',K&herb,'raw');go('AM raw endemic v arrived, woody','am',K&woody,'raw')
for k in('poll','nfix'):
    for y in 'AS':go(f'{k} {y} no shore or water','%s'%k,K,y);go(f'{k} {y} herbs',k,K&herb,y);go(f'{k} {y} woody',k,K&woody,y)
T['w']=np.where(L.eq(''),np.nan,(~herb)*1.);go('OUTCOME not herbaceous: arrival','w',K,'A');go('OUTCOME not herbaceous: endemic step','w',K,'S')
s0=s;p0=pool;s=s0[s0.work_species.isin(SP[K])].assign(g=lambda q:q.work_species.map(gen)).drop_duplicates(['u','g','end']);pool={u:P[P.taxon_name.isin(SP[K])].assign(g=lambda q:q.taxon_name.map(gen)).drop_duplicates(['g','wide']) for u,P in p0.items()};go('AM S no shore or water, one vote per genus','am',None,'S');s,pool=s0,p0
R=pd.DataFrame(O,columns='test units regions est lower upper p shares'.split());R.round(4).to_csv(out,index=False);pd.set_option('display.width',240);pd.set_option('display.max_colwidth',60);print(R.round(3).to_string(index=False))
q=s.drop_duplicates('work_species');print('AM share: shore',round(T.am.reindex(q.work_species[q.work_species.isin(SP[shore])]).mean(),3),'other',round(T.am.reindex(q.work_species[q.work_species.isin(SP[K])]).mean(),3),'herbs',round(T.am.reindex(q.work_species[q.work_species.isin(SP[herb])]).mean(),3),'woody',round(T.am.reindex(q.work_species[q.work_species.isin(SP[woody])]).mean(),3))
