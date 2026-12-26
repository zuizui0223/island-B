"""V74: blind Kilimanjaro coverage audit; unchanged v72 thresholds."""
import re,sys,json
from pathlib import Path
import pandas as pd
import numpy as np
import pyreadr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v70'))
from exposure import norm,readcsv,tidy,size_table
p=Path(sys.argv[1]);o=p/'results';o.mkdir(exist_ok=True)
fams={'apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'}
priority={'derris','aeschynomene','chamaecrista','canavalia','vigna','acacia','senna','crotalaria','inga','cynometra','ormosia','grona','clitoria','stylosanthes','macropsychanthus','sesbania','sindora','vachellia','centrosema','mimosa','brachypterum','entada','saraca','uraria','indigofera'}
def binomial(g,s):
    g=norm(g);s=norm(s)
    return pd.Series([v if str(v).startswith(str(k)+' ') else str(k)+' '+str(v) for k,v in zip(g,s)],index=g.index,dtype='string')
b=readcsv(p/'bbtd.csv');b.columns=[tidy(c) for c in b.columns]
b['name']=norm(b.genus)+' '+norm(b.specificepithet)
b['itd']=pd.to_numeric(b.intertegulardistanceworkers,errors='coerce').combine_first(pd.to_numeric(b.intertegulardistancefemales,errors='coerce'))
b=b[b.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&b.itd.gt(0)&b.itd.lt(30)&b.intertegulardistancereferences.notna()&~norm(b.intertegulardistancereferences).isin(['','no information','unknown','na','nan'])]
b=b[['name','itd']].drop_duplicates();b=b[~b.name.duplicated(keep=False)].set_index('name').itd
base=b.combine_first(size_table(p));assert len(base)==861
k=pyreadr.read_r(str(p/'pollimetry_dataset.rdata'));k=k[next(iter(k))]
print('KENDALL_SCHEMA',list(k.columns), 'sex', k['Sex'].value_counts(dropna=False).to_dict(), 'measurement',k['Measurement'].value_counts(dropna=False).to_dict(),flush=True)
assert {'Genus','Species','Family','Sex','IT'}<=set(k.columns)
print('KENDALL_SAMPLE',k[['Family','Genus','Species','Sex','IT']].head(15).to_dict('records'),flush=True)
print('KENDALL_FAMILIES',k.Family.value_counts(dropna=False).to_dict(),flush=True)
k['name']=binomial(norm(k.Genus).str.replace('_',' ',regex=False),norm(k.Species).str.replace('_',' ',regex=False));k['itd']=pd.to_numeric(k.IT,errors='coerce')
print('KENDALL_NORMALIZED_SAMPLE',k[['name','itd']].head(15).to_dict('records'),flush=True)
print('KENDALL_GATES',{'family':int(norm(k.Family).isin(fams).sum()),'female':int(norm(k.Sex).isin({'f','female','worker'}).sum()),'name':int(k.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False).sum()),'itd':int((k.itd.gt(0)&k.itd.lt(30)).sum())},flush=True)
k=k[norm(k.Family).isin(fams)&norm(k.Sex).isin({'f','female','worker'})&k.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&~k.name.str.contains(r'\b(?:sp|aff|cf|indet|unknown)\b',regex=True,na=False)&k.itd.gt(0)&k.itd.lt(30)]
kt=k.groupby('name').itd.agg(['median','size']);assert len(kt)>0,'Kendall schema did not yield measured female species';new=kt['median'][~kt.index.isin(base.index)]
full=base.combine_first(kt['median']);print('ITD_BASE',len(base),'KENDALL_FEMALE_SPECIES',len(kt),'ADDED',len(new),'TOTAL',len(full),flush=True)
assert len(full)==1153

# PANGAEA authoritative text: metadata comment closed by */.
raw=(p/'kilimanjaro.tab').read_text(encoding='utf-8-sig')
lines=raw.splitlines()
idx=next(i for i,line in enumerate(lines) if line.startswith('Event\tPlot\tNetwork\t'))
from io import StringIO
a=pd.read_csv(StringIO('\n'.join(lines[idx:])),sep='\t',dtype=str)
print('SCHEMA',list(a),a.shape,flush=True)
cols=['Event','Plot','Network','Plant','Taxo reso plant','Pollinator','Taxo resol pollinator','Individual code','Family','Group','No']
assert set(cols)<=set(a)
a['visits']=pd.to_numeric(a.No,errors='coerce');assert a.visits.notna().all() and a.visits.gt(0).all()
print('RAW',dict(rows=len(a),visits=int(a.visits.sum()),networks=a.Network.nunique(),plots=a.Plot.nunique()),flush=True)
assert a.Network.nunique()==67 and a.visits.sum()==4380
print('FAMILY',a.Family.value_counts(dropna=False).to_dict(),'GROUP',a.Group.value_counts(dropna=False).to_dict(),flush=True)
print('RESOLUTION',a['Taxo resol pollinator'].value_counts(dropna=False).to_dict(),'PLANT',a['Taxo reso plant'].value_counts(dropna=False).to_dict(),flush=True)
a['bee_group']=norm(a.Group).eq('apoidea:bee')
a=a[norm(a.Family).isin(fams)|a.bee_group].copy()
a['plant']=norm(a.Plant).fillna('unknown plant')
a['genus']=a.plant.str.split().str[0]
a['target']=a.genus.isin(priority)&norm(a['Taxo reso plant']).eq('species')
a['raw_bee']=norm(a.Pollinator).fillna('unknown bee')
# Only author suffixes after confirmed species names; morphotypes stay in denominator.
a['candidate_name']=a.raw_bee.str.extract(r'^([a-z]+ [a-z-]+)(?:$| [A-Z]| \(| [a-z-]+,|\s+\d)',expand=False)
# norm lowercases authors; explicit taxonomic resolution gates exact extraction. No synonym or genus imputation.
a['candidate_name']=a.raw_bee.str.extract(r'^([a-z]+ [a-z-]+)(?:$| \(| [a-z-]+(?:,|\s+\d))',expand=False)
a['exact']=norm(a['Taxo resol pollinator']).eq('species')&a.candidate_name.notna()&~a.candidate_name.str.contains(r'\b(?:sp|aff|cf|indet|unknown)\b',na=False)
a['bee']=a.candidate_name.where(a.exact,'unresolved:'+a.raw_bee)
a['caught']=norm(a['Individual code']).eq('pollinators caught')
assert a.Plot.notna().all() and a.Event.notna().all()
assert a.groupby('Plot').Event.nunique().max()==1
print('BEE_COUNTS',dict(rows=len(a),visits=int(a.visits.sum()),taxa=a.bee.nunique(),exact_species=a.loc[a.exact,'bee'].nunique(),matched=a.loc[a.bee.isin(full.index),'bee'].nunique(),caught_rows=int(a.caught.sum()),target_rows=int(a.target.sum())),flush=True)
print('MATCHED_NAMES',sorted(set(a.bee)&set(full.index)),flush=True)
print('UNMATCHED_EXACT',sorted(set(a.loc[a.exact,'bee'])-set(full.index)),flush=True)
print('TARGET_NAMES',sorted(a.loc[a.target,'plant'].unique()),flush=True)
removed={'bombus','lasioglossum','apis','megachile'}
rows=[];plants=[]
for mode,tab in [('all_observations',a),('caught_only_sensitivity',a[a.caught])]:
    for site,q in tab.groupby('Plot'):
        if not q.target.any(): continue
        bees=set(q.bee); known=bees&set(full.index); n=len(bees); m=len(known); cover=m/n; nt=q.plant.nunique()
        # All plots are documented Tanzanian mainland sites, direct floral reproductive contact;
        # pool dates within plot, never count 67 walks as 67 independent sites.
        gate=bool(m>=5 and cover>=.7 and nt>=5)
        rows.append(dict(mode=mode,source='Classen2020',site=site,networks=q.Network.nunique(),bee_taxa=n,itd_matched=m,coverage=cover,plant_taxa=nt,preliminary_site_gate=gate,target_genera='|'.join(sorted(q.loc[q.target,'genus'].unique()))))
        for plant,z in q[q.target].groupby('plant'):
            v=set(z.bee); k=v&known
            f=bool(gate and len(k)/len(v)>=.7 and any(i.split()[0] not in removed for i in k))
            plants.append(dict(mode=mode,source='Classen2020',site=site,plant=plant,genus=z.genus.iloc[0],bee_taxa=len(v),itd_matched=len(k),coverage=len(k)/len(v),preliminary_plant_gate=f))
r=pd.DataFrame(rows);h=pd.DataFrame(plants)
assert len(r)>0 and len(h)>0
r.to_csv(o/'KILIMANJARO_SITE_SUPPORT.csv',index=False);h.to_csv(o/'KILIMANJARO_PLANT_SUPPORT.csv',index=False)
for mode,s in r.groupby('mode'):
    z=h[h['mode'].eq(mode)]
    good=s[s.preliminary_site_gate];gp=z[z.preliminary_plant_gate]
    g=gp.groupby('genus').agg(webs=('site','nunique'),sources=('source','nunique'),species=('plant','nunique')).reset_index()
    g['preliminary_genus_gate']=g.webs.ge(5)&g.sources.ge(3)&g.species.ge(2)
    g.to_csv(o/('GENUS_'+mode+'.csv'),index=False)
    print('MODE',mode,dict(sites=len(s),site_pass=len(good),plant_units=len(z),plant_pass=len(gp),genus_pass=int(g.preliminary_genus_gate.sum())),flush=True)
    print('SITE_SUPPORT\n'+s.sort_values('coverage',ascending=False).to_string(index=False),flush=True)
    print('GENUS_SUPPORT\n'+g.to_string(index=False),flush=True)
print('STOP: source-only audit, no island outcome; unresolved names and pure observations retained in primary denominator; sensitivity excludes uncaptured observations.',flush=True)
