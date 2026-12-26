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

# Theoretical upper bounds: even if every named species obtains ITD,
# unidentified observation/morphospecies labels remain unmatched without verified voucher crosswalk.
rows=[];plantrows=[]
for mode,tab in [('all_observations',a),('caught_only_sensitivity',a[a.caught])]:
    for site,z in tab.groupby('Plot'):
        if not z.target.any():continue
        v=set(z.bee);exact=set(z.loc[z.exact,'bee']);current=v&set(full.index)
        captured=set(z.loc[z.caught,'bee']);n=len(v);nt=z.plant.nunique()
        nmax=len(exact|current);ncap=len(exact|captured|current)
        gate=lambda m: m>=5 and m/n>=.7 and nt>=5
        rows.append(dict(mode=mode,site=site,taxa=n,plants=nt,matched=len(current),exact_name_ceiling=nmax,exact_name_coverage=nmax/n,exact_name_site_possible=gate(nmax),voucher_crosswalk_ceiling=ncap,voucher_crosswalk_coverage=ncap/n,voucher_crosswalk_site_possible=gate(ncap)))
        for plant,h in z[z.target].groupby('plant'):
            w=set(h.bee);ex=set(h.loc[h.exact,'bee']);cap=set(h.loc[h.caught,'bee']);cur=w&set(full.index)
            plantrows.append(dict(mode=mode,site=site,plant=plant,genus=h.genus.iloc[0],taxa=len(w),matched=len(cur),exact_ceiling=len(ex|cur)/len(w),voucher_ceiling=len(ex|cap|cur)/len(w)))
r=pd.DataFrame(rows);s=pd.DataFrame(plantrows)
r.to_csv(o/'SITE_IDENTIFICATION_CEILINGS.csv',index=False);s.to_csv(o/'FOCAL_IDENTIFICATION_CEILINGS.csv',index=False)
print('SITE_IDENTIFICATION_CEILINGS\n'+r.to_string(index=False),flush=True)
print('FOCAL_IDENTIFICATION_CEILINGS\n'+s.to_string(index=False),flush=True)
print('STATUS',r.groupby('mode')[['exact_name_site_possible','voucher_crosswalk_site_possible']].sum().to_dict(),flush=True)
print('STOP: bounds are hypothetical, not measured ITD or a biological test.',flush=True)
