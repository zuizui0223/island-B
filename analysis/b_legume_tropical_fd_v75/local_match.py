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

import hashlib,zipfile,io,urllib.request
def pull(name,sha,member):
    url='https://zenodo.org/api/records/12804769/files/'+name+'/content'
    with urllib.request.urlopen(url,timeout=60) as f:raw=f.read()
    assert hashlib.sha256(raw).hexdigest()==sha
    z=zipfile.ZipFile(io.BytesIO(raw));b=z.read(member)
    return pd.read_csv(io.BytesIO(b),sep='\t',dtype=str,encoding='utf-8-sig')
t=pull('Trait.zip','1dd5488025ced6e6a799592de806aa7ee0f949d6607fcd04bd380033cee4fd1b','Trait.txt')
s=pull('Species.zip','31ad3475f247d265b17e142298d36e3e54750ea0ee908543b12e114db8b5e741','SpeciesData.txt')
print('LOCAL_SCHEMA',list(t),list(s),'raw',t.shape,s.shape,flush=True)
assert {'SpeciesID','TraitID','PlotID','CollectedDate','Individual','ObsValue','Unit'}<=set(t)
assert {'SpeciesID','SpeciesName','MorphoSpecies','Family','Genus','Method'}<=set(s)
def label(x):
    # punctuation and underscore normalization, no synonym assignment;
    # exact numbered morphospecies labels only, not unnumbered sp.
    x=str(x).lower().strip().replace('_',' ')
    x=re.sub(r'\s+',' ',x)
    x=re.sub(r'\bsp\.?\s*(\d+)\b',r'sp \1',x)
    return x
def exact_name(x):
    x=label(x)
    m=re.match(r'^([a-z]+ [a-z-]+)(?:$| )',x)
    if m and not re.search(r'\b(?:sp|cf|aff|indet|unknown)\b',m.group(1)):return m.group(1)
    return None
def morph(x):
    x=label(x)
    return x if re.fullmatch(r'[a-z]+ sp \d+',x) else None
t['itd']=pd.to_numeric(t.ObsValue,errors='coerce')
valid=t[norm(t.TraitID).eq('bee_itd')&norm(t.Unit).eq('mm')&t.itd.gt(0)&t.itd.lt(30)].copy()
print('TRAITS_COUNTS',dict(all_rows=len(t),itd_rows=int(norm(t.TraitID).eq('bee_itd').sum()),valid_itd_rows=len(valid),species_ids=valid.SpeciesID.nunique(),plots=valid.PlotID.nunique(),duplicate_rows=int(valid.duplicated().sum()),sex_column=False),flush=True)
print('METHOD_COUNTS',s.Method.value_counts(dropna=False).to_dict(),flush=True)
assert not s.SpeciesID.duplicated().any()
valid=valid.drop_duplicates().merge(s,on='SpeciesID',how='left',validate='many_to_one',indicator=True)
print('SPECIES_JOIN',valid._merge.value_counts().to_dict(),flush=True)
valid=valid[valid._merge.eq('both')&norm(valid.Family).isin(fams)].copy()
valid['exact_key']=valid.SpeciesName.map(exact_name)
valid['morph_key']=valid.MorphoSpecies.map(morph)
valid['family']=norm(valid.Family)
# Reject candidate key if multiple distinct local SpeciesID share it, even if values close.
def keyed(key):
    v=valid[valid[key].notna()].copy()
    n=v.groupby(['family',key]).SpeciesID.nunique()
    good=n[n.eq(1)].index
    return v.set_index(['family',key]).loc[lambda x:x.index.isin(good)].reset_index()
e=keyed('exact_key');m=keyed('morph_key')
print('LOCAL_KEYS',dict(exact=e.exact_key.nunique(),morph=m.morph_key.nunique(),valid_rows=len(valid),local_ids=valid.SpeciesID.nunique()),flush=True)
# Strict uses unchanged female/worker data only. Sex unavailable locally; exact and morph merges are sensitivity-only.
a['family']=norm(a.Family)
a['exact_key']=a.candidate_name.where(a.exact)
a['morph_key']=a.raw_bee.map(morph).where(norm(a['Taxo resol pollinator']).eq('morphospecies (genus)')&a.caught)
e_map=e.groupby(['family','exact_key']).itd.median().to_dict()
m_map=m.groupby(['family','morph_key']).itd.median().to_dict()
a['strict_itd']=a.bee.map(full)
a['local_exact_itd']=[e_map.get((f,k),np.nan) for f,k in zip(a.family,a.exact_key)]
a['local_morph_itd']=[m_map.get((f,k),np.nan) for f,k in zip(a.family,a.morph_key)]
# Stronger evidence: same project, identical numbered species label, family, and plot, but no specimen crosswalk.
mplot=m.groupby(['family','morph_key','PlotID']).itd.median().to_dict()
a['local_morph_sameplot_itd']=[mplot.get((f,k,p),np.nan) for f,k,p in zip(a.family,a.morph_key,a.Plot)]
a['named_sens']=a.strict_itd.combine_first(a.local_exact_itd)
a['morph_sameplot_sens']=a.named_sens.combine_first(a.local_morph_sameplot_itd)
a['morph_all_sens']=a.named_sens.combine_first(a.local_morph_itd)
for k in ['strict_itd','local_exact_itd','local_morph_itd','local_morph_sameplot_itd','named_sens','morph_sameplot_sens','morph_all_sens']:
    print('MATCH',k,dict(rows=int(a[k].notna().sum()),taxa=a.loc[a[k].notna(),'bee'].nunique()),flush=True)
# Traceable candidate name map (public data only); not asserted taxonomic equivalence.
a[['family','raw_bee','bee','exact_key','morph_key','Plot','strict_itd','local_exact_itd','local_morph_itd','local_morph_sameplot_itd']].drop_duplicates().to_csv(o/'CANDIDATE_LINKS.csv',index=False)
removed={'bombus','lasioglossum','apis','megachile'}
rows=[];plants=[]
for field in ['strict_itd','named_sens','morph_sameplot_sens','morph_all_sens']:
 for mode,tab in [('all_observations',a),('caught_only_sensitivity',a[a.caught])]:
    for site,z in tab.groupby('Plot'):
        if not z.target.any():continue
        v=set(z.bee);known=set(z.loc[z[field].notna(),'bee']);nt=z.plant.nunique();n=len(v);q=len(known)
        gate=bool(q>=5 and q/n>=.7 and nt>=5)
        rows.append(dict(panel=field,mode=mode,site=site,bee_taxa=n,itd_matched=q,coverage=q/n,plant_taxa=nt,site_gate=gate))
        for plant,h in z[z.target].groupby('plant'):
            w=set(h.bee);k=set(h.loc[h[field].notna(),'bee'])
            genera={label(x).split()[0] for x in h.loc[h[field].notna(),'raw_bee']}
            ok=bool(gate and len(k)/len(w)>=.7 and bool(genera-removed))
            plants.append(dict(panel=field,mode=mode,site=site,plant=plant,genus=h.genus.iloc[0],bee_taxa=len(w),itd_matched=len(k),coverage=len(k)/len(w),plant_gate=ok))
r=pd.DataFrame(rows);h=pd.DataFrame(plants)
r.to_csv(o/'LOCAL_ITD_SITE_SUPPORT.csv',index=False);h.to_csv(o/'LOCAL_ITD_PLANT_SUPPORT.csv',index=False)
print('LOCAL_SITE_SUPPORT\n'+r.to_string(index=False),flush=True)
print('LOCAL_PLANT_SUPPORT\n'+h[h.plant_gate].to_string(index=False),flush=True)
print('GATES\n'+r.groupby(['panel','mode']).site_gate.sum().to_string(),flush=True)
print('PLANT_GATES\n'+h.groupby(['panel','mode']).plant_gate.sum().to_string(),flush=True)
print('GENUS_COUNTS\n'+h[h.plant_gate].groupby(['panel','mode','genus']).agg(sites=('site','nunique'),species=('plant','nunique')).to_string(),flush=True)
assert not r[(r.panel=='strict_itd')].site_gate.any()
print('FORMAL_GATE_BLOCKED: strict local sex evidence absent; same-project morphotype labels lack a verified crosswalk; only one new independent study, no island outcome test.',flush=True)
