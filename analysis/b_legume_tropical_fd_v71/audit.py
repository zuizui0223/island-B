"""V71: blind, source-pinned local network coverage audit; no island outcome read."""
import re,sys
from pathlib import Path
import pandas as pd
import pyreadr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v70'))
from exposure import norm,readcsv,tidy,size_table
p=Path(sys.argv[1]);o=p/'results';o.mkdir(exist_ok=True)
fams={'apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'}
priority={'derris','aeschynomene','chamaecrista','canavalia','vigna','acacia','senna','crotalaria','inga','cynometra','ormosia','grona','clitoria','stylosanthes','macropsychanthus','sesbania','sindora','vachellia','centrosema','mimosa','brachypterum','entada','saraca','uraria','indigofera'}
def binomial(g,s):
    g=norm(g);s=norm(s)
    return pd.Series([v if str(v).startswith(str(k)+' ') else str(k)+' '+str(v) for k,v in zip(g,s)],index=g.index,dtype='string')
q=pd.read_csv(p/'network_interactions.txt',sep='\t',encoding='latin1',dtype=str)
q['plant']=binomial(q.plantgenus,q.plantspecies);q['bee']=binomial(q.pollinatorgenus,q.pollinatorspecies)
q=q[q.pollinatorfamily.str.casefold().isin(fams)].copy()
q['target']=q.plantfamily.str.casefold().eq('fabaceae')&q.plantgenus.str.casefold().isin(priority)
t=q[q.target][['id_network_aggreg','id_network']].drop_duplicates()
assert len(t)==65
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
kt.assign(previous=kt.index.map(base),added=~kt.index.isin(base.index)).to_csv(o/'KENDALL_MEASURED_SPECIES.csv')
# Reference context is not a locality inference. Retain all neighboring lines for manual verification.
txt=(o/'SOURCE_TABLE.txt').read_text().splitlines()
refs=[]
for aid in sorted(t.id_network_aggreg.unique(),key=int):
    pat=re.compile(r'^\s*'+str(aid)+r'\s+')
    ix=[i for i,s in enumerate(txt) if pat.match(s)]
    ctxt=' || '.join(' '.join(x.strip() for x in txt[max(0,i-3):i+4] if x.strip()) for i in ix)
    refs.append(dict(aggregate_id=aid,hits=len(ix),context=ctxt))
    print('REFERENCE',aid,ctxt[:1100],flush=True)
pd.DataFrame(refs).to_csv(o/'CANDIDATE_REFERENCE_CONTEXT.csv',index=False)
# Only primary publication site evidence, manually extracted before exposure/outcome.
m=pd.read_csv(Path(__file__).parent/'site_manifest.csv',dtype={'aggregate_id':str,'web':str})
assert m[['aggregate_id','web']].duplicated().sum()==0
assert m.latitude.abs().le(23.5).all()
# Must be an original reference match in the source PDF and identified web in target archive.
for s in m.itertuples():
    assert ((t.id_network_aggreg==s.aggregate_id)&(t.id_network==s.web)).any()
    rr=next(v['context'] for v in refs if v['aggregate_id']==s.aggregate_id)
    assert s.reference_token.casefold() in rr.casefold(),(s.aggregate_id,rr)
x=pd.read_csv(Path(__file__).parent/'excluded_site_manifest.csv',dtype={'aggregate_id':str,'web':str})
assert not m.merge(x,on=['aggregate_id','web']).shape[0]
x.to_csv(o/'EXCLUDED_SITE_MANIFEST.csv',index=False)
rows=[];miss=[]
for (a,w),d in q.merge(t,on=['id_network_aggreg','id_network']).groupby(['id_network_aggreg','id_network']):
    bees=set(d.bee);n=len(bees);old=len(bees&set(base.index));now=len(bees&set(full.index))
    gate=now>=5 and now/n>=.7 and d.plant.nunique()>=5
    v=m[(m.aggregate_id==a)&(m.web==w)]
    rows.append(dict(aggregate_id=a,web=w,bee_taxa=n,base=old,expanded=now,coverage=now/n,preliminary_gate=gate,duplicate_or_subset=bool(((x.aggregate_id==a)&(x.web==w)).any()),verified_mainland=len(v)==1,verified_gate=gate and len(v)==1,additional_needed=max(0, int(__import__('math').ceil(.7*n))-now,5-now),target_genera='|'.join(sorted(set(d[d.target].plantgenus))),plant_taxa=d.plant.nunique()))
    if len(v):
        for bee in sorted(bees-set(full.index)):
            miss.append(dict(aggregate_id=a,web=w,bee=bee,exact_format=bool(re.fullmatch(r'[a-z]+ [a-z-]+',bee)) and not bool(re.search(r'\b(?:sp|aff|cf|indet|unknown)\b',bee))))
r=pd.DataFrame(rows);r.to_csv(o/'WEB_SUPPORT.csv',index=False);pd.DataFrame(miss).to_csv(o/'VERIFIED_MISSING_BEE_ITD.csv',index=False)
m.to_csv(o/'VERIFIED_SITE_MANIFEST.csv',index=False)
print('VERIFIED_SUPPORT\n'+r[r.verified_mainland].to_string(index=False),flush=True)
print('VERIFIED_MISSING',miss,flush=True)
print('ALL_CANDIDATE_SUPPORT',len(r),'PRELIMINARY_SIZE_PASS',int(r.preliminary_gate.sum()),'VERIFIED_MAINLAND',int(r.verified_mainland.sum()),'VERIFIED_SIZE_PASS',int(r.verified_gate.sum()),flush=True)
print('TOP_UNVERIFIED\n'+r[~r.verified_mainland].sort_values('coverage',ascending=False).head(15).to_string(index=False),flush=True)
print('MODEL_STOP: verified network gate is only an input diagnostic; no genus-level transfer until plant support, independence and fixed v69 thresholds pass.',flush=True)
