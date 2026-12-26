"""V73: blind, source-pinned local network coverage audit; no island outcome read."""
import re,sys,json
from shapely.geometry import shape, Point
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
# Supplement includes numeric ITD in mm but has no specimen sex/caste field.
# Keep the fixed female/worker roster unchanged; only a clearly labeled sensitivity copy.
r0=pd.read_excel(p/'raiol.xlsx',sheet_name='Planilha1')
r0.columns=[str(c).strip() for c in r0.columns]
assert {'Family','Bee species','Intertegular Distance (ITD; mm)'}<=set(r0.columns)
r0['name']=norm(r0['Bee species']);r0['itd']=pd.to_numeric(r0['Intertegular Distance (ITD; mm)'],errors='coerce')
r1=r0[norm(r0.Family).isin(fams)&r0.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&~r0.name.str.contains(r'\b(?:sp|aff|cf|indet|unknown)\b',regex=True,na=False)&r0.itd.gt(0)&r0.itd.lt(30)][['name','itd']].drop_duplicates()
conflict=r1.name.duplicated(keep=False)
rai=r1[~conflict].set_index('name').itd
sensitivity=full.combine_first(rai)
added=rai[~rai.index.isin(full.index)]
cmp=pd.DataFrame({'raiol_mm':rai,'fixed_mm':full.reindex(rai.index)})
cmp['new_in_sensitivity']=cmp.fixed_mm.isna();cmp.to_csv(o/'RAIOL_EXACT_OVERLAP.csv')
print('RAIOL_COUNTS',dict(rows=len(r0),numeric_exact_species=len(rai),conflicting_names=r1.loc[conflict,'name'].nunique(),overlap=len(rai)-len(added),new_sex_unverified=len(added),fixed_species=len(full),sensitivity_species=len(sensitivity)),flush=True)
print('RAIOL_NEW_NAMES',added.to_dict(),flush=True)
# Use the previous verified-site missing roster, unchanged denominator.
v71file=Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v71'/'VERIFIED_MISSING_BEE_ITD.csv'
miss=pd.read_csv(v71file,dtype={'aggregate_id':str,'web':str})
miss['raiol_available']=miss.bee.isin(added.index)
print('V71_RAIOL_MATCHES',miss[miss.raiol_available].to_dict('records'),flush=True)
miss.to_csv(o/'V71_RAIOL_MISSING_DIAGNOSTIC.csv',index=False)

# Pinned R package contains a cleaned-name-only copy of the primary published CSV.
try:
    d=pyreadr.read_r(str(p/'atlantic.rda'))
    a=d[next(iter(d))]
except Exception as e:
    print('PYREADR_FALLBACK',repr(e),flush=True)
    import rdata
    from rdata.conversion._conversion import DEFAULT_CLASS_MAP, dataframe_constructor
    def repair_dataframe(obj,attrs):
        fixed={}
        for col,val in obj.items():
            if isinstance(val,np.ndarray) and val.dtype==object:
                n=sum(isinstance(x,bytes) for x in val)
                if n:
                    print('NON_UTF8_BYTES',col,n,flush=True)
                    val=np.asarray([x.decode('cp1252',errors='strict') if isinstance(x,bytes) else x for x in val],dtype=object)
            fixed[col]=val
        return dataframe_constructor(fixed,attrs)
    d=rdata.read_rda(p/'atlantic.rda',constructor_dict={**DEFAULT_CLASS_MAP,'data.frame':repair_dataframe,'spec_tbl_df':repair_dataframe})
    a=d[next(iter(d))]
print('ATLANTIC_SCHEMA',a.shape,list(a.columns),flush=True)
req={'reference_citation','site_name_id','campain_code','latitude_y','longitude_x','plant_family','plant_genera','plant_species','invertebrate_family','invertebrate_genera','invertebrate_species','data_interaction_type','number_interactions','sampling_method','sampling_method_of_data_collection'}
assert req<=set(a.columns),req-set(a.columns)
for col in ['data_interaction_type','sampling_method','sampling_method_of_data_collection','invertebrate_family','precision','invertebrate_behavior']:
    print('FIELD',col,a[col].value_counts(dropna=False).head(25).to_dict(),flush=True)
print('EXAMPLE',a[list(sorted(req))].head(6).to_dict('records'),flush=True)
print('SOURCE_SITE_COUNTS',a.reference_citation.nunique(),a.site_name_id.nunique(),a.campain_code.nunique(),flush=True)
a['source']=norm(a.reference_citation)
a['site']=norm(a.site_name_id)
a['campaign']=norm(a.campain_code)
a['lat']=pd.to_numeric(a.latitude_y,errors='coerce');a['lon']=pd.to_numeric(a.longitude_x,errors='coerce')
# Never drop unidentified bee taxa from the denominator; use a within-web unresolved token where there is no name.
a['bee']=binomial(a.invertebrate_genera.fillna('unknown_genus'),a.invertebrate_species.fillna('unknown_species'))
a['plant']=binomial(a.plant_genera.fillna('unknown_genus'),a.plant_species.fillna('unknown_species'))
a['target']=norm(a.plant_family).eq('fabaceae')&norm(a.plant_genera).isin(priority)
a['isbee']=norm(a.invertebrate_family).isin(fams)
a['nonpositive']=pd.to_numeric(a.number_interactions,errors='coerce').le(0)
# A positive count or an occurrence record may be valid. Do not admit any network until type/method verified.
a=a[a.isbee & ~a.nonpositive].copy()
g=json.loads((p/'land.geojson').read_text());polys=[]
for f in g['features']:
    s=shape(f['geometry']);polys.extend(list(s.geoms) if s.geom_type=='MultiPolygon' else [s])
mainland=next(s for s in polys if s.covers(Point(-55,-10)))
a['mainland_tropical']=[bool(pd.notna(x) and pd.notna(y) and abs(y)<=23.5 and mainland.covers(Point(x,y))) for x,y in zip(a.lon,a.lat)]
rows=[];plants=[]
removed={'bombus','lasioglossum','apis','megachile'}
for (source,site,campaign),q in a.groupby(['source','site','campaign'],dropna=False):
    if not q.target.any():continue
    if pd.isna(source) or pd.isna(site) or pd.isna(campaign) or not str(source).strip() or not str(site).strip() or not str(campaign).strip():continue
    coord=q[['lat','lon']].drop_duplicates()
    geography=bool(q.mainland_tropical.all() and len(coord)==1)
    bees=set(q.bee.dropna());known=bees&set(full.index)
    total=len(bees);n=len(known);cover=n/max(total,1)
    nplant=q.plant.nunique()
    gate=geography and n>=5 and cover>=.7 and nplant>=5
    exact=sum(bool(re.fullmatch(r'[a-z]+ [a-z-]+',b)) and not bool(re.search(r'\b(?:sp|aff|cf|indet|unknown)\b',b)) for b in bees)
    rows.append(dict(source=source,site=site,campaign=campaign,latitude=coord.lat.iloc[0],longitude=coord.lon.iloc[0],coordinate_count=len(coord),mainland_tropical=geography,bee_taxa=total,exact_binomial=exact,itd_matched=n,coverage=cover,plant_taxa=nplant,preliminary_gate=gate,target_genera='|'.join(sorted(set(norm(q[q.target].plant_genera)))),sampling_method='|'.join(sorted(set(q.sampling_method.dropna().astype(str)))),sampling_method_detail='|'.join(sorted(set(q.sampling_method_of_data_collection.dropna().astype(str)))),interaction_type='|'.join(sorted(set(q.data_interaction_type.dropna().astype(str)))),verified_independence=False))
    for plant,z in q[q.target].groupby('plant'):
        v=set(z.bee);k=v&known
        f=bool(gate and len(k)/len(v)>=.7 and any(i.split()[0] not in removed for i in k))
        plants.append(dict(source=source,site=site,campaign=campaign,plant=plant,genus=plant.split()[0],bee_taxa=len(v),itd_matched=len(k),coverage=len(k)/len(v),preliminary_plant_gate=f))
r=pd.DataFrame(rows);h=pd.DataFrame(plants)
assert len(r)>0
r.to_csv(o/'ATLANTIC_NETWORK_COVERAGE.csv',index=False);h.to_csv(o/'ATLANTIC_FOCAL_PLANT_COVERAGE.csv',index=False)
z=r[r.mainland_tropical];w=r[r.preliminary_gate]
print('ATLANTIC_COUNTS',dict(candidate_webs=len(r),tropical_mainland=len(z),preliminary_network_pass=len(w),sources=w.source.nunique(),preliminary_plant_pass=int(h.preliminary_plant_gate.sum()),verified_independence=0),flush=True)
print('PRELIMINARY_PASSES\n'+w.to_string(index=False),flush=True)
print('TOP_MAINLAND\n'+z.sort_values('coverage',ascending=False).head(20).to_string(index=False),flush=True)
u=h[h.preliminary_plant_gate].copy();u['web']=u.source+'|'+u.site+'|'+u.campaign
v=u.groupby('genus').agg(webs=('web','nunique'),sources=('source','nunique'),species=('plant','nunique')).reset_index()
v['preliminary_genus_gate']=v.webs.ge(5)&v.sources.ge(3)&v.species.ge(2)
v.to_csv(o/'ATLANTIC_GENUS_SUPPORT.csv',index=False)
print('PRELIMINARY_GENUS_SUPPORT\n'+v.to_string(index=False),flush=True)
print('STOP: no island response or exposure model; primary methods, source independence, accepted plant taxa and bilateral labels remain to verify.',flush=True)

# Annual/site-level audit: do not count seasonal campaigns at the same site as independent.
# Direct flower observations only, with captures explicitly tied to primary flower-visitor survey.
allowed={'focal plant observation','focal plant observation - active search','plant focal observation','direct observation','visitation rate','number of visits','focal plant','focal plant and focal animal'}
capture={'animal individual caught','animals individuals caught','active search (net)','active search'}
# Moreira 2015 primary methods confirm captured insects were encountered on flowers.
moreira_token='moreira, e. f., d. boscolo, and b. f. viana. 2015.'
method=norm(a.sampling_method_of_data_collection)
itype=norm(a.data_interaction_type)
a['direct_certain']=(method.isin(allowed)|(a.source.str.startswith(moreira_token,na=False)&method.isin(capture)))&itype.isin({'binary','quantitative'})
# Exclude entire source-site if any bee-linked record has unverified sampling method.
rr=[];pp=[]
for (source,site),q in a.groupby(['source','site'],dropna=False):
    if not q.target.any() or pd.isna(source) or pd.isna(site) or not str(source).strip() or not str(site).strip():continue
    coords=q[['lat','lon']].drop_duplicates()
    geo=bool(q.mainland_tropical.all() and len(coords)==1)
    v=set(q.bee);k=v&set(full.index)
    n=len(v);m=len(k);cover=m/max(n,1);nt=q.plant.nunique()
    direct=bool(q.direct_certain.all())
    gate=bool(geo and direct and m>=5 and cover>=.7 and nt>=5)
    prim=bool(str(source).startswith(moreira_token))
    rr.append(dict(source=source,site=site,campaigns=q.campaign.nunique(dropna=False),latitude=coords.lat.iloc[0],longitude=coords.lon.iloc[0],mainland_tropical=geo,direct_method=direct,bee_taxa=n,itd_matched=m,coverage=cover,plant_taxa=nt,preliminary_site_gate=gate,primary_method_verified=prim,primary_reference= '10.1371/journal.pone.0123628' if prim else '',target_genera='|'.join(sorted(set(norm(q[q.target].plant_genera))))))
    for plant,h in q[q.target].groupby('plant'):
        vis=set(h.bee);known=vis&k
        f=bool(gate and len(known)/len(vis)>=.7 and any(i.split()[0] not in removed for i in known))
        pp.append(dict(source=source,site=site,plant=plant,genus=plant.split()[0],bee_taxa=len(vis),itd_matched=len(known),coverage=len(known)/len(vis),preliminary_plant_gate=f,primary_method_verified=prim))
sr=pd.DataFrame(rr);sp=pd.DataFrame(pp)
sr.to_csv(o/'ATLANTIC_POOLED_SITE_SUPPORT.csv',index=False);sp.to_csv(o/'ATLANTIC_POOLED_PLANT_SUPPORT.csv',index=False)
good=sr[sr.preliminary_site_gate];gp=sp[sp.preliminary_plant_gate].copy()
print('POOLED_COUNTS',dict(candidate_sites=len(sr),tropical_mainland=int(sr.mainland_tropical.sum()),direct_tropical=int((sr.mainland_tropical&sr.direct_method).sum()),preliminary_site_pass=len(good),primary_method_pass=int(good.primary_method_verified.sum()),preliminary_plant_pass=len(gp)),flush=True)
print('POOLED_SITE_PASS\n'+good.to_string(index=False),flush=True)
print('AOKI_POOLED\n'+sr[sr.source.str.startswith('aoki, c.',na=False)].to_string(index=False),flush=True)
gp['web']=gp.source+'|'+gp.site
gv=gp.groupby('genus').agg(webs=('web','nunique'),sources=('source','nunique'),species=('plant','nunique')).reset_index()
gv['preliminary_genus_gate']=gv.webs.ge(5)&gv.sources.ge(3)&gv.species.ge(2)
gv.to_csv(o/'ATLANTIC_POOLED_GENUS_SUPPORT.csv',index=False)
print('POOLED_GENUS_SUPPORT\n'+gv.to_string(index=False),flush=True)

# Recompute pooled-site support only as sex-unverified sensitivity, not admission.
out=[];pl=[]
for (source,site),q in a.groupby(['source','site'],dropna=False):
    if not q.target.any() or pd.isna(source) or pd.isna(site) or not str(source).strip() or not str(site).strip():continue
    coord=q[['lat','lon']].drop_duplicates()
    geo=bool(q.mainland_tropical.all() and len(coord)==1); direct=bool(q.direct_certain.all())
    v=set(q.bee);old=v&set(full.index);new=v&set(sensitivity.index);n=len(v);nt=q.plant.nunique()
    def gate(k):return geo and direct and len(k)>=5 and len(k)/max(n,1)>=.7 and nt>=5
    out.append(dict(source=source,site=site,n=n,strict=len(old),sensitivity=len(new),gain=len(new-old),strict_gate=gate(old),sensitivity_gate=gate(new),geo=geo,direct=direct))
    for plant,h in q[q.target].groupby('plant'):
        vis=set(h.bee)
        def pg(k):return gate(k) and len(vis&k)/len(vis)>=.7 and any(i.split()[0] not in removed for i in vis&k)
        pl.append(dict(source=source,site=site,plant=plant,genus=plant.split()[0],strict_gate=pg(old),sensitivity_gate=pg(new)))
df=pd.DataFrame(out);pf=pd.DataFrame(pl)
df.to_csv(o/'RAIOL_SITE_SENSITIVITY.csv',index=False);pf.to_csv(o/'RAIOL_PLANT_SENSITIVITY.csv',index=False)
print('RAIOL_SITE_SENSITIVITY',dict(direct_tropical_gains=int((df.geo&df.direct&df.gain.gt(0)).sum()),strict_pass=int(df.strict_gate.sum()),sensitivity_pass=int(df.sensitivity_gate.sum()),strict_plant_pass=int(pf.strict_gate.sum()),sensitivity_plant_pass=int(pf.sensitivity_gate.sum())),flush=True)
print('RAIOL_CHANGED_TROPICAL_SITES\n'+df[df.geo&df.gain.gt(0)].to_string(index=False),flush=True)
for col in ['strict_gate','sensitivity_gate']:
    v=pf[pf[col]].copy();v['web']=v.source+'|'+v.site
    z=v.groupby('genus').agg(webs=('web','nunique'),sources=('source','nunique'),species=('plant','nunique')).reset_index()
    z['genus_gate']=z.webs.ge(5)&z.sources.ge(3)&z.species.ge(2)
    z.to_csv(o/(col+'_GENUS.csv'),index=False)
    print('RAIOL_GENUS',col,z.to_dict('records'),flush=True)
