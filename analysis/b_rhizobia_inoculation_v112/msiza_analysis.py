"""Reconstruct original published tables; treatment-level descriptive mechanism audit."""
import argparse,hashlib,itertools,json,re,subprocess
from pathlib import Path
import pandas as pd
from lxml import etree
P=argparse.ArgumentParser()
P.add_argument('--input',required=True);P.add_argument('--output',required=True)
a=P.parse_args();inp=Path(a.input);out=Path(a.output);out.mkdir(exist_ok=True,parents=True)
pdf=inp/'microorganisms-3893257-supplementary.pdf';xml=inp/'msiza2025_xml.xml'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
assert sha(pdf)=='b47458d258e545b6750a0484b34d7cdc6debf81084aa3bcd42364551e64b046b'
assert sha(xml)=='cc00079e440dfebe0867193d33a94cfdc852fb9d44c74bde616bdcdc9ef43538'
# S1/S2 fixed left-to-right order, verified from original supplement.
species=['Vigna unguiculata','Macrotyloma geocarpum','Vigna subterranea','Phaseolus vulgaris','Glycine max','Canavalia ensiformis','Psophocarpus tetragonolobus','Vigna radiata','Cajanus cajan','Cicer arietinum','Mucuna pruriens']
origin=['Vigna unguiculata','Macrotyloma geocarpum','Vigna subterranea','Phaseolus vulgaris','Glycine max']
strains=[x+str(i) for x in ['TUTVuSA','TUTMgSA','TUTVsES','TUTPvES','TUTGmGH'] for i in range(1,4)]
sorigin=dict(zip(strains,[x for x in origin for _ in range(3)]))
pages=subprocess.check_output(['pdftotext','-layout',str(pdf),'-'],text=True).split('\f')
def check_strains(rows):assert len(rows)==15 and set(rows)==set(strains),rows.keys()
records=[]
for i,y in enumerate([2021,2022]):
    p=pages[i];assert f'Table S{i+1}' in p and str(y) in p
    rows={}
    for l in p.splitlines():
        if re.match(r'^\s*TUT\w+',l):
            k,*v=l.split();assert len(v)==11 and set(v)<={'X','✓','ND'}
            assert k not in rows;rows[k]=v
    check_strains(rows)
    for k,v in rows.items():
        for sp,x in zip(species,v):records.append(dict(year=y,species=sp,strain=k,origin=sorigin[k],binary_code=x,nod_binary={'✓':1,'X':0,'ND':None}[x],binary_page=i+1))
D=pd.DataFrame(records)
# S3/S4 yield independent numerical nodule counts, with a different column order.
blocks=[
(2,2021,[0,2,1,3,4]),(3,2021,[6,10,5,8,7]),
(4,2022,[0,2,1,3,4]),(5,2022,[10,5,8,7])]
nums=[]
for p,y,idx in blocks:
    text=pages[p];assert f'Table S{3 if y==2021 else 4}' in text
    rows={}
    for l in text.splitlines():
        m=re.match(r'^\s*(TUT\w+)\s',l)
        if not m:continue
        k=m.group(1);v=re.findall(r'([\d.]+)\s*±\s*([\d.]+)',l)
        assert len(v)==2*len(idx),(p,k,v)
        assert k not in rows;rows[k]=v
    check_strains(rows)
    for k,v in rows.items():
        for q,spidx in enumerate(idx):
            n,se=map(float,v[2*q]);mass,mse=map(float,v[2*q+1])
            nums.append(dict(year=y,species=species[spidx],strain=k,nodule_mean=n,nodule_se=se,nodule_mass_mean=mass,nodule_mass_se=mse,count_page=p+1))
D=D.merge(pd.DataFrame(nums),on=['year','species','strain'],how='left',validate='one_to_one')
D['nod_count']=D.nodule_mean.gt(0).where(D.nodule_mean.notna()).astype('Float64')
D['nod_disagreement']=D.nod_count.notna()&D.nod_binary.notna()&D.nod_count.ne(D.nod_binary).fillna(False)
D['nod_confirmed']=D.nod_binary.where(D.nod_count.notna()&~D.nod_disagreement)
# Article Table 1/2: quantitative treatment means. Empty host cells repeat last host.
common={'cowpea':0,'bambara groundnut':2,'kersting’s groundnut':1,'common bean':3,'soybean':4,'winged bean':6,'velvet bean':10,'jack bean':5,'pigeonpea':8,'mungbean':7}
def tx(x):return ' '.join(''.join(x.itertext()).split())
def numeric(x):
    if x=='103.10. ± 0.88 c':x='103.10 ± 0.88 c' # literal extra punctuation in source
    if x in ('','ND','N/A','-'):return None,None
    m=re.match(r'^([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)',x)
    if not m:raise ValueError(x)
    return tuple(map(float,m.groups()))
root=etree.fromstring(xml.read_bytes(),parser=etree.XMLParser(resolve_entities=False,no_network=True))
T=[];C=[]
for y,k in [(2021,1),(2022,2)]:
    table=root.xpath(f"//*[@id='microorganisms-13-02463-t00{k}']")[0]
    host=None
    for row in table.xpath(".//*[local-name()='tr']")[2:]:
        z=[tx(x) for x in row.xpath("./*[local-name()='td' or local-name()='th']")]
        assert len(z)==7,z
        h,t,*v=z
        if h:
            match=[i for name,i in common.items() if h.casefold().startswith(name)]
            assert len(match)==1,h;host=species[match[0]]
        assert host is not None
        if t not in strains and t!='NITRATE':continue
        a1=numeric(v[0]);a2=numeric(v[3]);a3=numeric(v[4])
        if t=='NITRATE':C.append(dict(year=y,species=host,nitrate_shoot_dm=a1[0]));continue
        T.append(dict(year=y,species=host,strain=t,shoot_dm=a1[0],shoot_dm_se=a1[1],estimated_n_gain_mg=a2[0],estimated_n_gain_se=a2[1],rse_reported=a3[0],rse_se=a3[1]))
D=D.merge(pd.DataFrame(T),on=['year','species','strain'],how='left',validate='one_to_one')
D=D.merge(pd.DataFrame(C),on=['year','species'],how='left',validate='many_to_one')
D['rse_calculated']=100*D.shoot_dm/D.nitrate_shoot_dm
# Rounding allowance of two percentage points; keep disagreements visible; conservative exclusion.
D['rse_disagreement']=(D.rse_reported-D.rse_calculated).abs().gt(2)&D.rse_reported.notna()&D.rse_calculated.notna()
D['rse_valid']=D.rse_reported.where(D.rse_calculated.notna()&~D.rse_disagreement)
D['quantitative_nod_conflict']=D.shoot_dm.notna()&D.nod_confirmed.eq(0)
D['genus']=D.species.str.split().str[0]
D['homologous_species']=D.origin.eq(D.species)
D.to_csv(out/'ASSAYS.csv',index=False)
assert len(D)==330 and not D.duplicated(['year','species','strain']).any()
results=[];pairrows=[];breadth=[]
for y,Q in D.groupby('year'):
    npos=Q[Q.nod_confirmed.eq(1)]
    r=npos[npos.rse_valid.notna()];raw=npos[npos.rse_reported.notna()]
    ng=npos[npos.estimated_n_gain_mg.notna()]
    # Functional sharing conditional on joint confirmed nodulation.
    # All pair-strain records are descriptives with dependent pairs, no p-values.
    for st,G in Q.groupby('strain'):
        for i,j in itertools.combinations(range(len(G)),2):
            u,v=G.iloc[i],G.iloc[j]
            if u.genus==v.genus:continue
            if pd.isna(u.nod_confirmed) or pd.isna(v.nod_confirmed):continue
            if u.nod_confirmed!=1 or v.nod_confirmed!=1:continue
            avail=pd.notna(u.rse_valid) and pd.notna(v.rse_valid)
            rawav=pd.notna(u.rse_reported) and pd.notna(v.rse_reported)
            nav=pd.notna(u.estimated_n_gain_mg) and pd.notna(v.estimated_n_gain_mg)
            pairrows.append(dict(year=int(y),strain=st,species1=u.species,species2=v.species,genus1=u.genus,genus2=v.genus,rse_observed=avail,both_rse80=bool(u.rse_valid>=80 and v.rse_valid>=80) if avail else None,rse_reported_observed=rawav,both_reported_rse80=bool(u.rse_reported>=80 and v.rse_reported>=80) if rawav else None,n_gain_observed=nav,both_positive_n_gain=bool(u.estimated_n_gain_mg>0 and v.estimated_n_gain_mg>0) if nav else None))
        # Identical support for nodulation and growth effects, plus bounds when RSE unknown.
        p=G[G.nod_confirmed.eq(1)];verified=p[p.rse_valid.notna()]
        breadth.append(dict(year=int(y),strain=st,confirmed_host_species=int(G.nod_confirmed.notna().sum()),nodulating_species=len(p),rse_known_nodulating_species=len(verified),high_rse_species=int(verified.rse_valid.ge(80).sum()),max_high_rse_species=int(verified.rse_valid.ge(80).sum()+p.rse_valid.isna().sum())))
    pp=pd.DataFrame(pairrows);pp=pp[pp.year.eq(y)]
    a1=int(pp.rse_observed.sum());b1=int(pp.both_rse80.eq(True).sum())
    a2=int(pp.rse_reported_observed.sum());b2=int(pp.both_reported_rse80.eq(True).sum())
    a3=int(pp.n_gain_observed.sum());b3=int(pp.both_positive_n_gain.eq(True).sum())
    results.append(dict(year=int(y),assayed_binary=int(Q.nod_binary.notna().sum()),binary_nod_positive=int(Q.nod_binary.eq(1).sum()),nod_disagreement=int(Q.nod_disagreement.sum()),confirmed_nodulation_known=int(Q.nod_confirmed.notna().sum()),confirmed_nod_positive=len(npos),quantitative_nod_conflict=int(Q.quantitative_nod_conflict.sum()),rse_formula_disagreements=int(Q.rse_disagreement.sum()),rse_valid_nod_positive=len(r),rse80_valid=int(r.rse_valid.ge(80).sum()),rse_reported_nod_positive=len(raw),rse80_reported=int(raw.rse_reported.ge(80).sum()),estimated_n_gain_observed=len(ng),estimated_n_gain_positive=int(ng.estimated_n_gain_mg.gt(0).sum()),joint_nod_cross_genus_pair_strain=len(pp),joint_rse_valid=a1,both_rse80_valid=b1,both_rse80_lower_bound_all_joint=b1/len(pp),both_rse80_upper_bound_all_joint=(b1+len(pp)-a1)/len(pp),joint_rse_reported=a2,both_rse80_reported=b2,joint_n_gain=a3,both_positive_n_gain=b3,distinct_genus_total=int(Q.genus.nunique()),distinct_genus_confirmed_nod=int(npos.genus.nunique())))
pd.DataFrame(pairrows).to_csv(out/'SHARED_ASSAYS.csv',index=False);pd.DataFrame(breadth).to_csv(out/'STRAIN_BREADTH.csv',index=False)
report={'source':'doi:10.3390/microorganisms13112463','treatment_rows':len(D),'years':results,'status':'descriptive_mechanism_only','v107_score_test':'support_stop: fewer than 10 plant genera in whole panel, and not island evidence','note':'Different cultivars by year; nodulation requires S1/S2 and S3/S4 agreement, only measured RSE matching nitrate ratio within 2 percentage points. N-fixed is author-estimated shoot N gain vs uninoculated, not direct isotope-derived fixation rate. No imputed outcomes or independent-pair p-values.'}
(out/'RESULT.json').write_text(json.dumps(report,indent=2))
print("V112_MSIZA",json.dumps(report))
print("NOD_DISAGREEMENTS",D.loc[D.nod_disagreement,['year','species','strain','nod_binary','nod_count']].to_dict('records'))
