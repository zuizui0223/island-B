"""v76: exact roster, body-size, and pair overlap audit; no island regression."""
import argparse, hashlib, importlib.util, io, json, re, sys, zipfile
from pathlib import Path
import numpy as np,pandas as pd,requests
root=Path(__file__).resolve().parents[1]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
v73=module('v73',root/'b_tropical_bee_coverage_v73'/'run.py')
v74=module('v74',Path(__file__).parent/'specimen.py')
FAMILIES={'andrenidae','apidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'}
ZIP_MD5='8006a3d10d867916527a59c638851b56'
MEMBER='LEAP-USPRP-ATLANTIC-FLOWER-INVERTEBRATES-INTERACTIONS-3ed857b/AtlanticForestInvertFloInteractionData_2022-07.csv'
def normalize(s):return v73.norm(s).fillna('')
def construct(d,mapping,pools):
    required={'plant_family','plant_species_complete_name','invertebrate_family','invertebrate_species_complete_name','latitude_y','longitude_x','ordemdb','reference_citation','site_name_id','invertebrate_behavior','data_interaction_type','number_interactions','record_id'}
    assert required.issubset(d.columns),sorted(required-set(d.columns))
    p=d.plant_species_complete_name.str.strip();b=d.invertebrate_species_complete_name.str.strip()
    lat=pd.to_numeric(d.latitude_y,errors='coerce');lon=pd.to_numeric(d.longitude_x,errors='coerce')
    geo=lat.between(-23.5,23.5)&lon.between(-180,180)&~(lat.eq(0)&lon.eq(0))
    leg=normalize(d.plant_family).isin(['fabaceae','leguminosae']);bee=normalize(d.invertebrate_family).isin(FAMILIES)
    exact=v73.binomial(p)&v73.binomial(b)
    allx=pd.DataFrame({'plant':normalize(p).map(mapping),'bee':normalize(b),'bee_family':normalize(d.invertebrate_family),'source':normalize(d.ordemdb),'reference':normalize(d.reference_citation),'site':normalize(d.site_name_id),'behavior':normalize(d.invertebrate_behavior),'interaction_type':normalize(d.data_interaction_type),'frequency_raw':normalize(d.number_interactions),'record':normalize(d.record_id)})
    q=allx[leg&bee&exact&geo].copy();roster=q[q.plant.isin(pools['regional_native'])].copy()
    flow={'all_records':len(d),'fabaceae_rows':int(leg.sum()),'fabaceae_bee_rows':int((leg&bee).sum()),'tropical_fabaceae_bee_rows':int((leg&bee&geo).sum()),'tropical_exact_species_rows':len(q),'matched_regional_roster_rows':len(roster),'unique_matched_record_ids':int(roster.record.nunique()),'matched_behavior_labels':roster.behavior.value_counts().to_dict(),'matched_interaction_type_labels':roster.interaction_type.value_counts().to_dict()}
    return roster,flow
def pairset(x):return set(zip(x.plant,x.bee))
def report(x,pools,traits,old):
    out={}
    for name,names in pools.items():
        a=x[x.plant.isin(names)];g=old[old.plant.isin(names)&old.kind.ne('other_or_unknown')];gt=g[g.geo.eq('tropical')];pa=pairset(a);pg=pairset(g);pt=pairset(gt)
        r={'all':v73.counts(a),'pair_overlap_global':len(pa&pg),'pair_overlap_tropical':len(pa&pt),'pairs_not_in_GloBI_explicit_global':len(pa-pg),'pairs_not_in_GloBI_explicit_tropical':len(pa-pt),'union_explicit_tropical_pairs':len(pa|pt),'exact_reference_label_overlap':int(len(set(a.reference)-{''} & (set(normalize(g.reference))-{''}))), 'trait_panels':{}}
        for label,tr in traits.items():
            m=v73.measured(a,tr);n=v73.measured(gt,tr)
            joined=pd.concat([m[['plant','bee','source','reference']],n[['plant','bee','source','reference']]])
            stats=v73.counts(m);stats['union_tropical']=v73.counts(joined);stats['new_exact_measured_pairs_vs_tropical_GloBI']=len(pairset(m)-pairset(n))
            stats['noBombus']=v73.counts(m[~m.bee.str.startswith('bombus ')])
            # Study-independence not established; count-only candidate screen remains exploratory.
            by=[]
            for genus,s in m.assign(genus=m.plant.str.split().str[0]).groupby('genus'):
                by.append({'genus':genus,'plants':int(s.plant.nunique()),'bees':int(s.bee.nunique()),'reference_labels':int(s.loc[s.reference.ne(''),'reference'].nunique()),'data_group_labels':int(s.loc[s.source.ne(''),'source'].nunique())})
            stats['count_screen_genera']=sum(z['plants']>=2 and z['bees']>=5 and z['data_group_labels']>=3 for z in by);stats['genus_counts']=by
            r['trait_panels'][label]=stats
        out[name]=r
    return out
def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','tree','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);tmp=a.out.parent
    mapping,pools=v73.load_rosters(a);assert list(map(len,pools.values()))==[2882,637,223]
    r=requests.get('https://zenodo.org/api/records/6968180',timeout=60);r.raise_for_status();z=r.json();f=next(f for f in z['files'] if f['checksum']=='md5:'+ZIP_MD5);assert f['size']==1164627
    p=tmp/'atlantic.zip';v73.retrieve(f['links']['self'],p,f['size'],ZIP_MD5)
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(io.BytesIO(z.read(MEMBER)),encoding='cp1252',dtype=str,keep_default_na=False)
    assert len(d)==18447,len(d)
    x,flow=construct(d,mapping,pools);print('V76_DIRECT_FLOW',json.dumps(flow),flush=True)
    r=requests.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);r.raise_for_status();f={i['name']:i for i in r.json()['files']}
    bp=tmp/'brazil.csv';sp=tmp/'specimens.csv'
    v74.download(f['Brazilian_bees_traits.csv'],bp,v74.TRAIT_MD5,230011);v74.download(f['Brazilian_bees_specimens_data.csv'],sp,v74.MD5,202003)
    br,_=v73.brazil(bp);pan,audit=v74.female_table(sp,bp)
    assert len(pan['female'])==257,len(pan['female']);fd,fa=v73.fd_traits(a.fd)
    traits={'brazil_unsexed':br,'brazil_female_caste_unknown':pan['female'][['family','mm']],'FD_female_worker':fd}
    r=requests.get('https://zenodo.org/api/records/18303036',timeout=60);r.raise_for_status();f=next(i for i in r.json()['files'] if i['key']=='GloBI_Curated.csv')
    assert f['size']==611932610 and f['checksum']=='md5:'+v73.GLOBI_MD5
    gp=tmp/'globi.csv';v73.retrieve(f['links']['self'],gp,f['size'],v73.GLOBI_MD5);old,oa=v73.read_records(gp,mapping,pools);assert oa['matches_published_rows']
    result={'source_md5':ZIP_MD5,'record_audit':flow,'coverage':report(x,pools,traits,old),'scope':'All Atlantic records retained under floral-interaction scope, not necessarily legitimate visits or effective pollination. Exact overlap of pairs is not proof of source independence; source labels and reference labels are not independent studies. No dependence scores or island regression. Frequency not pooled across sampling protocols.'}
    (a.out/'V76.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('V76_RESULT',json.dumps(result,allow_nan=False),flush=True)
def fixture():
    row=dict(plant_family='Fabaceae',plant_species_complete_name='Medicago sativa',invertebrate_family='Apidae',invertebrate_species_complete_name='Bombus terrestris',latitude_y='-10',longitude_x='-45',ordemdb='1',reference_citation='study',site_name_id='location',invertebrate_behavior='visit',data_interaction_type='binary',number_interactions='1',record_id='1')
    q,a=construct(pd.DataFrame([row,{**row,'latitude_y':'-30'},{**row,'invertebrate_family':'Vespidae'},{**row,'invertebrate_species_complete_name':'Bombus sp.'}]),{'medicago sativa':'Medicago sativa'},{'regional_native':{'Medicago sativa'}})
    assert len(q)==1 and a['tropical_exact_species_rows']==1
if __name__=='__main__':
    fixture()
    if '--self-test' not in sys.argv:main()
