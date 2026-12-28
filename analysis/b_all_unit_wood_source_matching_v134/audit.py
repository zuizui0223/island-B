"""v134 all-unit coverage; source-list positives only, never treat nonlisting as negative."""
import argparse, hashlib, importlib.util, io, json, re, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import pyreadr
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_dated_wood_origin_v120'))
from prepare import build,canon
from run import decompose

def mod121():
    spec=importlib.util.spec_from_file_location('v121wood',ROOT/'b_expanded_dated_wood_v121'/'run.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def freeze(d,out):
    # All pre-existing geographic units; no tree, coverage, or literature gate.
    w=d['d'];nu=w.groupby('sp').k.nunique()
    s=w[w.k.isin(d['s'].u.unique())&~w.cont][['k','sp']].drop_duplicates().rename(columns={'k':'u'})
    s['end']=s.sp.map(nu).eq(1)
    rosters={'GIFT':d['s'][['u','sp','end']].drop_duplicates(),'WCVP':s}
    digest={}
    for label,a in rosters.items():
        a=a.sort_values(['u','sp']); assert not a.duplicated(['u','sp']).any()
        digest[label]={'units':sorted(a.u.unique()),'n':len(a),'sha256':hashlib.sha256(a.to_csv(index=False).encode()).hexdigest()}
        x=a[a.sp.map(d['K']).fillna(False)&a.end&a.sp.map(d['wd']).eq(1)].copy()
        x['genus']=x.sp.map(d['q'].genus);x['family']=x.sp.map(d['q'].family)
        x.groupby(['u','family','genus']).size().rename('n').reset_index().to_csv(out/f'{label}_FROZEN_GENERA.csv',index=False)
    (out/'ALL_UNIT_FREEZE.json').write_text(json.dumps(digest,indent=2))
    print('ALL_UNIT_FREEZE',json.dumps(digest),flush=True)
    return rosters

def resolve(names,q,aliases):
    n=names.map(canon);n=n.where(n.str.count(' ').eq(1))
    exact=n.where(n.isin(q.index));a=n.map(aliases)
    return exact.combine_first(a).mask(exact.notna()&a.notna()&exact.ne(a))

def table_candidates(raw,label):
    try:
        x=pd.ExcelFile(io.BytesIO(raw))
        for sheet in x.sheet_names:
            t=pd.read_excel(x,sheet_name=sheet)
            if len(t)<100:
                continue
            print('S1_CANDIDATE',label,sheet,len(t),list(map(str,t.columns)),flush=True)
            yield t,label+':'+sheet
    except Exception as e:print('xlsx_read_error',label,str(e),flush=True)

def get_s1(out):
    # Exact paper's supplementary dataset S1; publisher archive and direct endpoints.
    base='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9478640'
    candidates=[]
    sources=[base+'/supplementaryFiles','https://pmc.ncbi.nlm.nih.gov/articles/instance/9478640/bin/pnas.2208629119.sd01.xlsx','https://www.pnas.org/doi/suppl/10.1073/pnas.2208629119/suppl_file/pnas.2208629119.sd01.xlsx']
    for url in sources:
        try:
            r=requests.get(url,timeout=(30,180),headers={'User-Agent':'research-data-reproduction/1.0'});r.raise_for_status()
            raw=r.content
            if not zipfile.is_zipfile(io.BytesIO(raw)):raise ValueError('not a ZIP/XLSX')
            z=zipfile.ZipFile(io.BytesIO(raw))
            if '[Content_Types].xml' in z.namelist():
                candidates.extend((t,label,hashlib.sha256(raw).hexdigest()) for t,label in table_candidates(raw,url))
            else:
                print('PMC_SUPPLEMENT_FILES',z.namelist(),flush=True)
                for name in z.namelist():
                    if re.search(r'(sd0?1|dataset[ _-]*s?1)(?:[._-]|$)',Path(name).name,re.I) and name.lower().endswith('.xlsx'):
                        b=z.read(name);candidates.extend((t,label,hashlib.sha256(b).hexdigest()) for t,label in table_candidates(b,name))
            if candidates:break
        except Exception as e:print('S1_ACQUIRE_ERROR',url,str(e),flush=True)
    return candidates

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','names','gbotb','archive','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    d=build(a);rosters=freeze(d,out)
    v=mod121();aliases=v.make_alias(next(iter(pyreadr.read_r(a.names).values())),d['q'])
    m,age,meta,_=v.model(a.gbotb,'GBOTB_synonym_ER',d,aliases)
    _,_,pri=decompose(d,m,age,'GBOTB_synonym_ER');print('PREVIOUS_TREE_UNITS',sorted(pri.unit),flush=True)
    z=zipfile.ZipFile(a.archive)
    coded=pd.read_excel(io.BytesIO(z.read('input/phylowood_insular_species_GIFT_coded.xlsx')))
    assert {'tax_name','geo_archipelago','GIFT_entity_ID','GIFT_entity_precision'}<=set(coded.columns)
    coded['sp']=resolve(coded.tax_name,d['q'],aliases)
    print('GIFT_CODED',len(coded),coded.sp.nunique(),'raw_names',coded.tax_name.nunique(),'geography',coded.geo_archipelago.value_counts().head(45).to_dict(),flush=True)
    dw=out.parent/'zizka_dw.rda';dw.write_bytes(z.read('input/dw.rda'))
    rda_candidates=[]
    try:
        for key,tab in pyreadr.read_r(str(dw)).items():
            print('DW_RDA',key,tab.shape,list(tab.columns),flush=True)
            print('DW_SAMPLE',tab.head(3).to_string(index=False),flush=True)
            if {'tax_name','geo_insularwoody'}<=set(tab.columns):
                flag=tab.geo_insularwoody.astype(str).str.strip().str.lower()
                if set(flag.dropna().unique()) <= {'true','false','1','0','nan','none','<na>'}:
                    t=tab[flag.isin(['true','1'])].copy()
                    rda_candidates.append((t,'Zenodo:input/dw.rda:'+str(key),hashlib.sha256(dw.read_bytes()).hexdigest()))
    except Exception as e:print('DW_RDA_READ_ERROR',str(e),flush=True)
    # Validate S1 as named publisher dataset against the coded species list; no inferred labels from other tables.
    candidates=get_s1(out);accepted=[];code_names=set(coded.tax_name.map(canon));coded_sp=set(coded.sp.dropna())
    for tab,label,sha in (candidates if candidates else rda_candidates):
        clean={str(c).strip().lower().replace(' ','_'):c for c in tab.columns}
        namecol=next((clean[k] for k in ('tax_name','species_name','species','taxon_name','taxon','scientific_name','species_names') if k in clean),None)
        # Names may be in a column with a different header: require substantial verified overlap, uniquely.
        if namecol is None:
            counts={c:tab[c].astype(str).map(canon).isin(code_names).sum() for c in tab.columns}
            valid=[c for c,n in counts.items() if n>=500]
            if len(valid)==1:namecol=valid[0]
        if namecol is None:continue
        raw=tab[namecol].dropna().map(canon);sp=resolve(tab[namecol],d['q'],aliases)
        n=raw.nunique();overlap=len(set(raw)&code_names)
        print('S1_VALIDATION',label,'namecol',str(namecol),'unique',n,'overlap',overlap,'resolved',sp.nunique(),flush=True)
        # Published article specifies 1097 species; modest tolerance for names and source spreadsheet formatting.
        if 1000<=n<=1200 and overlap>=700:
            accepted.append((tab,label,sha,namecol,sp,n,overlap))
    if len(accepted)>1 and len({x[2] for x in accepted})>1:raise RuntimeError('multiple qualifying S1 tables: manual review')
    if accepted:
        tab,label,sha,namecol,sp,n,overlap=accepted[0]
        print('PUBLISHED_IW_S1',label,sha,n,overlap,sp.nunique(),flush=True)
        s1=set(sp.dropna())
        (out/'S1_RECEIPT.json').write_text(json.dumps(dict(source=label,sha256=sha,raw_unique=n,overlap_coded=overlap,resolved_unique=len(s1),columns=list(map(str,tab.columns)),name_column=str(namecol)),indent=2))
        # The external sheet lists IW species; geographical origin on this destination is NOT established by membership.
    else:
        print('S1_SUPPORT_STOP: unable to validate exact published species list; coded archive membership only',flush=True);s1=None
    rows=[];detail=[]
    for panel,a0 in rosters.items():
        a=a0.copy();a=a[a.sp.map(d['K']).fillna(False)]
        a['wood']=a.sp.map(d['wd']);a['tree_p']=a.sp.map(m)
        a['class']=np.select([a.tree_p.ge(.8),a.tree_p.le(.2),a.tree_p.notna()],['tree_woody','tree_herb','tree_ambiguous'],default='tree_unmatched')
        a['coded_on_island_list']=a.sp.isin(coded_sp)
        a['published_iw_list']=a.sp.isin(s1) if s1 is not None else pd.NA
        for (u,end),q in a.groupby(['u','end']):
            w=q[q.wood.eq(1)]
            n=len(w);k=int(w.published_iw_list.sum()) if s1 is not None else None
            row=dict(panel=panel,unit=u,stage='endemic' if end else 'native_nonendemic',all_species=len(q),known_growth_form=int(q.wood.notna().sum()),wood=n,tree_matched=int(w.tree_p.notna().sum()),tree_herb=int(w['class'].eq('tree_herb').sum()),tree_woody=int(w['class'].eq('tree_woody').sum()),coded_list=int(w.coded_on_island_list.sum()),iw_list=k,iw_fraction_listed=(k/n if n and k is not None else None),unlisted_origin_unresolved=(n-k if k is not None else None))
            if s1 is not None:
                for c,g in w.groupby('class'):detail.append(dict(panel=panel,unit=u,stage=row['stage'],tree_class=c,wood=len(g),iw_list=int(g.published_iw_list.sum())))
            rows.append(row)
    R=pd.DataFrame(rows);R.to_csv(out/'ALL_UNIT_COVERAGE.csv',index=False)
    pd.DataFrame(detail).to_csv(out/'TREE_VS_PUBLISHED_IW.csv',index=False)
    print(R[R.stage.eq('endemic')].to_string(index=False),flush=True)
    print('NOT_ORIGIN_CLASSIFICATION: list membership does not establish site of transition; missing not ancestral wood',flush=True)
if __name__=='__main__':main()
