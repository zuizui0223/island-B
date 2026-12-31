"""Pinned independent NHM OCR flora descriptions. Separate source and augmented sensitivity."""
import argparse,hashlib,json,pathlib,re,sys
import numpy as np,pandas as pd
from carrier import readmaster,floral,diff
COLOR={'white':'white','whitish':'white','cream':'white','creamy':'white','yellow':'yellow_orange','yellowish':'yellow_orange','orange':'yellow_orange','orange-yellow':'yellow_orange','yellow-orange':'yellow_orange','purple':'blue_purple','purplish':'blue_purple','blue':'blue_purple','bluish':'blue_purple','violet':'blue_purple','lavender':'blue_purple','blue-purple':'blue_purple','red':'red_pink','reddish':'red_pink','pink':'red_pink','pinkish':'red_pink','rose':'red_pink','crimson':'red_pink','green':'green_brown_inconspicuous','greenish':'green_brown_inconspicuous','brown':'green_brown_inconspicuous','brownish':'green_brown_inconspicuous'}
FORM={'campanulate':'bell_campanulate','tubular':'tubular','urceolate':'urn_urceolate','rotate':'open_radial','infundibuliform':'funnel_trumpet','bilabiate':'bilabiate','salverform':'salverform'}
SYM={'actinomorphic':'actinomorphic','zygomorphic':'zygomorphic','bilateral':'zygomorphic','asymmetric':'asymmetric'}
ORI={'erect':'erect','upright':'erect','pendulous':'pendulous','horizontal':'horizontal'}
def cat(x,mp):
    if not isinstance(x,str):return None
    a=[k.strip().lower() for k in x.split(',')]
    return tuple(sorted({mp[k] for k in a})) if a and all(k in mp for k in a) else None
def val(x):
    m=re.fullmatch(r'([0-9]+(?:\.[0-9]+)?) cm',str(x).strip())
    return float(m.group(1)) if m and 0<float(m.group(1))<=100 else np.nan
def main(p):
    s=p/'v176_sources/nhm';assert (s/'source_commit.txt').read_text().strip()=='4843c22bb2fc91018d9828dcddebf067c83b1097'
    for row in (s/'sha256.txt').read_text().splitlines():
        h,n=row.split('  ',1)
        if n.endswith('sha256.txt'):continue # redirection file itself may appear; not source input
        assert hashlib.sha256((s/pathlib.Path(n).relative_to('floral-original')).read_bytes()).hexdigest()==h
    na,e=readmaster(p);native=set(na.species);F,_=floral(p,e,na)
    a=[];counts={}
    for f in sorted((s/'ocr-traits').glob('*.csv')):
        if f.name.startswith('combined'):continue
        d=pd.read_csv(f,low_memory=False);counts[f.name]={'rows':len(d),'exact_native_rows':int(d.taxon.isin(native).sum())};d=d[d.taxon.isin(native)&d.wfo.notna()&d.source.notna()].copy()
        # Original binomials exact matched only. Source-level morphology and
        # measured-size descriptions are OCR/NLP extracts, not verified specimens.
        d['color']=[next((x for x in [cat(c,COLOR),cat(f,COLOR),cat(p,COLOR)] if x is not None),None) for c,f,p in zip(d['corolla colour'],d['flower colour'],d['petal colour'])]
        d['form']=d['flower shape'].map(lambda x:cat(x,FORM));d['symmetry']=d['flower symmetry'].map(lambda x:cat(x,SYM));d['orientation']=d['flower orientation'].map(lambda x:cat(x,ORI))
        for k,c in [('corolla_length','corolla tube'),('petal_width','petal')]:
            m='length' if k=='corolla_length' else 'width'
            lo=d[f'{c} min. {m} [cm]'].map(val);hi=d[f'{c} max. {m} [cm]'].map(val);ok=lo.notna()&hi.notna()&hi.ge(lo)
            d[k]=np.where(ok,(np.log(lo)+np.log(hi))/2,np.nan)
        a.append(d[['taxon','source','color','form','symmetry','orientation','corolla_length','petal_width']])
    d=pd.concat(a,ignore_index=True)
    D={};rec={}
    for k in ['color','form','symmetry','orientation']:
        q=d[['taxon','source',k]].dropna().drop_duplicates()
        t=q.groupby(['taxon','source'])[k].agg(lambda x:x.iloc[0] if len(set(x))==1 else None).dropna()
        u=t.groupby(level=0).agg(lambda x:x.iloc[0] if len(set(x))==1 else None).dropna();D[k+'_nhm']=u.to_dict()
        orig=F.get(k,{})
        D[k+'_augmented']={**u.to_dict(),**orig};common=set(u.index)&set(orig)
        rec[k]={'native_NHM_species':len(u),'prior_species':len(set(orig)&native),'novel_native_species':len(set(u.index)-set(orig)),'shared_species':len(common),'shared_disjoint_category_sets':sum(not(set(u[k])&set(orig[k])) for k in common)}
    for k in ['corolla_length','petal_width']:
        t=d.dropna(subset=[k]).groupby(['taxon','source'])[k].median()
        u=t.groupby(level=0).median();spread=t.groupby(level=0).agg(lambda x:x.max()-x.min());u=u[spread.le(np.log(4))]
        D[k+'_nhm']=u.to_dict();rec[k]={'native_NHM_species':len(u),'original_source_disagreement_over_4fold_excluded':int(spread.gt(np.log(4)).sum())}
    q=pd.read_csv(p/'v176_pairs.csv.gz')
    for k,m in D.items():
        def distance(x):
            a,b=x.split('|')
            if a not in m or b not in m:return np.nan
            if k.startswith(('corolla_length','petal_width')):return abs(m[a]-m[b])
            return diff(set(m[a]),set(m[b]))
        q['flower_'+k]=q.pair_key.map(distance)
    q.to_csv(p/'v176_pairs.csv.gz',index=False)
    receipt=json.loads((p/'v176_receipt.json').read_text());receipt['NHM']={'source_commit':'4843c22bb2fc91018d9828dcddebf067c83b1097','source_acquisition_run':52885600744,'source_records':counts,'trait_audit':rec,'scope':'NHM text-extracted flora description; exact source taxon matches plus nonmissing WFO ID, not verified experimental measurement; original direct data take precedence in augmented sensitivity; uncertain/unknown tokens excluded.'}
    for prot,z in q.groupby('protocol'):
        for k in D:
            x='flower_'+k;w=z[z[x].notna()];receipt['panels'][prot]['axes'][x]={'rows':len(w),'disjoint':int(w.disjoint.sum()),'regions':w.region.nunique(),'unique_pairs':w.pair_key.nunique()}
    (p/'v176_receipt.json').write_text(json.dumps(receipt,indent=2));print('NHM',json.dumps(rec),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
