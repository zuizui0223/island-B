"""Original 2016 public supplement (NCBI OA S3); fruit and seed endpoints separate."""
import argparse,pathlib,zipfile,io,json,hashlib,sys
import pandas as pd,numpy as np
from scipy.stats import spearmanr
from breeding_sources import rodger,context,source_curated,AUTO,K
PIN='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
def main(p):
    with zipfile.ZipFile(p/'v168-breeding-source.zip') as z:
        receipt=json.loads(z.read('receipt.json'));x=z.read('s3_ncomms13313-s2.xlsx')
    assert hashlib.sha256(x).hexdigest()==PIN
    d=pd.read_excel(io.BytesIO(x),sheet_name='Razanajatovo_etal_data')
    d['species']=d.Species.str.replace('_',' ',regex=False).str.strip()
    assert d.species.nunique()==1752
    n=pd.read_csv(p/'v161_carrier'/'native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier'/'known.csv.gz',dtype={'island_id':str})[K].drop_duplicates().reset_index(drop=True)
    dest=p/'v168_context';dest.mkdir(exist_ok=True)
    rd,_=rodger(p);rd['r_rodger']=rd[AUTO].rank(method='average',pct=True)
    cure,_=source_curated(p)
    rec={'source_pin':PIN,'acquired_receipt':[x for x in receipt if x.get('status')=='acquired'],'original_species':int(d.species.nunique()),'original_rows':len(d),'original_source_keys':int(d.Data_source.nunique()),'status':'original public supplement verified; no experimental geography field; projections are not local measurements','contexts':{},'endpoint_audit':{}}
    fs=None;sfl=None
    for col,label in [('Autofertility_index_FS','FS'),('Autofertility_index_SFL','SFL')]:
        d[col]=pd.to_numeric(d[col],errors='coerce')
        orig=d.dropna(subset=[col,'Data_source','species']).copy()
        assert orig[col].between(0,1).all()
        v='af_original_'+label
        q=orig.groupby(['species','Data_source'],as_index=False)[col].median().groupby('species',as_index=False)[col].median().rename(columns={col:v})
        if label=='FS':fs=q.copy()
        else:sfl=q.copy()
        a=q.merge(rd,on='species',validate='one_to_one')
        rec['endpoint_audit'][label]={'measurements':len(orig),'species':len(q),'source_keys':int(orig.Data_source.nunique()),'overlap_rodger':len(a),'spearman_rodger':float(spearmanr(a[v],a[AUTO]).statistic) if len(a)>2 else None}
        z,zz=context(n,k,q,v,'original_'+label)
        z.to_csv(dest/('original_AF_'+label+'.csv.gz'),index=False);rec['contexts']['original_AF_'+label]=zz
    # Primary expanded source-relative rank union: AF fruit set vs Rodger bagged/open.
    # Seed endpoint kept separate as a sensitivity rather than pooled.
    fs['r_AF']=fs.af_original_FS.rank(method='average',pct=True)
    q=fs.merge(rd,on='species',how='outer',validate='one_to_one')
    q['assurance_rank_original']=q[['r_AF','r_rodger']].mean(axis=1)
    q['AF_supplied']=q.r_AF.notna().astype(float);q['both_supplied']=(q.r_AF.notna()&q.r_rodger.notna()).astype(float)
    z,zz=context(n,k,q,'assurance_rank_original','rank_original',['AF_supplied','both_supplied'])
    z.to_csv(dest/'rank_union_original.csv.gz',index=False);rec['contexts']['rank_union_original']=zz;rec['union_species']=len(q)
    # Both original endpoints. Rank separately; average AF endpoints first
    # so the 2016 study never gets twice the weight of Rodger.
    sfl['r_SFL']=sfl.af_original_SFL.rank(method='average',pct=True)
    ab=fs.merge(sfl,on='species',how='outer',validate='one_to_one')
    ab['r_AF_combined']=ab[['r_AF','r_SFL']].mean(axis=1)
    allq=ab.merge(rd,on='species',how='outer',validate='one_to_one')
    allq['assurance_rank_all']=allq[['r_AF_combined','r_rodger']].mean(axis=1)
    allq['AF_supplied']=allq.r_AF_combined.notna().astype(float)
    allq['both_supplied']=(allq.r_AF_combined.notna()&allq.r_rodger.notna()).astype(float)
    allq['SFL_supplied']=allq.r_SFL.notna().astype(float)
    z,zz=context(n,k,allq,'assurance_rank_all','rank_all',['AF_supplied','both_supplied','SFL_supplied'])
    z.to_csv(dest/'rank_union_all_endpoints.csv.gz',index=False)
    rec['contexts']['rank_union_all_endpoints']=zz;rec['all_endpoint_union_species']=len(allq)
    rec['all_endpoint_definition']='equal source rank averages; AF fruit and seed endpoint percentiles averaged first within 2016 source; no raw ratios pooled'
    c=fs.merge(cure,on='species')
    rec['curated_overlap_FS']={'species':len(c),'spearman':float(spearmanr(c.af_original_FS,c.af_index).statistic)}
    (dest/'original_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
