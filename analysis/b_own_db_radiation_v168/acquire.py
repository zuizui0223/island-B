"""Retrieve public original quantified breeding-system dataset; no owner data uploaded."""
import pathlib,requests,zipfile,io,hashlib,json,concurrent.futures,tarfile,xml.etree.ElementTree as ET
OUT=pathlib.Path('v168-public');OUT.mkdir(exist_ok=True)
URLS={
 'europepmc':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5095580/supplementaryFiles',
 'springer2':'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fncomms13313/MediaObjects/41467_2016_BFncomms13313_MOESM2_ESM.xlsx',
 'springer3':'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fncomms13313/MediaObjects/41467_2016_BFncomms13313_MOESM3_ESM.xlsx',
 'springer_old':'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fncomms13313/MediaObjects/ncomms13313-s2.xlsx',
 'pmc_open':'https://pmc.ncbi.nlm.nih.gov/articles/instance/5095580/bin/ncomms13313-s2.xlsx',
}
def get(n,u):
    d={'name':n,'url':u}
    try:
        r=requests.get(u,timeout=60);r.raise_for_status();b=r.content
        assert zipfile.is_zipfile(io.BytesIO(b)), 'not a zip/xlsx'
        z=zipfile.ZipFile(io.BytesIO(b));entries=z.namelist()
        assert any(x.endswith(('.xlsx','.xls','.csv','.txt')) for x in entries) or '[Content_Types].xml' in entries
        p=OUT/(n+('.xlsx' if '[Content_Types].xml' in entries else '.zip'));p.write_bytes(b)
        return {**d,'status':'acquired','filename':p.name,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'members':entries[:100]}
    except Exception as e:return {**d,'status':'failed','error':repr(e)[:200]}
def figshare():
    try:
        r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':'Plants capable of selfing are more likely to become naturalized','limit':20},timeout=45);r.raise_for_status()
        out=[]
        for a in r.json():
            if 'Plants capable of selfing are more likely to become naturalized'.lower() not in a.get('title','').lower():continue
            t=requests.get('https://api.figshare.com/v2/articles/'+str(a['id']),timeout=30);t.raise_for_status()
            for f in t.json().get('files',[]):
                if f['name'].lower().endswith(('.xlsx','.zip')):out.append(get('figshare_'+str(f['id']),f['downloadUrl']))
        return out
    except Exception as e:return [{'name':'figshare_search','status':'failed','error':repr(e)[:250]}]
def pmc_package():
    # Public NCBI open access subset (no authentication, no restricted download).
    a=[]
    try:
        r=requests.get('https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi',params={'id':'PMC5095580'},timeout=40);r.raise_for_status()
        for node in ET.fromstring(r.content).iter('link'):
            url=node.attrib.get('href','')
            if node.attrib.get('format')!='tgz' or not url.startswith('ftp://ftp.ncbi.nlm.nih.gov/pub/pmc/'):continue
            url=url.replace('ftp://','https://',1)
            z=requests.get(url,timeout=90);z.raise_for_status()
            with tarfile.open(fileobj=io.BytesIO(z.content),mode='r:gz') as arc:
                for f in arc.getmembers():
                    if f.isfile() and f.name.lower().endswith(('.xlsx','.xls','.csv')):
                        b=arc.extractfile(f).read();p=OUT/('oa_'+pathlib.Path(f.name).name);p.write_bytes(b)
                        a.append({'name':'PMC_OA_package','status':'acquired','url':url,'filename':p.name,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)})
    except Exception as e:a.append({'name':'PMC_OA_package','status':'failed','error':repr(e)[:250]})
    return a
def pmc_s3():
    a=[]
    for prefix in ['oa_comm/PMC5095580','oa_noncomm/PMC5095580','PMC5095580']:
        try:
            root='https://pmc-oa-opendata.s3.amazonaws.com/'
            r=requests.get(root,params={'list-type':'2','prefix':prefix},timeout=35);r.raise_for_status()
            doc=ET.fromstring(r.content)
            for node in doc.iter():
                if not node.tag.endswith('}Key') or not node.text.lower().endswith(('.xlsx','.zip')):continue
                a.append(get('s3_'+pathlib.Path(node.text).stem,root+node.text))
        except Exception as e:a.append({'name':'PMC_S3','prefix':prefix,'status':'failed','error':repr(e)[:250]})
    return a
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    fs=[ex.submit(get,n,u) for n,u in URLS.items()];fg=ex.submit(figshare);oa=ex.submit(pmc_package);s3=ex.submit(pmc_s3)
    rec=[f.result() for f in fs]+fg.result()+oa.result()+s3.result()
(OUT/'receipt.json').write_text(json.dumps(rec,indent=2))
print(json.dumps(rec,indent=2))
