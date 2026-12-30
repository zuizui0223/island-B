"""Pinned original sources: acquire public records only, no private roster."""
import pathlib,sys,hashlib,concurrent.futures as cf,json,requests,zipfile,io
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v164'))
import acquire as v164
v164.OUT=pathlib.Path('v165-public')
ZEN={'fontaine_metadata':6630184,'canterbury':15429172,'webber':7618753,
     'serapias':11004179,'orchid_fitness':7826601,'life4':15363483,
     'orchid_global':14601785}
# Publisher-hosted/original archived supplements. Try independent publisher/CDN routes,
# but accept only the actual requested spreadsheet/zip/PDF, never an HTML challenge.
DIRECT={
'galapagos_chamorro':[('galapagos.xlsx','https://pmc.ncbi.nlm.nih.gov/articles/instance/3489146/bin/supp_mcs132_mcs132supp.xlsx'),('galapagos.zip','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3489146/supplementaryFiles')],
'psychotria':[('psychotria.xlsx','https://pmc.ncbi.nlm.nih.gov/articles/instance/8590391/bin/peerj-09-12318-s008.xlsx'),('psychotria.xlsx','https://cdn.peerj.com/articles/12318/supp-8.xlsx')],
'echium_thesis':[('thesis.pdf','https://www.tesisenred.net/bitstream/handle/10803/671456/tjje1de1.pdf?isAllowed=y&sequence=1')],
'galapagos_bird':[('supplement.pdf','https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fncomms7376/MediaObjects/41467_2015_BFncomms7376_MOESM1_ESM.pdf'),('bird.zip','https://www.ebi.ac.uk/europepmc/webservices/rest/MED/25757227/supplementaryFiles')],
}
def direct(n,urls):
    dest=v164.OUT/n;dest.mkdir(exist_ok=True,parents=True)
    rec={'source':n,'status':'not_acquired','files':[],'failures':[]}
    for name,url in urls:
        try:
            b=v164.get(url).content
            if name.endswith('.pdf'):assert b.startswith(b'%PDF')
            else:assert zipfile.is_zipfile(io.BytesIO(b))
            (dest/name).write_bytes(b)
            rec['files'].append({'name':name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':url})
            rec['status']='acquired';break
        except Exception as e:rec['failures'].append({'name':name,'url':url,'error':repr(e)[:250]})
    return rec
def main():
    v164.OUT.mkdir(exist_ok=True)
    with cf.ThreadPoolExecutor(max_workers=7) as ex:
        fs=[ex.submit(v164.acquire,n,('zen',i)) for n,i in ZEN.items()]+[ex.submit(direct,n,u) for n,u in DIRECT.items()]
        rec=[f.result() for f in fs]
    (v164.OUT/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps([{k:x[k] for k in ['source','status','failures']}|{'files':len(x['files'])} for x in rec],indent=2))
    assert any(x['status']=='acquired' for x in rec)
if __name__=='__main__':main()
