"""Public-source-only acquisition. No owner flora or target species transmitted.
Query explicit visitation/pollination relationships, not co-occurrence.
Retain public source records in artifact; owner-side strict polygon/names join.
"""
import csv,io,json,pathlib,requests,hashlib,concurrent.futures as cf,time,re
P=pathlib.Path('b_v224_source');P.mkdir(exist_ok=True)
R=[]
def get(url,params=None,timeout=75):
    for attempt in range(2):
        try:
            r=requests.get(url,params=params,headers={'User-Agent':'IslandB-research-public-data'},timeout=(15,timeout))
            if r.status_code==429:
                time.sleep(max(20,min(120,int(r.headers.get('Retry-After','60')))));continue
            r.raise_for_status();return r
        except (requests.RequestException,ValueError) as e:
            if attempt:raise
            time.sleep(3)
    raise RuntimeError('request limit')
def save(name,r):
    f=P/name;f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(r.content)
    return dict(file=name,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest(),url=r.url)
# Public region bounds only; exact point-in-polygon assignment after retrieval.
BOX={
'Azores':(-32,36,-24,41),'CapeVerde':(-26,14,-22,18),'Tristan':(-14,-39,-11,-36),
'Galapagos':(-93,-2,-88,2),'CaribbeanWest':(-86,17,-74,24),'CaribbeanCentral':(-74,16,-64,21),'CaribbeanEast':(-64,10,-59,19),
'FrenchPolynesia':(-155,-24,-134,-6),'SamoaTonga':(-178,-23,-168,-12),'Cook':(-166,-23,-157,-8),
'RapaNui':(-110,-28,-108,-26),'Palau':(130,6,136,9),'MicronesiaWest':(137,6,148,12),'MicronesiaEast':(148,4,164,10),'Marshall':(164,4,173,12),
'OgasawaraIzu':(137,24,144,35),'Ryukyu':(122,23,132,32),'Taiwan':(119,21,123,26),'PhilippinesNorth':(117,12,125,22),'PhilippinesSouth':(117,4,128,12),
'Vanuatu':(165,-21,171,-12),'Solomons':(155,-13,164,-5),'Seychelles':(45,-11,57,-3),'Comoros':(42,-14,46,-10),'Socotra':(51,11,55,14),
'NewZealandNorth':(171,-42,180,-33),'NewZealandSouth':(165,-49,175,-42),
'Kerguelen':(68,-51,72,-47),'Chatham':(-178,-45,-175,-42),'NorfolkLordHowe':(158,-33,169,-27)
}
FIELDS=['source_taxon_name','source_taxon_path','source_taxon_external_id','interaction_type','target_taxon_name','target_taxon_path','target_taxon_external_id','latitude','longitude','study_citation','study_external_id','study_source_citation']
def globi(x):
    region,box=x;out=[]
    for rel in ['visitsFlowersOf','pollinates']:
        for skip in range(0,60000,10000):
            try:
                args=[('sourceTaxon','Animalia'),('targetTaxon','Plantae'),('interactionType',rel),('bbox',','.join(map(str,box))),('includeObservations','true'),('type','csv'),('limit',10000),('skip',skip)]+[('field',f) for f in FIELDS]
                r=get('https://api.globalbioticinteractions.org/interaction',args,75)
                rd=csv.DictReader(io.StringIO(r.text.lstrip("\ufeff")));d=list(rd)
                if not {"source_taxon_name","interaction_type","target_taxon_name","latitude","longitude"}.issubset(set(rd.fieldnames or [])):raise ValueError("unexpected header "+str(rd.fieldnames))
                d0=save(f'globi/{region}_{rel}_{skip}.csv',r);d0.update(rows=len(d),region=region,relation=rel,skip=skip,complete=len(d)<10000,ok=True);d0["columns"]=rd.fieldnames;out.append(d0)
                print('globi',region,rel,skip,len(d),flush=True)
                if len(d)<10000:break
                if skip and out[-2]['sha256']==d0['sha256']:raise ValueError('pagination repeated')
            except Exception as e:
                out.append(dict(region=region,relation=rel,skip=skip,ok=False,error=str(e)[:350]));break
    return out
def fields():
    rr=[]
    for term in ['flower','pollinat','floral','nectar','pollen']:
        try:
            r=get('https://api.inaturalist.org/v1/observation_fields',{'q':term,'per_page':200});z=r.json()
            d=save('inat_fields/'+term+'.json',r);d.update(total=z.get('total_results'),rows=len(z.get('results',[])),ok=True);rr.append(d)
        except Exception as e:rr.append(dict(term=term,ok=False,error=str(e)[:350]))
    return rr
def dryad(x):
    name,doi=x;out=[]
    try:
        u='https://datadryad.org/api/v2/datasets/doi%3A'+doi.replace('/','%2F')
        r=get(u);out.append(save(name+'/meta.json',r));m=r.json()
        path=m['_links']['stash:version']['href'];r=get('https://datadryad.org'+path+'/files');out.append(save(name+'/files.json',r));f=r.json()
        for z in f.get('_embedded',{}).get('stash:files',[]):
            n=z.get('path','data');u=z.get('_links',{}).get('stash:download',{}).get('href')
            if not u:continue
            if not u.startswith('http'):u='https://datadryad.org'+u
            try:r=get(u);out.append(save(name+'/'+pathlib.Path(n).name,r))
            except Exception as e:out.append(dict(file=n,ok=False,error=str(e)[:300]))
    except Exception as e:out.append(dict(name=name,ok=False,error=str(e)[:350]))
    return out
def literature():
    rr=[]
    # Geographic search independent of owner names; public article XML and tables.
    for island in ['Hawaii','New Caledonia','Canary Islands','Mascarene OR Mauritius OR Reunion','Fiji','Sao Tome OR Principe','Juan Fernandez','Saint Helena','Cocos Island']:
        q='('+island+') AND (pollination OR pollinator OR "flower visitor") AND OPEN_ACCESS:Y'
        try:
            r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',{'query':q,'format':'json','pageSize':100,'resultType':'core'})
            name=re.sub(r'[^a-zA-Z]+','_',island);d=save('epmc/'+name+'.json',r);d.update(hits=r.json().get('hitCount'),ok=True);rr.append(d)
        except Exception as e:rr.append(dict(island=island,ok=False,error=str(e)[:350]))
    return rr
def article():
    rr=[]
    for u in ['https://bsapubs.onlinelibrary.wiley.com/doi/pdf/10.3732/ajb.91.11.1814','https://onlinelibrary.wiley.com/doi/pdfdirect/10.3732/ajb.91.11.1814','https://bsapubs.onlinelibrary.wiley.com/doi/10.3732/ajb.91.11.1814']:
        try:
            r=get(u);n='nc/article.pdf' if r.content.startswith(b'%PDF') else 'nc/article.html';rr.append(save(n,r))
            if n.endswith('pdf'):break
        except Exception as e:rr.append(dict(url=u,ok=False,error=str(e)[:350]))
    return rr
def main():
    datasets={'hawaii2018':'10.5061/dryad.436c0','canary2014':'10.5061/dryad.76173','canary2017':'10.5061/dryad.c45cd','sardinia2025':'10.5061/dryad.t76hdr8bj','hawaii2021':'10.5061/dryad.02v6wwq40'}
    with cf.ThreadPoolExecutor(max_workers=8) as e:
        tasks=[e.submit(globi,x) for x in BOX.items()]
        for f in cf.as_completed(tasks):
            try:R.extend(f.result())
            except Exception as ex:R.append(dict(ok=False,error=str(ex)))
    (P/'receipt.json').write_text(json.dumps(R,indent=2));print('source receipt',len(R),'downloaded',sum('sha256' in x for x in R))
if __name__=='__main__':main()
