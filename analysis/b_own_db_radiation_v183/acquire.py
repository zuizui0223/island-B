"""Public data discovery: distinguish network metadata from measured edge records."""
import base64, hashlib, io, json, pathlib, re, urllib.parse, urllib.request, zipfile, concurrent.futures
P=pathlib.Path("acquired");P.mkdir(exist_ok=True); R={}
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"island-B reproducible research","Accept":"*/*"}),timeout=22) as f:
        return f.read()
def put(name,url,b):
    if b.lstrip()[:1]==b"<":raise ValueError("HTML not data")
    (P/name).write_bytes(b)
    R[name]={"url":url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def zeno(record,label):
    u=f"https://zenodo.org/api/records/{record}"
    d=json.loads(get(u));R[label+"_metadata"]={"title":d["metadata"]["title"],"doi":d.get("doi"),"files":[{k:f.get(k) for k in ["key","size","checksum"]} for f in d.get("files",[])]}
    for f in d.get("files",[]):
        n=f["key"]
        if f["size"]<=8000000 and re.search(r"\.(csv|tsv|xlsx|xls|zip|rds|rdata|json|txt|md)$",n,re.I):
            u=f["links"].get("content") or f["links"]["self"];b=get(u)
            if f.get("checksum","").startswith("md5:"):assert hashlib.md5(b).hexdigest()==f["checksum"][4:]
            put(label+"_"+pathlib.Path(n).name,u,b)
def mangal():
    api="https://mangal.io/api/v2/"
    def listing(endpoint,**kwargs):
        out=[];seen=set()
        for page in range(100):
            url=api+endpoint+"?"+urllib.parse.urlencode(dict(kwargs,limit=500,offset=len(out)))
            data=json.loads(get(url))
            if isinstance(data,dict):data=data.get("data",data.get("rows",[]))
            if not isinstance(data,list):raise ValueError("unexpected response")
            if not data:break
            ids={a["id"] for a in data}
            if ids&seen:raise ValueError("pagination returned duplicates")
            out+=data;seen|=ids
        else:raise ValueError("pagination bound")
        return out
    ds=listing("dataset",public="true");nw=listing("network",public="true")
    put("mangal_datasets.json",api+"dataset?public=true",json.dumps(ds,separators=(",",":")).encode())
    put("mangal_networks.json",api+"network?public=true",json.dumps(nw,separators=(",",":")).encode())
    def text(x):return " ".join(str(x.get(k,"")) for k in ["name","description"])
    island=re.compile("island|archipelago|isla|isle|azores|canar|madeira|galap|galáp|hawai|seychell|mauriti|amami|ryukyu|okinawa|new caledonia|new zealand|chilo[eé]|sicily|sardinia|crete|aegean|cyclad|corsica|tasmania|borneo|madagascar|japan|taiwan|puerto rico|jamaica|cuba|fiji|samoa|tonga|vanuatu|guam|mariana|caribbean|philippin|indonesia|solomon",re.I)
    poll=re.compile("pollinat|flower.vis|flower.insect|insect.flower|bee.plant|plant.bee|anthophil|hummingbird.flower|bird.flower|floral.vis",re.I)
    lookup={z["id"]:z for z in ds}
    cand=[n for n in nw if n.get("public") is True and n.get("geom") and poll.search(text(n)+" "+text(lookup.get(n.get("dataset_id"),{}))) and island.search(text(n)+" "+text(lookup.get(n.get("dataset_id"),{})))]
    R["mangal_screen"]={"datasets":len(ds),"networks":len(nw),"candidate_networks":len(cand),"download_bound":120}
    def one(n):
        i=n["id"]
        try:
            nodes=listing("node",network_id=i);edges=listing("interaction",network_id=i,public="true")
            assert all(z["network_id"]==i for z in nodes+edges)
            return {"network":n,"dataset":lookup.get(n["dataset_id"],{}),"nodes":[{"id":x["id"],"original_name":x.get("original_name"),"taxonomy":x.get("taxonomy")} for x in nodes],"edges":[{"node_from":z["node_from"],"node_to":z["node_to"],"type":z.get("type"),"method":z.get("method"),"value":z.get("value"),"attribute":z.get("attribute",{}).get("name") if z.get("attribute") else None} for z in edges if z.get("public") is True and z.get("type")=="mutualism" and isinstance(z.get("value"),(float,int)) and z["value"]>0]}
        except Exception as e:return {"network":n,"error":str(e)}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool: data=list(pool.map(one,cand[:120]))
    put("mangal_island_edges.json",api,json.dumps(data,separators=(",",":")).encode())
    R["mangal_screen"]["successful"]=sum("error" not in a for a in data)
# Public model metadata: article states raw matrices are not released. Never use as edges.
for rec,label in [(19118146,"global_specialization"),(11694302,"canterbury_source_check")]:
    # Already acquired Canterbury in v165. Do not re-download.
    if label=="canterbury_source_check":continue
    try:zeno(rec,label)
    except Exception as e:R[label+"_error"]=str(e)
try:mangal()
except Exception as e:R["mangal_error"]=str(e)
# Royal Society public figshare discovery, not an access-control workaround.
for term,label in [("Invaders of pollination networks in the Galápagos Islands","galapagos2013"),("Spatial turnover in plant-pollinator interactions","turnover")]:
    try:
        u="https://api.figshare.com/v2/articles/search"
        b=json.dumps({"search_for":term,"limit":20}).encode()
        with urllib.request.urlopen(urllib.request.Request(u,data=b,headers={"Content-Type":"application/json","User-Agent":"island-B research"}),timeout=22) as f:d=json.load(f)
        R[label+"_figshare_candidates"]=[{k:x.get(k) for k in ["id","title","doi","url"]} for x in d]
    except Exception as e:R[label+"_error"]=str(e)
(P/"receipt.json").write_text(json.dumps(R,indent=2))
print(json.dumps(R,indent=2))
# Separate small public files in transport logs; large files remain in artifact.
for f in sorted(P.iterdir()):
    raw=f.read_bytes(); b=io.BytesIO()
    with zipfile.ZipFile(b,"w",zipfile.ZIP_DEFLATED) as z:z.writestr(f.name,raw)
    blob=b.getvalue()
    print("SOURCE_MEMBER",f.name,hashlib.sha256(raw).hexdigest(),len(raw),len(blob))
    if len(blob)<=1100000:
        enc=base64.b64encode(blob).decode()
        for i in range(0,len(enc),4000):print("V183_B64",f.name,i,enc[i:i+4000])
