"""Public iNaturalist source-only observation-field acquisition.
Exactly recorded flower visits; NOT measured pollen deposition.
No private coordinates, observer names, photographs, or owner DB inputs.
Use documented public search interface; respect request caps and 429.
"""
import argparse,collections,hashlib,io,json,pathlib,re,sys,time,zipfile
import pandas as pd,requests
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v189'),str(HERE.parent/'b_own_db_radiation_v148')]
from globi_source import ident,guild
from seal import encrypt
from cryptography.hazmat.primitives import serialization
API='https://api.inaturalist.org/v1'
FIELDS={'Interaction->Visited flower of':'visit','Interaction->Flower visited by':'reverse'}
# Public geographic windows, independent of owner species roster. Include
# large continental islands and multiple oceanic archipelagos; mainland
# portions in windows are filtered by exact owner-side polygon membership.
BOXES={'Hawaii':(18,-161,23,-154),'Galapagos':(-1.6,-92,1.1,-89),'Canary_Madeira':(27,-19,34,-13),'Azores':(36,-32,41,-24),'Mascarenes':(-22,55,-19,64),'Seychelles':(-11,45,-3,57),'Madagascar':(-26,43,-11,51),
 'New_Zealand':(-49,165,-33,179.9),'Chatham':(-45,-177,-42,-175),'Tasmania':(-44.5,143,-39,149),'Ogasawara':(24,139,29,144),'Ryukyu':(24,122,31,132),'Japan':(30,128,46,146),'Taiwan':(21,119,26,123),'Philippines':(4,116,22,127),'Indonesia':(-12,95,7,141),'New_Guinea':(-12,140,1,154),'Solomon_Vanuatu_NC':(-24,155,-4,171),'Fiji':(-22,176,-15,180),'Fiji_east':(-22,-180,-15,-177),'Samoa_Tonga':(-24,-176,-12,-168),'Society_Marquesas':(-24,-155,-7,-137),'Caribbean':(9,-86,29,-59),'Cape_Verde':(14,-26,18,-22),'Comoros':(-14,42,-10,46),'Sri_Lanka':(5,79,10,82),'Iceland':(62,-25,67,-12),'Britain_Ireland':(49,-11,60,3),'Mediterranean_west':(35,1,44,15),'Mediterranean_east':(33,20,42,36),'Falklands':(-54,-62,-50,-57),'South_Atlantic':(-41,-16,-7,-4),'Socotra':(11,51,14,55),'Andaman_Nicobar':(6,91,15,95),'Aleutian':(50,-180,56,-160),'Haida_Gwaii':(51,-134,55,-129)}
BIN=re.compile(r'^[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
class APIClient:
 def __init__(self,budget=600):
    self.s=requests.Session();self.s.headers.update({'User-Agent':'IslandB-research-public-interaction-data/1.0'});self.n=0;self.last=0;self.budget=budget
 def get(self,path,params):
    for i in range(3):
        if self.n>=self.budget:raise RuntimeError('request budget reached')
        time.sleep(max(0,1.25-(time.monotonic()-self.last)));self.last=time.monotonic();self.n+=1
        r=self.s.get(API+path,params=params,timeout=60)
        if r.status_code==429:
            time.sleep(max(60,int(r.headers.get('Retry-After','60')) if r.headers.get('Retry-After','').isdigit() else 60));continue
        if r.status_code in (401,403):raise PermissionError(f'public endpoint HTTP {r.status_code}')
        if r.status_code>=500:time.sleep(8*(i+1));continue
        r.raise_for_status();return r.json()
    raise RuntimeError('request retry limit')
def norm(s):return re.sub(r'\s+',' ',str(s or '').strip()).casefold()
def parse_obs(o,field,stats):
    if o.get('quality_grade')!='research':return
    if o.get('obscured') or o.get('geoprivacy') in ('obscured','private') or o.get('taxon_geoprivacy') in ('obscured','private'):return
    if o.get('license_code') not in ('cc0','cc-by','cc-by-nc','cc-by-sa','cc-by-nc-sa'):return
    acc=o.get('positional_accuracy')
    if acc is None or not 0<=acc<=1000:return
    geo=o.get('geojson') or {};c=geo.get('coordinates')
    if geo.get('type')!='Point' or not isinstance(c,list) or len(c)!=2:return
    lon,lat=c
    if not(-90<=lat<=90 and -180<=lon<=180):return
    t=o.get('taxon') or {}
    if t.get('rank')!='species' or not BIN.fullmatch(t.get('name','')):return
    for f in o.get('ofvs') or []:
        if norm(f.get('name') or (f.get('observation_field') or {}).get('name'))!=norm(field):continue
        stats['field_present_by_record']+=1
        val=f.get('value');tf=f.get('taxon') or {}
        try:tid=int(tf.get('id') or val)
        except (ValueError,TypeError):continue
        if tid<=0 or tid==t.get('id'):continue
        p,v=(tid,int(t['id'])) if FIELDS[field]=='visit' else (int(t['id']),tid)
        yield (int(o['id']),p,v,float(lat),float(lon),float(acc),str(o.get('license_code')))
def acquire(client,scope):
    qs=[('global_recent',{'created_d1':'2026-09-11','created_d2':'2026-12-31'})] if scope=='recent' else [(n,dict(zip(['swlat','swlng','nelat','nelng'],b))) for n,b in BOXES.items()]
    result=set();receipts=[]
    for region,q in qs:
      for field in FIELDS:
        stats=collections.Counter();v=dict(q);v.update({'quality_grade':'research','geo':'true','per_page':200,'order_by':'id','order':'asc','field:'+field:''})
        last=0;first_total=None;complete=False;err=None
        try:
            for page in range(1,1001):
                j=client.get('/observations',dict(v,id_above=last));arr=j.get('results') or []
                if first_total is None:first_total=int(j.get('total_results',0))
                if not arr:complete=True;break
                ids=[int(o['id']) for o in arr];assert min(ids)>last and len(ids)==len(set(ids)), 'id pagination not honored'
                stats['returned_observations']+=len(arr)
                # Verify server field filtering before trusting the count.
                has=sum(any(norm(f.get('name') or (f.get('observation_field') or {}).get('name'))==norm(field) for f in (o.get('ofvs') or [])) for o in arr)
                if has==0:raise ValueError('server returned no records with requested observation field')
                stats['returned_with_requested_field']+=has
                for o in arr:
                    for t in parse_obs(o,field,stats):result.add(t);stats['eligible_annotation_records']+=1
                last=max(ids)
                if len(arr)<200:complete=True;break
        except Exception as ex:err=str(ex)
        receipts.append(dict(region=region,field=field,first_total=first_total,complete=complete,counts=dict(stats),error=err))
        print(region,field,first_total,dict(stats),complete,err,flush=True)
        if isinstance(err,str) and ('401' in err or '403' in err or 'budget' in err):return result,receipts
    return result,receipts
def resolve(client,rows):
    ids=sorted({x for r in rows for x in r[1:3]});m={};errs=[]
    for start in range(0,len(ids),30):
        v=ids[start:start+30]
        try:j=client.get('/taxa/'+','.join(map(str,v)),{})
        except Exception as e:errs.append([len(v),str(e)]);break
        for t in j.get('results') or []:
            m[t['id']]=t
    def ancestry(t):return {x.get('rank'):x.get('name') for x in t.get('ancestors') or []}
    out=[];stats=collections.Counter()
    for oid,p,v,lat,lon,acc,lic in rows:
        a,b=m.get(p),m.get(v)
        if not a or not b:stats['unresolved_taxon']+=1;continue
        if a.get('rank')!='species' or b.get('rank')!='species' or not (BIN.fullmatch(a.get('name','')) and BIN.fullmatch(b.get('name',''))):stats['not_species']+=1;continue
        aa,bb=ancestry(a),ancestry(b)
        if aa.get('kingdom')!='Plantae' or bb.get('kingdom')!='Animalia':stats['kingdom_mismatch']+=1;continue
        # Actual taxonomic classification, not inferred from the plant.
        vv={('visitorTaxon'+k.capitalize()+'Name'):bb.get(k,'') for k in ('genus','family','order','class')}
        g=guild(vv,'visitor')
        out.append((lat,lon,acc,a['name'].split()[0],ident('plant',a['name']),ident('visitor',b['name']),g,ident('reference','inat_observation:'+str(oid)),ident('provider','iNaturalist'), 'flower_visit',lic))
        stats['eligible_species_visit_claims']+=1
    return pd.DataFrame(out,columns=['latitude','longitude','accuracy_m','plant_genus','plant_key','visitor_key','guild','study','provider','relation','license']).drop_duplicates(),dict(stats),errs,len(ids),len(m)
def main():
    a=argparse.ArgumentParser();a.add_argument('scope',choices=['recent','archipelagos']);a.add_argument('--out',required=True);a.add_argument('--public-key',required=True);v=a.parse_args()
    o=pathlib.Path(v.out);o.mkdir(parents=True,exist_ok=True);c=APIClient(450)
    rows,qs=acquire(c,v.scope);c.budget=650;d,stats,errs,n,res=resolve(c,rows)
    r=dict(scope=v.scope,source='https://api.inaturalist.org/v1/observations',fields=list(FIELDS),queries=qs,distinct_annotations=len(rows),taxon_ids=n,resolved_ids=res,taxon_errors=errs,counts=stats,output_rows=len(d),requests=c.n,complete_scope=all(q['complete'] for q in qs) and len(qs)==(2 if v.scope=='recent' else 2*len(BOXES)) and not errs,own_db_read=False,community_annotation=True,verified_pollination_effectiveness=False)
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:z.writestr('claims.csv',d.to_csv(index=False))
    b=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(v.public_key).read_bytes()));(o/'source.sealed').write_bytes(b);r['sealed_sha256']=hashlib.sha256(b).hexdigest();(o/'receipt.json').write_text(json.dumps(r,indent=2));print('SOURCE_SUMMARY', {k:v for k,v in r.items() if k!='queries'},flush=True)
if __name__=='__main__':main()
