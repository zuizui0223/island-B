"""Recover missing exact-island public records; keep original positive ecology labels."""
import urllib.request,urllib.parse,json,pathlib,hashlib,io,zipfile,base64,concurrent.futures
P=pathlib.Path('retry');P.mkdir(exist_ok=True)
API='https://mangal.io/api/v2/'
IDS=[935,948,955,1598,1600,1601,1602,1613,1614,1675,1676,1677,2462]
def get(endpoint,**q):
 u=API+endpoint
 if q:u+='?'+urllib.parse.urlencode(q)
 with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B research'}),timeout=25) as f:return json.load(f)
def complete(endpoint,**q):
 # One large page, verified exhaustion; do not silently accept partial pagination.
 for lim in [10000,5000]:
  try:
   a=get(endpoint,limit=lim,offset=0,**q);assert isinstance(a,list) and len({x['id'] for x in a})==len(a)
   b=get(endpoint,limit=lim,offset=len(a),**q);assert b==[]
   return a
  except Exception as e:last=str(e)
 raise ValueError(last)
def one(i):
 try:
  n=get('network/'+str(i));d=get('dataset/'+str(n['dataset_id']));a=complete('node',network_id=i);b=complete('interaction',network_id=i,public='true')
  assert n['public'] and all(x['network_id']==i for x in a+b)
  return {'network':n,'dataset':d,'nodes':[{'id':x['id'],'original_name':x.get('original_name'),'taxonomy':x.get('taxonomy')} for x in a],
    'edges':[{'node_from':z['node_from'],'node_to':z['node_to'],'type':z.get('type'),'method':z.get('method'),'value':z.get('value'),'attribute':(z.get('attribute') or {}).get('name')} for z in b if z.get('public') is True and isinstance(z.get('value'),(int,float)) and z['value']>0],
    'raw_edge_count':len(b)}
 except Exception as e:return {'network_id':i,'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as p:q=list(p.map(one,IDS))
f=P/'mangal_retry.json';raw=json.dumps(q,separators=(',',':')).encode();f.write_bytes(raw);b=io.BytesIO()
with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as z:z.writestr(f.name,raw)
print('RETRY',[(a.get('network',{}).get('id',a.get('network_id')),len(a.get('edges',[])),a.get('error')) for a in q])
print('SOURCE_MEMBER',f.name,hashlib.sha256(raw).hexdigest(),len(raw),len(b.getvalue()))
enc=base64.b64encode(b.getvalue()).decode()
if len(b.getvalue())<=1100000:
 for i in range(0,len(enc),4000):print('V183_B64',f.name,i,enc[i:i+4000])
