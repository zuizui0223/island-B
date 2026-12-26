"""Public repository discovery; no restricted credentials, no bypass, no inferred traits."""
import concurrent.futures as cf, urllib.request as ur, urllib.parse as up, json, hashlib, sys, re
from pathlib import Path
p=Path(sys.argv[1]);o=p/'results';o.mkdir(parents=True,exist_ok=True)
title='Integrating intraspecific variation in community ecology unifies theories on body size shifts along climatic gradients'
doi='10.1111/1365-2435.12786'
q=lambda x:up.quote(x,safe='')
def fetch(url,post=None):
    headers={'User-Agent':'island-B scientific reproducibility audit/1.0','Accept':'application/json, text/plain, */*'}
    if post is not None:headers['Content-Type']='application/json'
    req=ur.Request(url,data=None if post is None else json.dumps(post).encode(),headers=headers)
    with ur.urlopen(req,timeout=22) as r:return r.read(20_000_000),r.headers.get('Content-Type',''),r.geturl()
def hit(i,t,l,extra=None):return dict(id=i,title=t,url=l,extra=extra)
def compact(k,d):
    if k.startswith('datacite'):
        return [hit(x['id'], x['attributes'].get('titles'),x['attributes'].get('url'),x['attributes'].get('relatedIdentifiers')) for x in d.get('data',[])]
    if k.startswith('figshare'):
        return [hit(x['id'],x.get('title'),x.get('url_public_html'),x.get('doi')) for x in d]
    if k.startswith('zenodo'):
        return [hit(x['id'],x.get('metadata',{}).get('title'),x.get('links',{}).get('html'),[f.get('key') for f in x.get('files',[])]) for x in d.get('hits',{}).get('hits',[])]
    if k.startswith('dryad'):
        return [hit(x.get('identifier'),x.get('title'),x.get('_links',{}).get('self',{}).get('href'),x.get('relatedWorks')) for x in d.get('_embedded',{}).get('stash:datasets',[])]
    if k=='openalex':
        return [hit(d.get('doi'),d.get('title'),None,[{a:x.get(a) for a in ['landing_page_url','pdf_url','is_oa','version']} for x in d.get('locations',[])])]
    if k.startswith('crossref'):
        return [hit(x.get('DOI'),x.get('title'),x.get('URL'),x.get('relation')) for x in d.get('message',{}).get('items',[])]
    return []
queries={
 'datacite_related':('https://api.datacite.org/dois?query='+q('relatedIdentifiers.relatedIdentifier:"'+doi+'"')+'&page[size]=50',None),
 'datacite_kili':('https://api.datacite.org/dois?query='+q('Kilimanjaro AND (bee OR pollinator)')+'&page[size]=100',None),
 'figshare_title':('https://api.figshare.com/v2/articles/search',{'search_for':title,'limit':50}),
 'figshare_kili':('https://api.figshare.com/v2/articles/search',{'search_for':'Kilimanjaro bee body size','limit':50}),
 'zenodo_kili':('https://zenodo.org/api/records?q='+q('Kilimanjaro AND (bee OR pollinator)')+'&size=50',None),
 'dryad_kili':('https://datadryad.org/api/v2/search?q='+q('Kilimanjaro bee')+'&per_page=50',None),
 'openalex':('https://api.openalex.org/works/https://doi.org/'+doi,None),
 'crossref_supplement':('https://api.crossref.org/works?query.bibliographic='+q('fec12786-sup-0003-AppendixS2.csv '+title)+'&filter=type:dataset&rows=20',None),
 'plos_plot_table':('https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0174157.s003',None),
 # Standard public supplement URL and alternate journal host, no credentials or access-control workarounds.
 'public_supplement_url':('https://onlinelibrary.wiley.com/doi/suppl/'+doi+'/supinfo/fec12786-sup-0003-AppendixS2.csv',None),
}
def run(k,v):
    u,post=v
    try:
        b,ct,final=fetch(u,post); info={'status':'received','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'content_type':ct,'url':final}
        if k in {'plos_plot_table','public_supplement_url'}:
            if b'<!doctype' in b[:1000].lower() or b'<html' in b[:1000].lower():info['status']='html_not_data'
            else:
                info['preview']=b[:1700].decode('utf-8',errors='replace')
                (p/(k+'.txt')).write_bytes(b)
        else:info['hits']=compact(k,json.loads(b))
        return k,info
    except Exception as e:return k,{'status':'unavailable','error':str(e),'url':u}
with cf.ThreadPoolExecutor(max_workers=6) as ex: report=dict(ex.map(lambda kv:run(*kv),queries.items()))
(o/'PUBLIC_SOURCE_SEARCH.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
for k,v in report.items():
    print('SOURCE',k,json.dumps({a:b for a,b in v.items() if a!='hits'},ensure_ascii=False),flush=True)
    for h in v.get('hits',[]):
        t=str(h['title'])
        if re.search(r'kilimanjaro|classen|claßen|intraspecific variation|12786|pollinat|bee',t,re.I) or k=='datacite_related':
            print('HIT',k,json.dumps(h,ensure_ascii=False)[:1000],flush=True)
# No prospective source is admitted solely because its title matches. Inspect files and provenance first.
