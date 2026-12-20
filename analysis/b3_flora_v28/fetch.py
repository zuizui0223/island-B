import concurrent.futures,urllib.request,pathlib
names="""Cyrtandra_biserrata Cyrtandra_grayana Cyrtandra_grayi Cyrtandra_halawensis Cyrtandra_hematos Cyrtandra_lydgatei Cyrtandra_macrocalyx Cyrtandra_procera Cyrtandra_cordifolia Cyrtandra_calpidicarpa Cyrtandra_garnotiana Cyrtandra_kaulantha Cyrtandra_lessoniana Cyrtandra_propinqua Cyrtandra_sandwicensis Cyrtandra_sessilis Cyrtandra_waiolani Cyrtandra_viridiflora Cyrtandra_subumbellata Cyrtandra_grandiflora Cyrtandra_waianaeensis Cyrtandra_laxiflora Cyrtandra_gracilis Cyrtandra_hawaiensis Cyrtandra_kalihii Canavalia_galeata Bidens_torta Bidens_amplectens Bidens_molokaiensis Bidens_macrocarpa Gardenia_mannii Gardenia_remyi Erythrina_sandwicensis Acacia_koa Bidens_wiebkei Canavalia_molokaiensis Cyrtandra_polyantha Gardenia_brighamii""".split()
def get(n):
 p=pathlib.Path(n+'.htm')
 if p.exists():return
 try:urllib.request.urlretrieve('https://naturalhistory2.si.edu/botany/hawaiianflora/speciesdescr.cfm?genus=%s&species=%s'%tuple(n.split('_')),p)
 except Exception as e:print(n,e)
with concurrent.futures.ThreadPoolExecutor(4) as e:list(e.map(get,names))
