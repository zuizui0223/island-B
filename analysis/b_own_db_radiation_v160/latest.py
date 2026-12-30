"""2026 ungrafted dated molecular tree, enlarged ledger coverage and matched 2018 sensitivity."""
import argparse,hashlib,json,pathlib,zipfile,re
import numpy as np,pandas as pd
import rates as r
from tree_index import Tree
PIN='0107d0165f79ac46dc1d22a01aaf7a868fe13bc291a5f3f5abf212265ead5eeb'
TREE='8446bd1b79aeb66330ef7ce044cca3219169951194a857df47fc84ac389666d5'
def normalize(label):
    # Exact original NCBI tip names with the published numeric suffix removed.
    # Do not reinterpret scaffold taxonomic labels, subspecies, or unknowns.
    m=re.fullmatch(r'([A-Z][A-Za-z-]+)_([a-z][a-z-]+)__([0-9]+)',label)
    return ' '.join(m.groups()[:2]) if m else ''
def load(a):
    assert hashlib.sha256(pathlib.Path(a).read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(a) as z:
        receipt=json.loads(z.read('carruthers_receipt.json'));x=z.read('carruthers_dated.tre')
        assert receipt['status']=='acquired' and receipt['selected'][0]['source']['path']=='/osfstorage/best.tre_dated'
        assert hashlib.sha256(x).hexdigest()==TREE
    t=Tree(x.decode(),allow_zero=True,normalize=normalize)
    assert t.ntips[0]==128270 and t.root_tip_range<.001 and int((t.length[1:]==0).sum())==42
    return t,receipt
def main(a):
    t,receipt=load(a.latest);trees,_=r.load(a.trees)
    c2018=set(trees['GBOTB.tre'].byname)&set(trees['GBMB.tre'].byname);c2026=set(t.byname);shared=c2018&c2026
    s,known,c,T,g=r.f.load_public_own(a);panels,_,_=r.load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,m['env'],c,(),3);q=r.f.attach(q,g,s,T['reported'])
    xs=[k for z in r.v.GROUPS.values() for k in z]+r.v.BASE
    q=r.v.clean(q,['endemic','raw','excess'],xs);assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    base=cent.merge(q[r.KEYS],on=r.KEYS,validate='many_to_one')
    ctx=q[r.KEYS+['block','group']+[x for x in xs if x!='mean_log_cells']].copy()
    op,rr=r.ra.opportunity(a,m['sd']);D,aud,_=r.gift.source(a,known)
    _,known_sources,_=r.f.read_sources(a,s)
    ed={'flower':r.f.edges([d for k,d in known_sources.items() if k!='nonflower'],'flower'),'plant_consumption':r.f.edges(known_sources['nonflower'],'plant_consumption')}
    links=pd.read_csv(a.past_match,dtype={'island_id':str});assert len(links)==4526
    out={'scope':'Original Carruthers et al. 2026 dated molecular best tree; NCBI numeric suffix stripped, exact unambiguous binomials, no WCVP padded tree; zero edges retained, pair distances <0.01 Ma excluded. Expanded support and shared 2018 exact roster (post distance gates may differ). All models as v160, not island-origin ancestral rates.','tree_receipt':receipt,'tree_taxonomy':t.taxonomy_audit,'trees_2018_2026_shared_exact':len(shared),'reference_coverage_2026':r.coverage(base,c2026),'ledger_coverage_2026':r.coverage(known,c2026),'reference_coverage_shared':r.coverage(base,shared),'strict_clades_2026':r.strict_clades(t,s,known,g),'panels':[]}
    print('coverage',out['reference_coverage_2026'],out['strict_clades_2026'],flush=True)
    for axis,tr in [('coordinate_only',None),('height_max',D['height_max']),('seed_mass_mean',D['seed_mass_mean']),('SLA_mean',D['SLA_mean'])]:
        if tr is not None:tr=tr.copy();tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
        res=r.fitpanel(t,base,c2026,axis,tr,ctx,op,m['env'],xs,r.v.GROUPS,ed,links)
        out['panels'].append({'tree':'Carruthers2026','carrier':'expanded','axis':axis,**res})
        print(axis,res['model']['support'],flush=True)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
    # Force same species units and list on both trees, before fitting:
    # first pass checks each candidate group independently against both distance/covariance gates,
    # then retain only identical accepted groups (both start with the shared exact species roster).
    q1,_,_=r.build(t,base,shared,'coordinate_only',None,ctx,op,m['env'],xs)
    q2,_,_=r.build(trees['GBOTB.tre'],base,shared,'coordinate_only',None,ctx,op,m['env'],xs)
    ids=q1[r.KEYS].merge(q2[r.KEYS],on=r.KEYS,validate='one_to_one')
    base0=base.merge(ids,on=r.KEYS,validate='many_to_one');ctx0=ctx.merge(ids,on=r.KEYS,validate='one_to_one')
    for name,tree in [('Carruthers2026',t),('GBOTB2018',trees['GBOTB.tre'])]:
        res=r.fitpanel(tree,base0,shared,'coordinate_only',None,ctx0,op,m['env'],xs,r.v.GROUPS,{},None)
        out['panels'].append({'tree':name,'carrier':'matched_shared','axis':'coordinate_only',**res})
        print(name,'shared',res['model']['support'],flush=True)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','gift','trees','latest','flower','flower-receipt','eu','eu-receipt','wol','wol-receipt','nonflower','nonflower-receipt','past-match','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
