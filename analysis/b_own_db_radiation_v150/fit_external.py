"""Owner-local source-matched biological extension, no private rows exported."""
import argparse,hashlib,io,json,pathlib,zipfile
import numpy as np,pandas as pd
import compare_drivers as v
j=v.j; b=v.b
def glopl_background(df,q):
    # One publication within each island, excluding the entire focal genus.
    rows=[]
    for island,t in df.groupby('island_id'):
        focal=q.loc[q.island_id.eq(island),'genus'].unique()
        for gen in focal:
            z=t[t.plant_genus.ne(gen)]
            if z.study.nunique()<3 or z.plant_genus.nunique()<2:continue
            st=z.groupby('study')['mean'].mean()
            rows.append((island,gen,float(st.mean()),np.log1p(len(st)),np.log1p(len(z))))
    return pd.DataFrame(rows,columns=['island_id','genus','independent_pollen_limitation','source_effort','source_coverage'])
def wol_background(df,q):
    # Each source network contributes one entropy, using unique positive
    # plant-visitor links and documented visitor taxonomic guild; equal networks.
    rows=[]
    for island,t in df.groupby('island_id'):
        focal=q.loc[q.island_id.eq(island),'genus'].unique()
        for gen in focal:
            z=t[t.plant_genus.ne(gen)];hs=[];cov=[];counts=[]
            for net,d in z.groupby('network'):
                n=d.positive_links.sum();p=d[d.guild.ne('unresolved')].groupby('guild').positive_links.sum()
                if p.sum()<20 or p.sum()/n<.5:continue
                f=p/p.sum();hs.append(float(-(f*np.log(f)).sum()));cov.append(float(p.sum()/n));counts.append(int(n))
            if len(hs)<2:continue
            rows.append((island,gen,float(np.mean(hs)),np.log1p(len(hs)),float(np.mean(cov)),np.log1p(np.mean(counts))))
    return pd.DataFrame(rows,columns=['island_id','genus','independent_visitor_entropy','source_effort','source_coverage','source_link_effort'])
def bee_background(df,q):
    d=df.copy()
    d=d[d.FinalRichNat.ge(0)&d.n_records.ge(10)&d.Cov.ge(.5)&d.coverage_adj.ge(0)]
    d['independent_native_bee_richness']=np.log1p(d.FinalRichNat)
    d['source_effort']=np.log1p(d.n_records);d['source_coverage']=np.log(d.coverage_adj+.01)
    return d[['island_id','independent_native_bee_richness','source_effort','source_coverage']]
def main(a):
    for k,s in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==s,k
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    r={'source_pins':v.PINS,'source_run':52541651582,'scope':'Owner-local exact source geography. Each independent biological source is separate; no unmatched survey equals zero. Same carrier genus-island and all four response variables. Entire focal plant genus excluded from network and pollen supplementation background. Source effort controlled. Fit minimum 200 rows, 30 islands, 15 spatial blocks and 20 genera; no support gate relaxed.','sources':{},'panels':[]}
    sources={}
    for key in ['glopl','wol','bee']:
        p=getattr(a,key)
        if not p:continue
        r.setdefault('matched_source_file_sha256',{})[key]=hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
        d=pd.read_csv(p,dtype={'island_id':str})
        if d.empty:continue
        sources[key]=d
        report={'exact_islands':int(d.island_id.nunique()),'source_aggregate_rows':len(d)}
        if key=='glopl':report.update({'studies':int(d.study.nunique()),'original_experiment_rows':int(d['size'].sum())})
        if key=='wol':report.update({'networks':int(d.network.nunique()),'positive_links':int(d.positive_links.sum()),'islands_with_at_least_two_networks':int(d.groupby('island_id').network.nunique().ge(2).sum())})
        r['sources'][key]=report
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        meta=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    groups=v.GROUPS
    for mode,axis in [('reported','coordinate_only'),('reported','pollination'),('strict','pollination'),('reported','color'),('reported','shape'),('reported','compatibility')]:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        base=cent[cent.n_cells.ge(3)].merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        q,_=j.build(base,meta['env'],c,fields,3)
        q=q.merge(g,on='island_id',validate='many_to_one');q=v.bio.background(s,T[mode],q,threshold=10)
        q['island_id']=q.island_id.astype(str)
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        xs=[x for vs in groups.values() for x in vs]+v.BASE+(['trait_coverage'] if fields else [])
        for name,df in sources.items():
            if name=='glopl':extra=glopl_background(df,q);focus='independent_pollen_limitation';idcols=['island_id','genus']
            elif name=='wol':extra=wol_background(df,q);focus='independent_visitor_entropy';idcols=['island_id','genus']
            else:extra=bee_background(df,q);focus='independent_native_bee_richness';idcols=['island_id']
            cc=q.merge(extra,on=idcols,validate='many_to_one')
            controls=[x for x in extra if x.startswith('source_')]
            clean=v.clean(cc,ys,xs+controls+[focus])
            basefit=v.fit_panel(clean,ys,xs+controls,groups,with_cv=True)
            plus=v.fit_panel(clean,ys,xs+controls+[focus],{**groups,'independent_animal_interaction':[focus]},with_cv=True)
            assert basefit['fit']['n']==plus['fit']['n']
            r['panels'].append({'source':name,'axis':axis,'trait_mode':mode,'coverage_before_repeat_genus':{'rows':len(cc),'islands':int(cc.island_id.nunique())},'same_support_baseline':basefit,'extended':plus})
            print('SOURCE_MATCH',name,mode,axis,plus['fit']['n'],plus['fit']['neighborhoods'],plus['fit']['status'],flush=True)
    # All planned external source response slopes and direct contrasts; unsupported
    # source/panel slots consume p=1 instead of shrinking the testing family.
    r['planned_slope_family']=69;r['planned_paired_family']=99
    for kind,planned in [('slope',69),('paired_difference',99)]:
        key='p_holm_external_family'
        arr=[m for p in r['panels'] for m in p['extended']['fit'].get('models',[]) if m['type']==kind and m['predictor'].startswith('independent_')]
        running=0
        for i,m in enumerate(sorted(arr,key=lambda q:q.get('p',1))):
            running=max(running,min(1,(planned-i)*m.get('p',1)));m[key]=running
    pathlib.Path(a.output).write_text(json.dumps(r,allow_nan=False,default=lambda q:q.item() if isinstance(q,np.generic) else q,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed','output']:p.add_argument('--'+k,required=True)
    for k in ['bee','wol','glopl']:p.add_argument('--'+k)
    main(p.parse_args())
