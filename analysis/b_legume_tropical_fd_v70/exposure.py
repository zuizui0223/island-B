"""Outcome-blind measured ITD overlap and fixed-support large-visitor removal."""
import argparse, importlib.util, re, json
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from shapely.geometry import shape,Point
from shapely.ops import unary_union
HERE=Path(__file__).resolve().parent
def norm(s):return s.astype('string').str.strip().str.replace(r'\s+',' ',regex=True).str.casefold()
def tidy(s):return re.sub(r'[^a-z0-9]+','',str(s).lower())
def readcsv(f):
    for enc in ['utf-8-sig','latin1']:
        try:return pd.read_csv(f,sep=None,engine='python',encoding=enc)
        except UnicodeDecodeError:pass
    raise ValueError(f)
def probabilities(v,k):
    a=np.asarray(v)
    return np.asarray([np.clip((k-(a>x).sum())/(a==x).sum(),0,1) for x in a])
def size_table(raw):
    f=next((f for f in raw.glob('*.csv') if 'brazilian_bees_traits' in f.name.lower()),None)
    if f is None:return pd.Series(dtype=float)
    x=readcsv(f);x.columns=[tidy(c) for c in x.columns]
    print('ITD_COLUMNS',list(x.columns),flush=True)
    required={'genus','specificepithet','itdmeasured'}
    if not required<=set(x.columns):raise ValueError('Borges exact documented column mismatch')
    x['name']=norm(x.genus)+' '+norm(x.specificepithet)
    x['itd']=pd.to_numeric(x.itdmeasured.astype(str).str.replace(',','.'),errors='coerce')
    x=x[x.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&x.itd.gt(0)&x.itd.lt(30)]
    x=x[['name','itd']].drop_duplicates()
    # Paper reports species-average ITD; repeated trait rows identical, conflicting values excluded.
    conflict=x.name.duplicated(keep=False)
    print('ITD_MEASURED',x.name.nunique(),'conflicting',x.loc[conflict,'name'].nunique(),flush=True)
    return x[~conflict].set_index('name').itd
def main():
    p=argparse.ArgumentParser()
    for key in ['raw','audit','wcvp','symmetry','land','output']:p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--bbtd',type=Path)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    vpath=HERE.parent/'b_legume_taxonomy_v67'/'run.py'
    spec=importlib.util.spec_from_file_location('v67',vpath);v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
    d=pyreadr.read_r(str(a.wcvp));n=d[next(iter(d))];mp=v67.registry(n)
    acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name',keep=False).set_index('taxon_name')
    family=acc.family
    w=pd.read_csv(a.symmetry);w,_=v67.reconcile(w,'accepted_species','raw_symmetry',mp,{'BiSymmetry','RadSymmetry'})
    bilateral=set(w[w.raw_symmetry=='BiSymmetry'].accepted_species)
    size=size_table(a.raw)
    if a.bbtd:
        b=readcsv(a.bbtd);b.columns=[tidy(c) for c in b.columns]
        keys=['genus','specificepithet','intertegulardistancefemales','intertegulardistanceworkers','intertegulardistancereferences']
        assert set(keys)<=set(b.columns),list(b.columns)
        b['name']=norm(b.genus)+' '+norm(b.specificepithet)
        b['itd']=pd.to_numeric(b.intertegulardistanceworkers,errors='coerce').combine_first(pd.to_numeric(b.intertegulardistancefemales,errors='coerce'))
        b=b[b.name.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)&b.itd.gt(0)&b.itd.lt(30)&b.intertegulardistancereferences.notna()&~norm(b.intertegulardistancereferences).isin(['','no information','unknown','na','nan'])]
        b=b[['name','itd']].drop_duplicates();b=b[~b.name.duplicated(keep=False)].set_index('name').itd
        print('BBTD_MEASURED',len(b),'overlap_borges',len(b.index.intersection(size.index)),flush=True)
        size=b.combine_first(size)
    print('MEASURED_SIZE_SPECIES',len(size),flush=True)
    if not len(size):print('MEASURED_SIZE_BLOCKER',flush=True)
    cut=size.quantile(.75) if len(size) else np.nan
    meta=pd.read_csv(a.audit/'WOL_SELECTED_METADATA.csv')
    # Mainland South America polygon contains inland reference point. Strict point coverage; no nearest polygon rescue.
    g=json.loads(a.land.read_text());polys=[]
    for f in g['features']:
        s=shape(f['geometry'])
        polys.extend(list(s.geoms) if s.geom_type=='MultiPolygon' else [s])
    mainland=next(s for s in polys if s.covers(Point(-55,-10)))
    roster=[];rows=[];aud=[]
    fams={'Apidae','Andrenidae','Colletidae','Halictidae','Megachilidae','Melittidae','Stenotritidae'}
    removed={'bombus','lasioglossum','apis','megachile'}
    for m in meta.itertuples(index=False):
        web=m.network;source=str(m.reference).strip()
        if not source or source=='nan':continue
        is_main=mainland.covers(Point(m.longitude,m.latitude))
        files=[a.raw/f'wol_{web}_{t}.csv' for t in ['edges','species']]
        if not all(f.exists() for f in files):continue
        e,s=map(pd.read_csv,files)
        s['name']=norm(s.species)
        bees=set(s[s.family.isin(fams)&s.role.eq('Pollinator')].name)
        # Species names exact; unknown/morphospecies are retained in denominator if classified bee.
        e=e[pd.to_numeric(e.strength,errors='coerce').gt(0)].copy()
        assert ((e.row_role=='Plant')&(e.column_role=='Pollinator') | (e.column_role=='Plant')&(e.row_role=='Pollinator')).all()
        e['plant']=norm(e.row_species.where(e.row_role=='Plant',e.column_species)).map(mp)
        e['bee']=norm(e.column_species.where(e.row_role=='Plant',e.row_species))
        # Retain all bee links for pool including plants not resolved to species.
        e['plant_key']=norm(e.row_species.where(e.row_role=='Plant',e.column_species))
        e=e[e.bee.isin(bees)].drop_duplicates(['plant_key','bee'])
        bee_set=set(e.bee);known=bee_set&set(size.index)
        d=dict(web=web,source=source,mainland=is_main,bee_taxa=len(bee_set),itd_matched=len(known),coverage=len(known)/max(len(bee_set),1),plant_taxa=e.plant_key.nunique())
        keep=is_main and len(known)>=5 and d['coverage']>=.7 and d['plant_taxa']>=5
        d['network_gate']=keep
        fixed={}
        for key,q in e.groupby('plant_key'):
            aa=q.plant.dropna().unique();plant=aa[0] if len(aa)==1 else None
            v=set(q.bee);z=v&known
            fg=keep and len(z)/len(v)>=.7 and any(x.split()[0] not in removed for x in z)
            if fg:fixed[key]=(plant,z)
            if plant and family.get(plant)=='Fabaceae':
                roster.append(dict(web=web,source=source,plant=plant,genus=plant.split()[0],bilateral=plant in bilateral,bee_taxa=len(v),itd_matched=len(z),coverage=len(z)/len(v),eligible=bool(fg)))
        d['fixed_plants']=len(fixed);aud.append(d)
        if not fixed:continue
        for mode,exclude in [('all',set()),('noBombus',{'bombus'}),('no4',removed)]:
            q={k:(p,{x for x in vs if x.split()[0] not in exclude}) for k,(p,vs) in fixed.items()}
            assert all(v for _,v in q.values())
            pool=sorted(set.union(*(v for _,v in q.values())))
            k=max(1,int(np.floor(len(pool)*.5+.5)))
            probs=pd.Series(probabilities(size.loc[pool],k),index=pool)
            assert abs(probs.sum()-k)<1e-8
            for plant,vis in q.values():
                if plant and family.get(plant)=='Fabaceae':
                    z=sorted(vis);rows.append(dict(mode=mode,web=web,source=source,plant=plant,genus=plant.split()[0],bilateral=plant in bilateral,exposure=probs.loc[z].mean()-k/len(pool),mean_ITD=size.loc[z].mean(),upper_share=size.loc[z].ge(cut).mean()))
    ad=pd.DataFrame(aud);rr=pd.DataFrame(roster,columns=['web','source','plant','genus','bilateral','bee_taxa','itd_matched','coverage','eligible']);res=pd.DataFrame(rows,columns=['mode','web','source','plant','genus','bilateral','exposure','mean_ITD','upper_share'])
    ad.to_csv(a.output/'NETWORK_COVERAGE.csv',index=False);rr.to_csv(a.output/'OBSERVED_FABACEAE_COVERAGE.csv',index=False);res.to_csv(a.output/'EXPOSURE_PLANT_WEB.csv',index=False)
    print('NETWORK_COVERAGE\n'+ad.to_string(index=False),flush=True)
    print('FABACEAE_OBSERVED',rr.plant.nunique(),rr.genus.nunique(),'fixed',rr[rr.eligible.astype(bool)].plant.nunique(),flush=True)
    print('FABACEAE_GENUS_COVERAGE\n'+rr.groupby('genus').agg(plants=('plant','nunique'),webs=('web','nunique'),sources=('source','nunique'),matched_links=('itd_matched','sum'),eligible=('eligible','sum')).to_string(),flush=True)
    for label in ['bilateral','all']:
        dest=a.output/label;dest.mkdir(exist_ok=True)
        r=rr[rr.bilateral.astype(bool)] if label=='bilateral' else rr
        d=res[res.bilateral.astype(bool)] if label=='bilateral' else res
        out=[]
        for genus,g in r.groupby('genus'):
            for mode in ['all','noBombus','no4']:
                h=d[d.genus.eq(genus)&d['mode'].eq(mode)]
                vals=h.groupby(['source','web'])[['exposure','mean_ITD','upper_share']].mean().groupby('source').mean()
                out.append(dict(genus=genus.lower(),mode=mode,n=len(h),webs=h.web.nunique(),sources=h.source.nunique(),species=h.plant.nunique(),**vals.mean().to_dict(),exposure_se=vals.exposure.sem()))
        cols=['genus','mode','n','webs','sources','species','exposure','mean_ITD','upper_share','exposure_se']
        t=pd.DataFrame(out,columns=cols);t.to_csv(dest/'FD_GENUS.csv',index=False)
        r[['genus','plant']].drop_duplicates().assign(genus=lambda q:q.genus.str.lower()).rename(columns={'plant':'reported_name'}).to_csv(dest/'FD_TAXON.csv',index=False)
        print('GENUS_METRIC',label,'admitted',int((t['mode'].eq('all')&t.webs.ge(5)&t.sources.ge(3)&t.species.ge(2)).sum()),flush=True)
        print(t[t['mode'].eq('all')].to_string(index=False),flush=True)
if __name__=='__main__':main()
