"""Positive-incidence network metrics; no undocumented links interpreted as true absences."""
import numpy as np,pandas as pd,math
from scipy.spatial.distance import pdist,squareform
K=['island_id','plant_key','visitor_key']
G=['partner_richness20','partner_guild_fd','partner_specialization','partner_guild_replacement']
M=['partner_richness20','partner_morph_fd','partner_specialization','partner_morph_replacement']
E=['documented_log_links','documented_log_plants','classified_fraction','documented_log_studies']
def union(d):
    # Deduplicate species links on exact island, independent of provider/citations.
    x=d[K+['plant_genus','guild']].drop_duplicates()
    gen=x.groupby('plant_key').plant_genus.agg(lambda s:tuple(sorted(set(s))))
    gen=gen[gen.map(len).eq(1)].map(lambda x:x[0]).rename('plant_genus')
    guild=x.groupby(['island_id','visitor_key']).guild.agg(lambda s:tuple(sorted(set(s)-{'','unresolved'})))
    guild=guild.map(lambda x:x[0] if len(x)==1 else 'unresolved').rename('guild')
    return x[K].drop_duplicates().merge(gen,on='plant_key',validate='many_to_one').merge(guild,on=['island_id','visitor_key'],validate='many_to_one')
def rare_degree(n,counts,m=20):
    if n<m:return np.nan
    c=np.asarray(counts,float);p=np.ones(len(c))
    for j in range(m):p*=np.maximum(0,n-c-j)/(n-j)
    return float((1-p).sum())
def prep_traits(d):
    t=d[['visitor_key','mass','itd','body_length','tongue']].copy()
    f=['mass','itd'];z=np.log(t[f].where(t[f]>0));scale=z.quantile(.95)-z.quantile(.05);assert scale.gt(0).all()
    t[f]=z/scale
    return t.set_index('visitor_key'),f
def specialize(e):
    # Binary positive incidence KL: p = equal documented partners per plant,
    # q = partner marginal edge share across this observed nonfocal network.
    # Normalize by the maximum possible KL (-log min q), not H2' or d'.
    n=len(e);counts=e.visitor_key.value_counts();q=counts/n
    cap=-math.log(q.min()) if len(q)>1 else 0
    if cap<=0:return np.nan
    z=e[e.groupby('plant_key').visitor_key.transform('size').ge(2)]
    if z.plant_key.nunique()<3:return np.nan
    z=z.assign(logq=np.log(z.visitor_key.map(q)))
    a=z.groupby('plant_key').logq.agg(['mean','size'])
    return float(np.mean((-np.log(a['size'])-a['mean'])/cap))
def guild_replacement(e):
    z=e[e.groupby('plant_key').visitor_key.transform('size').ge(2)].copy()
    if z.plant_key.nunique()<3:return np.nan
    z['replaceable']=z.groupby(['plant_key','guild']).visitor_key.transform('size').ge(2)
    return float(z.groupby('plant_key').replaceable.mean().mean())
def morphology(e,traits,fields):
    v=e.visitor_key.drop_duplicates();v0=traits.reindex(v)[fields].dropna()
    frac=len(v0)/len(v) if len(v) else 0.
    if len(v0)<5 or frac<.5:return None
    z=e[e.visitor_key.isin(v0.index)]
    if len(z)<10:return None
    D=pdist(v0.to_numpy(),metric='cityblock')/len(fields)
    D=np.clip(D,0,1);fd=float(D.mean())
    z=z[z.groupby('plant_key').visitor_key.transform('size').ge(2)]
    if z.plant_key.nunique()<3:return None
    rep=[]
    for _,g in z.groupby('plant_key'):
        x=v0.loc[g.visitor_key].to_numpy();d=squareform(pdist(x,metric='cityblock')/len(fields));np.fill_diagonal(d,np.inf)
        # Same-plant nearest other measured visitor; exponential similarity
        # with 0.25 of robust trait-range scale, not delivered pollination.
        rep.append(np.exp(-np.min(d,axis=1)/.25).mean())
    return {'partner_morph_fd':fd,'partner_morph_replacement':float(np.mean(rep)),'morph_coverage':frac,'morph_species':len(v0)}
def metrics(e,raw,traits,fields):
    n=len(e);nv=e.visitor_key.nunique();np0=e.plant_key.nunique()
    if n<20 or np0<5 or nv<5 or e.plant_genus.nunique()<2:return None
    known=e[e.guild.ne('unresolved')];v=known[['visitor_key','guild']].drop_duplicates()
    if len(known)<10 or len(v)<5 or len(known)/n<.5:return None
    cat=v.guild.value_counts().to_numpy();ng=len(v)
    fd=float(1-(cat*(cat-1)).sum()/(ng*(ng-1)))
    spec=specialize(e);redund=guild_replacement(known)
    rr={'partner_richness20':rare_degree(n,e.visitor_key.value_counts().to_numpy()),'partner_guild_fd':fd,'partner_specialization':spec,'partner_guild_replacement':redund,'documented_log_links':math.log1p(n),'documented_log_plants':math.log1p(np0),'classified_fraction':len(known)/n,'documented_log_studies':math.log1p(raw.study.nunique()),'documented_species':nv,'documented_plants':np0}
    if traits is not None:
        mm=morphology(e,traits,fields)
        if mm:rr.update(mm)
    return rr
def context(d,keys,traits=None,fields=()):
    e=union(d);fo={i:set(x.genus) for i,x in keys.groupby('island_id')};rows=[]
    rd={i:t for i,t in d.groupby('island_id',sort=False)}
    for i,t in e.groupby('island_id',sort=False):
        if i not in fo:continue
        raw=rd[i];g0=set(t.plant_genus);cache=None
        # All focal genera not actually sampled use identical nonfocal context.
        for g in sorted(fo[i]):
            if g in g0:m=metrics(t[t.plant_genus.ne(g)],raw[raw.plant_genus.ne(g)],traits,fields)
            else:
                if cache is None:cache=metrics(t,raw,traits,fields) or {}
                m=cache
            if m:rows.append({'island_id':i,'genus':g,**m})
    return pd.DataFrame(rows,columns=['island_id','genus']+G+E+['documented_species','documented_plants','partner_morph_fd','partner_morph_replacement','morph_coverage','morph_species'])
def selftest():
    assert rare_degree(5,[1,2,2],5)==3
    assert abs(rare_degree(4,[2,2],2)-5/3)<1e-10
    a=pd.DataFrame([(str(i),str(j)) for i in range(5) for j in range(5)],columns=['plant_key','visitor_key'])
    assert abs(specialize(a))<1e-10
    a['guild']='g';assert guild_replacement(a)==1
    a['guild']=a.visitor_key;assert guild_replacement(a)==0
    assert np.isnan(rare_degree(19,[19]))
    print('PASS expected rarefaction, nonfocal observed-incidence specialization and replacement')
if __name__=='__main__':selftest()
