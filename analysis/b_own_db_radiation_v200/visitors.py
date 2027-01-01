"""Continuous measured bee tongue and body-size niches on the v199 frozen carrier.
No nonbee tongue inferred from guild, no species occurrence inferred as interaction."""
import sys,pathlib,json,gzip,functools
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v199'))
import join as j
from paired_excess import model
P=j.P;O=P/'v200_owner';O.mkdir(exist_ok=True)
K=['island_id','genus','block'];I=['island_id','genus','sa','sb'];EK=['island_id','plant_key','visitor_key']
def load(mode):
    n,l,reg,_=j.network(P);l,reg=j.old_network(n,l,reg)
    q=pd.read_csv(P/'v199_owner/new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)
    if mode=='bee_union':q=pd.concat([q,pd.read_csv(P/'v199_owner/bee_new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)])
    l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates();known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    l=l.drop_duplicates(EK);assert len(l)==(19965 if mode=='primary' else 20312)
    return n,l,reg
def cov(d):
    return dict(pairs=len(d),units=len(d[K].drop_duplicates()),geographic_pairs=d.island_id.nunique(),genera=d.genus.nunique(),blocks=d.block.nunique())
def profile_table(l,reg,trait,axis):
    l=l[l.visitor_key.map(reg).isin(['bombus','non_bombus_bees'])].copy()
    a=trait.set_index('visitor_key')[axis];a=a[a.gt(0)].dropna();a=np.log(a)
    l['value']=l.visitor_key.map(a)
    d={};p={}
    for k,w in l.groupby(['island_id','species']):
        z=w[['visitor_key','value']].drop_duplicates();x=z.value.dropna().to_numpy()
        if len(x):d[k]=(x,len(z))
    pools={i:w[['genus','visitor_key','value']].drop_duplicates() for i,w in l.groupby('island_id')}
    @functools.lru_cache(None)
    def pool(i,g):
        if i not in pools:return (np.array([]),0)
        z=pools[i];z=z[z.genus.ne(g)][['visitor_key','value']].drop_duplicates();return (z.value.dropna().to_numpy(),len(z))
    return d,pool,dict(bee_species=l.visitor_key.nunique(),measured_species=l.loc[l.value.notna(),'visitor_key'].nunique(),profiles_any=len(d),profiles_m2=sum(len(x)>=2 and len(x)/n>=.5 for x,n in d.values()),profiles_m3=sum(len(x)>=3 and len(x)/n>=.5 for x,n in d.values()))
def energy(x,y,m):
    # Expected energy V statistic when each observed set is sampled without
    # replacement at a common m. Within-profile terms exclude identical draws.
    def within(z):
        n=len(z);return np.abs(z[:,None]-z).sum()/(n*(n-1)) if n>1 else 0.
    return 2*np.abs(x[:,None]-y).mean()-(m-1)/m*(within(x)+within(y))
def main():
    results={};mom={};receipt={};support={}
    for mode in ['primary','bee_union']:
        n,l,reg=load(mode);f=P/('v199_owner' if mode=='primary' else 'v199_bee_owner')/'pairs.csv.gz'
        pairs=pd.read_csv(f,low_memory=False);assert int(pairs.strict.sum())==19585
        for src in ['combined','primary','safeguard']:
            tr=pd.read_csv(P/f'v195_owner/{src}_species_traits.csv.gz')
            for axis in ['tongue','itd']:
                d,pool,r=profile_table(l,reg,tr,axis);tag=f'{mode}/{src}/{axis}';receipt[tag]=r
                rows=[];single=[]
                for z in pairs.itertuples(index=False):
                    i,h=z.island_id.split('|');a=d.get((i,z.sa));b=d.get((h,z.sb));u=pool(i,z.genus);v=pool(h,z.genus)
                    if min(len(u[0]),len(v[0]))<3 or min(len(u[0])/max(1,u[1]),len(v[0])/max(1,v[1]))<.3:continue
                    # Nonfocal measured tongue diversity in log-mm squared, not guild diversity.
                    row={'island_id':z.island_id,'genus':z.genus,'sa':z.sa,'sb':z.sb,'strict':z.strict,'conspecific':z.conspecific,'block':z.block,'bee_fd':(np.var(u[0],ddof=1)+np.var(v[0],ddof=1))/2,'pool_shift':float(v[0].mean()-u[0].mean()),'pool_measured_log':np.log1p(min(len(u[0]),len(v[0]))),'pool_cov':min(len(u[0])/u[1],len(v[0])/v[1])}
                    if a is not None and b is not None and min(len(a[0])/a[1],len(b[0])/b[1])>=.5:
                        x,y=a[0],b[0];row.update(min_morph=min(len(x),len(y)),morph_degree=np.log1p(min(len(x),len(y))),shift=float(y.mean()-x.mean()))
                        row['shift_excess']=row['shift']-row['pool_shift']
                        for m in [2,3]:
                            if min(len(x),len(y))>=m:
                                row[f'energy{m}']=energy(x,y,m);row[f'pool_energy{m}']=energy(u[0],v[0],m);row[f'excess{m}']=row[f'energy{m}']-row[f'pool_energy{m}']
                    rows.append(row)
                q=pd.DataFrame(rows);q=q.merge(pairs,on=I+['strict','conspecific','block'],validate='one_to_one')
                # Save exact pair-level carrier and local exposure; public results are aggregate only.
                q.to_csv(O/f'{mode}_{src}_{axis}_pairs.csv.gz',index=False)
                if mode=='primary' and src=='combined':
                    z=[]
                    gg=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
                    for (i,s), (x,nv) in d.items():
                        g=s.split()[0];p,nt=pool(i,g)
                        if len(x)<2 or len(x)/nv<.5 or len(p)<3 or len(p)/nt<.3 or i not in gg.index:continue
                        a=gg.loc[i];z.append(dict(island_id=i,species=s,genus=g,block=a.spatial_block,mean_visitor=x.mean(),mean_pool=p.mean(),residual=x.mean()-p.mean(),min_morph=len(x),pool_n=len(p),pool_cov=len(p)/nt,bee_fd=np.var(p,ddof=1)))
                    pd.DataFrame(z).to_csv(O/f'local_{axis}.csv.gz',index=False)
                support[tag]={'context':cov(q),'strict_context':cov(q[q.strict])}
                def fit(k,x,y,tt,focus):
                    z=x.dropna(subset=[y]+tt).groupby(K)[[y]+tt].mean().reset_index()
                    a,b=model(z,y,tt,focus);results[tag+'/'+k]=a
                    if b is not None:mom[tag+'/'+k]=b
                for m in [2,3]:
                    y=f'energy{m}'
                    if y not in q:continue
                    a=q[q[y].notna()].copy();diff=a[~a.conspecific].copy();co=a[a.conspecific]
                    lu={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
                    def anchor(r):
                        v=[lu[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lu];return np.mean(v) if v else np.nan
                    diff['ref']=diff.apply(anchor,axis=1);diff['anchor_excess']=diff[y]-diff.ref
                    support[tag][f'm{m}']=cov(diff);support[tag][f'strict_m{m}']=cov(diff[diff.strict]);support[tag][f'anchor_m{m}']=cov(diff[diff.ref.notna()])
                    for typ,z,resp in [('pool',diff,f'excess{m}'),('strict',diff[diff.strict],f'excess{m}'),('anchor',diff[diff.ref.notna()],'anchor_excess')]:
                        if not len(z):continue
                        z=z.copy();unit=z.groupby(K)[['bee_fd','fd','local_backup','autofertility']].mean().reset_index()
                        for a,b,ab in [('bee_fd','local_backup','bee_backup'),('fd','local_backup','fd_backup'),('bee_fd','autofertility','bee_assurance')]:
                            u=unit.dropna(subset=[a,b]);wt=1/u.groupby('island_id').island_id.transform('size')
                            def norm(c):
                                if not len(u):return pd.Series(np.nan,index=z.index)
                                mu=np.average(u[c],weights=wt);sd=np.sqrt(np.average((u[c]-mu)**2,weights=wt));return (z[c]-mu)/sd if sd>1e-9 else np.nan
                            z[ab]=norm(a)*norm(b)
                        b=['bee_fd','log_distance','pool_measured_log','morph_degree']
                        for spec,tt in [('mean',[]),('bee_fd',['bee_fd']),('adjusted',b),('backup',b+['local_backup','bee_backup']),('guild_contrast',b+['fd','local_backup','bee_backup','fd_backup']),('terrain',b+['fragment','climate_heterogeneity','local_backup','bee_backup']),('assurance',b+['autofertility','bee_assurance'])]:
                            fit(f'{m}/{typ}/{spec}',z,resp,tt,['mean','bee_fd','fd','bee_backup','fd_backup','bee_assurance'])
                print(tag,r,{k:v for k,v in support[tag].items() if k.startswith(('m','strict_m','anchor_m'))},flush=True)
    out=dict(receipt=receipt,support=support,results=results,moments=mom)
    (O/'visitor_results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print('fits',len(mom),flush=True)
if __name__=='__main__':main()
