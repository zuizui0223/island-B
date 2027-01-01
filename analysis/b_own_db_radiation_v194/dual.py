"""v194: distinguish observed redundant partner support from guild breadth
and cross-lineage partner sharing on the v193 fixed native plant carrier.
No new raw data, interaction absences, historic speciation or effectiveness
inference. Private inputs stay owner-side; export only aggregate moments.
"""
import argparse, pathlib, sys, json, gzip, base64
import numpy as np
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
for version in [188,189,190,191]:
    sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{version}'))
from pool import native,load_network,pool_context,portfolio,context,fit,GEO,K,ident,registry
from matched_refresh import adequate
from observed_niche import build
from paired_excess import model

def measures(n,l,reg,traits):
    """Nonfocal genus excluded from every statistic. Sharing excess above
    independent sampling with fixed genus-specific observed partner counts.
    Positive sharing can indicate opportunity or competition; not competition measured.
    Continuous morphology: measured bee traits only; standardized log values.
    """
    tr=traits.set_index('visitor_key')
    morphology={}
    for name,cols in [('size',['mass','itd']),('shape',['body_length','tongue'])]:
        v=tr[cols].dropna();v=v[(v>0).all(axis=1)];v=np.log(v)
        morphology[name]=((v-v.mean())/v.std(ddof=0)).copy()
    out=[]
    l=l.assign(guild=l.visitor_key.map(reg)).dropna(subset=['guild'])
    for i,w in l.groupby('island_id'):
        a=pd.crosstab(w.genus,w.visitor_key).gt(0).astype(float)
        g=a.index.to_numpy();vs=a.columns.to_numpy();A=a.to_numpy()
        genus_set=n.loc[n.island_id.eq(i),'genus'].unique()
        for f in [None]+[z for z in g if z in genus_set]:
            B=A if f is None else A[g!=f]
            mask=B.sum(axis=0)>0;B=B[:,mask];vis=vs[mask]
            gnum,Bnum=B.shape
            r={}
            if gnum>=2 and Bnum>=2:
                deg=B.sum(axis=1);over=B@B.T;den=np.minimum.outer(deg,deg)
                jj=np.triu_indices(gnum,1);r['sharing']=float(np.mean((over/den)[jj]))
                r['sharing_excess']=float(np.mean(((over-np.outer(deg,deg)/Bnum)/den)[jj]))
            bees=[v for v in vis if reg[v] in ['bombus','non_bombus_bees']]
            for name,v in morphology.items():
                x=v.reindex(bees).dropna().to_numpy()
                r[name+'_n']=len(x);r[name+'_coverage']=len(x)/max(1,len(bees))
                if len(x)>=3:
                    # Expected squared distance between distinct measured bee identities.
                    r[name+'_fd']=float(2*np.var(x,axis=0,ddof=1).mean())
            if f is None:
                for k in set(genus_set)-set(g):out.append(dict(island_id=i,genus=k,**r))
            else:out.append(dict(island_id=i,genus=f,**r))
    d=pd.DataFrame(out);assert not d.duplicated(K).any();return d

def main(p,o,public):
    o.mkdir(parents=True,exist_ok=True);public.mkdir(parents=True,exist_ok=True)
    n=native(p);l,oldreg,_=load_network(p,n,True)
    for f in [p/'v191_owner/alias_new.csv.gz',p/'v192_owner/locality_new.csv.gz',p/'v193_owner/all_new_links.csv.gz']:
        q=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str})
        l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(oldreg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
    known=known[~known.guild.isin(['unresolved',''])]
    known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    assert len(l[['island_id','plant_key','visitor_key']].drop_duplicates())==16581
    tr=pd.read_csv(p/'recovered_176/v176_network/visitor_traits.csv.gz')
    ctx=pool_context(n,l,reg);sup=context(n,portfolio(l,reg),3,2)
    extra=measures(n,l,reg,tr)
    baseline=pd.read_csv(p/'v191_owner/v191_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    replace=set(ctx.columns)|set(sup.columns)
    d=baseline.drop(columns=[c for c in replace if c not in K and c in baseline]).merge(ctx,on=K,how='left',validate='many_to_one').merge(sup,on=K,how='left',validate='many_to_one').merge(extra,on=K,how='left',validate='many_to_one')
    assert d[['panel']+K+['n_species','endemic_n','climate','BM','OU']].equals(baseline[['panel']+K+['n_species','endemic_n','climate','BM','OU']])
    d['pool_fd']=1-d.pool_simp;d['native_log']=np.log1p(d.n_species)
    d['strict_portfolio']=d.local_nprofiles.ge(np.log1p(10)-1e-9)&d.local_ngenera.ge(np.log1p(5)-1e-9)
    d.to_csv(o/'private_macro.csv.gz',index=False)
    results={};moments={};pair_results={};pair_moments={}
    def add(k,z,y,c,inter,focus):
        r,m=fit(z,y,c,inter,focus);results[k]=r
        if m is not None:moments[k]=m
    def p_add(k,z,y,c,focus):
        r,m=model(z,y,c,focus);pair_results[k]=r
        if m is not None:pair_moments[k]=m
    # Primary candidate joint axes: pool breadth and actual same-guild backup,
    # both independent of the focal genus, on fixed matched outcome sets.
    for lev in ['strict','moderate']:
        for panel in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:
            z=d[d.panel.eq(panel)&adequate(d,lev)].copy()
            if lev=='strict':z=z[z.strict_portfolio]
            y=['endemic_log']+(['climate_log'] if panel!='full' else [])+(['floral'] if panel.endswith('augmented') else [])+(['split_density','BM','OU'] if panel=='dated' else [])
            if panel=='full':y+=['native_log']
            G=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            R=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','local_log_degree','local_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            z=z.dropna(subset=G+y+['pool_fd','local_backup','sharing_excess'])
            x=['pool_fd','local_backup'];k=f'{lev}/{panel}'
            for spec,c in [('full',G),('reduced',R)]:
                add(k+'/'+spec+'/joint',z,y,c+x,None,x)
                add(k+'/'+spec+'/sharing',z,y,c+x+['sharing_excess'],None,x+['sharing_excess'])
                az=z.dropna(subset=['assurance','assurance_n'])
                for f in x:
                    add(k+'/'+spec+'/assurance_'+f,az,y,c+x+['assurance','assurance_n'],(f,'assurance'),x+['assurance',f+':assurance'])
                if panel=='dated':
                    # Same measured branch proxy, compare climate score
                    # conditional on splitting density (not estimated rate).
                    add(k+'/'+spec+'/conditional',z,['BM','OU'],c+x+['split_density','crown_age'],('pool_fd','split_density'),x+['split_density','pool_fd:split_density'])
                if panel in ['climate','dated']:
                    for f in x:
                        add(k+'/'+spec+'/fragment_'+f,z,y,c+x,(f,'fragment'),x+['fragment',f+':fragment'])
            # Measured bee FD subset, not imputed guilds. Audit nested support.
            for trait in ['size','shape']:
                f=trait+'_fd'
                for cutoff in [.3,.5]:
                    q=z[z[trait+'_n'].ge(3)&z[trait+'_coverage'].ge(cutoff)].dropna(subset=[f])
                    add(k+'/measured_'+trait+str(cutoff),q,y,R+x+[f,trait+'_coverage',trait+'_n'],None,x+[f])
    # Global partner portfolios: potential rather than observed island pools.
    # Use both broad and exact same local subset so scope is not conflated.
    for panel in ['full','climate','dated']:
        z=d[d.panel.eq(panel)].copy()
        y=['endemic_log']+(['native_log'] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])
        x=['projected_portfolio_FD','projected_backup']
        c=GEO+['projected_log_degree','projected_log_studies','projected_classified','projected_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
        for scope,q in [('all',z),('local_matched',z[adequate(z,'moderate')].dropna(subset=['pool_fd','local_backup']))]:
            add(f'potential/{panel}/{scope}',q,y,c+x,None,x)
    # Direct same-island plant-specific observed visitor niche, when estimable.
    stat=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    stat=stat[stat.origin_status.eq('native')&stat.endemic_status.isin(['endemic','nonendemic'])].copy();stat['endemic']=stat.endemic_status.eq('endemic')
    stat=stat[['island_id','species','endemic']].drop_duplicates().merge(n[['island_id','species']],on=['island_id','species'],validate='one_to_one')
    assert len(stat)==135873
    q,dr=build(l,reg,stat,2,2)
    c=GEO+['pool_log_visitors','pool_log_studies','pool_classified','local_log_degree','local_coverage','coverage','target_log_degree','target_log_studies','target_classified']
    q=q.merge(d[d.panel.eq('full')][K+GEO+['block','native_n','pool_fd','local_backup','sharing_excess','pool_log_visitors','pool_log_studies','pool_classified','local_log_degree','local_coverage','plants','genera','visitors','links']],on=K,validate='one_to_one')
    q['coverage']=q.n_species/q.native_n
    for lev in ['strict','moderate']:
        z=q[adequate(q,lev)]
        y=['endemic_log','visitor_identity_disparity','visitor_guild_disparity']
        x=['pool_fd','local_backup']
        add('direct/'+lev,z,y,c+x,None,x)
    # v193 exact same-island-pair/genus contrast now jointly measures
    # background partner redundancy, functional breadth and actual sharing.
    contextcols=['pool_fd','local_backup','sharing_excess','size_fd','size_n','size_coverage']
    z=d[d.panel.eq('full')][K+contextcols].set_index(K)
    for m in [2,3]:
        w=pd.read_csv(p/f'v193_owner/reference/private_reference_pairs_{m}.csv.gz',dtype={'island_id':str})
        f=['hellinger','pool_guild_turnover','log_distance','pool_log_visitors','log_degree','shared_study','area','outer_gap','fragment','climate_heterogeneity']
        keys=['island_id','genus','block']
        a=w[w.different.eq(1)].groupby(keys)[f].mean().reset_index();b=w[w.kind.eq('between_island_same_species')].groupby(keys)[f].mean().reset_index()
        q=a.merge(b,on=keys,suffixes=('','_same'),validate='one_to_one')
        for col in ['hellinger','log_degree','shared_study']:q[col+'_excess']=q[col]-q[col+'_same']
        isles=q.island_id.str.split('|',expand=True)
        for c in contextcols:
            v=[]
            for j in range(2):v.append(z[c].reindex(pd.MultiIndex.from_arrays([isles[j],q.genus],names=K)).to_numpy())
            q[c]=np.mean(v,axis=0)
        x=['pool_fd','local_backup'];C=['pool_guild_turnover','log_distance','pool_log_visitors','log_degree_excess','shared_study_excess']
        q=q.dropna(subset=x+C+['sharing_excess','hellinger','hellinger_same'])
        for spec,c in [('joint',C+x),('sharing',C+x+['sharing_excess']),('geography',C+x+['area','outer_gap','fragment','climate_heterogeneity'])]:
            for y in ['hellinger','hellinger_same','hellinger_excess']:
                p_add(f'{m}/{spec}/{y}',q,y,c,x+['sharing_excess'])
    r=dict(native_species=n.species.nunique(),native_islands=n.island_id.nunique(),native_rows=len(n),links=len(l[['island_id','plant_key','visitor_key']].drop_duplicates()),observed_islands=l.island_id.nunique(),
           measured_traits={c:int(tr[c].notna().sum()) for c in ['mass','itd','body_length','tongue']},
           direct_niche_support=dr,macro=results,pairs=pair_results)
    payload=dict(result=r,macro_moments=moments,pair_moments=pair_moments)
    dump=lambda z:json.dumps(z,allow_nan=False,default=lambda x:x.item(),separators=(',',':'))
    (o/'results.json').write_text(dump(r))
    raw=base64.b64encode(gzip.compress(dump(payload).encode(),mtime=0)).decode()
    for j in range(0,len(raw),80000):(public/f'replay.part{j//80000:02d}.txt').write_text(raw[j:j+80000])
    print('models',len(moments),len(results),'pairs',len(pair_moments),len(pair_results),'links',r['links'],'measured',r['measured_traits'],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--public',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out,v.public)
