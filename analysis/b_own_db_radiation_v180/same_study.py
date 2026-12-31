"""Protocol sensitivity: only shared study IDs on two islands for the same plant."""
import argparse,json,pathlib,sys
import numpy as np,pandas as pd
from calibrate import beta,conditional_null,summary,ident
def main(p,o):
    s=pd.read_csv(p/'v180_same_species_turnover.csv.gz',dtype={'island1':str,'island2':str})
    s['plant_key']=s.species.map(lambda z:ident('plant',z))
    a=pd.read_csv(p/'v180_network/local.csv.gz',keep_default_na=False,dtype={'island_id':str})
    # Same as v180: restrict guild registry to eligible native plants (local
    # native or globally matched). Reuse registry of relevant species from both
    # scopes; private exact native taxon roster not written into Git.
    from calibrate import readmaster
    n,_=readmaster(p)
    # For exact reproduction use registry of all eligible global records, not
    # only focal plants. Match both genus and native island for local.
    g=pd.read_csv(p/'v180_network/global.csv.gz',keep_default_na=False,usecols=['plant_key','plant_genus','visitor_key','guild'])
    names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda z:ident('plant',z))
    gm=g.merge(names,on='plant_key',validate='many_to_one');gm=gm[gm.plant_genus.eq(gm.genus)]
    al=a.merge(names,on='plant_key',validate='many_to_one');al=al[al.plant_genus.eq(al.genus)].merge(n,on=['island_id','species','genus'],validate='many_to_one')
    rg=pd.concat([gm[['visitor_key','guild']],al[['visitor_key','guild']]]).drop_duplicates();rg=rg[~rg.guild.isin(['unresolved',''])];rg=rg[~rg.visitor_key.duplicated(keep=False)]
    registry=rg.set_index('visitor_key').guild.to_dict();guilds=sorted(set(registry.values()))
    al=al[al.plant_key.isin(s.plant_key)].copy()
    al['guild']=al.visitor_key.map(registry).fillna('unresolved')
    sets={}
    for (sp,i,study),q in al.groupby(['plant_key','island_id','study']):
        full=set(q.visitor_key);v=set(q.loc[q.guild.ne('unresolved'),'visitor_key'])
        if len(v)>=2 and len(v)/len(full)>=.5:sets.setdefault((sp,i),{})[study]=v
    def vec(v):return np.array([sum(registry[x]==k for x in v) for k in guilds],float)
    rows=[]
    for r in s.itertuples():
        a=sets.get((r.plant_key,r.island1),{});b=sets.get((r.plant_key,r.island2),{})
        for study in a.keys()&b.keys():
            av,bv=a[study],b[study];sh=av&bv;ex=av^bv
            be=beta(vec(av),vec(bv));nu=conditional_null(vec(sh),vec(ex),len(av-sh))
            rows.append({'distance':r.distance,'region':r.region,'block':r.block,'species':r.species,'island1':r.island1,'island2':r.island2,'study':study,'min_visitors':min(len(av),len(bv)),'beta':be,'null_beta':nu,'excess_beta':be-nu,'identity_turnover':len(ex)/len(av|bv)})
    R=pd.DataFrame(rows,columns=['distance','region','block','species','island1','island2','study','min_visitors','beta','null_beta','excess_beta','identity_turnover'])
    R.to_csv(p/'v180_same_study_turnover.csv.gz',index=False)
    res={}
    for d in [250,500]:
        for m in [2,3]:
            rr=R[R.distance.eq(d)&R.min_visitors.ge(m)]
            x=summary(rr,'species',['beta','null_beta','excess_beta','identity_turnover'])
            x.update({'studies':rr.study.nunique(),'regions':rr.region.nunique(),'islands':len(set(rr.island1)|set(rr.island2))})
            res[f'{d}_min{m}']=x
    (o/'same_study.json').write_text(json.dumps(res,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(res,indent=2,default=lambda x:x.item()))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);z=a.parse_args();main(z.private,z.out)
