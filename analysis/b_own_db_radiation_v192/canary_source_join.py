"""Use actual intralayer site edges, NEVER shuffled or interlayer edges.
Layer names explicitly identify islands; representative points are island-ID
lookup anchors only, NOT observation coordinates.
Trøjelsgaard et al. (2015), doi:10.5061/dryad.76173, documented public processed
empirical matrices at Ecological-Complexity-Lab/spatial_modularity_in_the_canary_islands.
"""
import argparse,hashlib,json,pathlib,re,sys,zipfile
import pandas as pd
import numpy as np
from join_source import join
from pool import ident,native,load_network
COORD={'Fuerteventura':(28.564,-13.891),'GranCanaria':(27.904,-15.433),'TenerifeSouth':(28.353,-16.912),'TenerifeTeno':(28.353,-16.912),'Gomera':(28.039,-17.226),'Hierro':(27.804,-17.895)}
BIN=re.compile(r'^[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
def name(s,kind):
    # Explicit sex suffix in source plant node labels; no infraspecific,
    # fuzzy, approximate, or morphospecies name promotion.
    if kind=='plant':s=re.sub(r'\.\.[fm]\.$','',s).replace('.',' ')
    else:s=s.replace('_',' ')
    return s if BIN.fullmatch(s) and s.split()[1] not in ['sp','spp','cf','aff','indet'] else None
def main(p,archive,o,recent):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=='c5c8a91456174b2284aec1827e7065f81d0b67e19bd92654dee6cceae45f3ca1'
    with zipfile.ZipFile(archive) as z:
        r=json.loads(z.read('receipt.json'))[0]
        def read(k):
            f=next(x for x in r['files'] if x.get('file','').startswith(k))
            b=z.read(f['file']);assert hashlib.sha256(b).hexdigest()==f['sha256']
            import io
            return pd.read_csv(io.BytesIO(b))
        e=read('canary_03_');m=read('canary_04_');v=read('canary_06_');all_edges=read('canary_01_')
    a=all_edges[all_edges.layer_from.eq(all_edges.layer_to)].rename(columns={'layer_from':'layer'});cols=['layer','node_from','node_to','weight']
    pd.testing.assert_frame_equal(e[cols].sort_values(cols).reset_index(drop=True),a[cols].sort_values(cols).reset_index(drop=True))
    assert (e.weight>0).all() and len(m)==12 and v.node_id.is_unique
    x=e.merge(m,left_on='layer',right_on='layer_id',validate='many_to_one')
    x=x.merge(v.add_prefix('p_'),left_on='node_from',right_on='p_node_id',validate='many_to_one').merge(v.add_prefix('v_'),left_on='node_to',right_on='v_node_id',validate='many_to_one')
    assert x.p_type.ne(x.v_type).all()
    rev=x[x.p_type.eq('pollinator')][['layer','node_from','node_to']].rename(columns={'node_from':'node_to','node_to':'node_from'})
    x=x[x.p_type.eq('plant')].copy()
    assert len(x.merge(rev,on=['layer','node_from','node_to'],validate='one_to_one'))==len(rev)==len(x)
    assert x.v_type.eq('pollinator').all()
    x['p']=x.p_species.map(lambda s:name(s,'plant'));x['v']=x.v_species.map(lambda s:name(s,'visitor'))
    zz=x.dropna(subset=['p','v']).copy();zz['site_island']=zz.layer_name.str.replace(r'[12]$','',regex=True);assert zz.site_island.isin(COORD).all()
    zz['latitude']=zz.site_island.map(lambda k:COORD[k][0]);zz['longitude']=zz.site_island.map(lambda k:COORD[k][1])
    n=native(p);l,reg,_=load_network(p,n,True)
    q=pd.DataFrame(dict(latitude=zz.latitude,longitude=zz.longitude,plant_genus=zz.p.str.split().str[0],plant_key=zz.p.map(lambda s:ident('plant',s)),visitor_key=zz.v.map(lambda s:ident('visitor',s)),study=ident('reference','doi:10.5061/dryad.76173'),provider=ident('provider','Trøjelsgaard_et_al_2015_Dryad_76173'),relation='flower_visit'))
    q['guild']=q.visitor_key.map(reg).fillna('unresolved')
    o.mkdir(parents=True,exist_ok=True)
    rr=dict(source_doi='10.5061/dryad.76173',source_commit=r['commit'],directed_site_edges=len(e),actual_site_edges=len(x),sites=len(m),islands=5,positive_binomial_site_edges=len(zz),positive_binomial_island_edges=len(q.drop_duplicates()),plant_species=zz.p.nunique(),visitor_species=zz.v.nunique(),known_guild_species=int(q[q.guild.ne('unresolved')].visitor_key.nunique()),source_locations='explicit layer names mapped by island anchor only',no_shuffled_edges=True)
    print(rr,flush=True);(o/'canary_source_receipt.json').write_text(json.dumps(rr,indent=2))
    join(p,q,o)
    if recent:
        rd=pd.read_csv(recent,dtype={'island_id':str},keep_default_na=False)
        ca=pd.read_csv(o/'new_visit_links.csv.gz',dtype={'island_id':str},keep_default_na=False)
        comb=pd.concat([rd,ca],ignore_index=True)
        keys=['island_id','plant_key','visitor_key']
        comb.to_csv(o/'combined_recent_canary.csv.gz',index=False)
        print('combined additions',len(comb[keys].drop_duplicates()),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--archive',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--recent',type=pathlib.Path);v=a.parse_args();main(v.private,v.archive,v.out,v.recent)
