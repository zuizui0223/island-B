"""Owner-local exact historical isolation sensitivity; aggregate only.
No LGM connection is not equivalent to volcanic/oceanic geology.
"""
import argparse,json,pathlib
import pandas as pd
import assurance as z
def main(a):
    p=pathlib.Path(a.private);c=p/'v161_carrier';ca=p/'v163_context_cache'
    rd=lambda n:pd.read_csv(ca/(n+'.csv.gz'),dtype={'island_id':str})
    L=rd('pl_site_measured');A=rd('auto_local');N=rd('net_site_measured')
    def count(t):return {'rows':len(t),'islands':int(t.island_id.nunique())}
    overlap={k:count(v) for k,v in [('local_pl_auto',L.merge(A,on=z.K)),('local_pl_network',L.merge(N,on=z.K)),('local_auto_network',A.merge(N,on=z.K)),('all_local',L.merge(A,on=z.K).merge(N,on=z.K))]}
    P=rd('pl_species_projection_not_local').merge(rd('auto'),on=z.K).merge(rd('net_species_projection_not_local'),on=z.K)
    links=pd.read_csv(p/'v155_past_matched.csv',dtype={'island_id':str});assert len(links)==4526 and links.island_id.is_unique
    rec=json.loads((c/'receipt.json').read_text())
    axes=[(a['axis'],pd.read_csv(c/(a['axis']+'.csv.gz'),dtype={'island_id':str}),a['y'],a['x']) for a in rec['panels']]
    guild=pd.read_csv(p/'v163_guild_carrier.csv.gz',dtype={'island_id':str})
    xs=[k for vv in z.r.v.GROUPS.values() for k in vv]+z.r.v.BASE+['tree_coverage','trait_coverage']
    yy=['endemic','split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10','guild_BM','guild_OU10']
    axes.append(('reported_guild',guild,yy,xs))
    rows=[]
    for n,b,y,x in axes:
        b=b.merge(links,on='island_id',validate='many_to_one')
        fit=z.fit(b[b.no_lgm_connection.eq(1)],P,y,x,[z.PL,z.AUTO,z.PART])
        rows.append({'axis':n,'scope':'no_LGM_land_connection_projected_species_values_not_local',**fit})
    out={'local_overlap_before_repeated_genus_gate':overlap,'historical_no_LGM_sensitivity':rows}
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
    print(overlap,[(p['axis'],p['extended']['support'],p['extended']['result']['status']) for p in rows])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);main(p.parse_args())
