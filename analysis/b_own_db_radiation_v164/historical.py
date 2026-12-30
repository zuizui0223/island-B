"""Secondary sensitivity retaining v163 projected-source roster on islands without potential LGM mainland connection."""
import argparse,pathlib,json
import pandas as pd
from conditions import a,model_panel,TARGET,K
def main(p,out):
    c=p/'v161_carrier';ca=p/'v163_context_cache'
    rd=lambda n:pd.read_csv(ca/(n+'.csv.gz'),dtype={'island_id':str})
    P=rd('auto').merge(rd('pl_species_projection_not_local'),on=K).merge(rd('net_species_projection_not_local'),on=K)
    links=pd.read_csv(p/'v155_past_matched.csv',dtype={'island_id':str});assert len(links)==4526 and links.island_id.is_unique
    rec=json.loads((c/'receipt.json').read_text())
    axes=[(s['axis'],pd.read_csv(c/(s['axis']+'.csv.gz'),dtype={'island_id':str}),s['y'],s['x']) for s in rec['panels']]
    guild=pd.read_csv(p/'v163_guild_carrier.csv.gz',dtype={'island_id':str})
    axes.append(('reported_guild',guild,rec['panels'][0]['y']+['guild_BM','guild_OU10'],rec['panels'][0]['x']+['trait_coverage']))
    rows=[];tests=[]
    for n,b,y,x in axes:
        b=b.merge(links,on='island_id',validate='many_to_one')
        result=model_panel(b[b.no_lgm_connection.eq(1)],P,y,x,[a.AUTO,a.PL,a.PART])
        rows.append({'axis':n,'scope':'no_LGM_connection_v163_projected_roster',**result})
        tests.extend(t for t in result['extended']['result'].get('models',[]) if t['predictor'] in TARGET)
        print(n,result['extended']['support'],result['extended']['result']['status'],flush=True)
    h=0
    for i,t in enumerate(sorted(tests,key=lambda t:t['p'])):
        h=max(h,min(1,(len(tests)-i)*t['p']));t['p_holm']=h
    out.write_text(json.dumps({'historical_sensitivity_scope':'Fixed v163 projected source context; exact historical potential mainland connection at LGM; not geological origin; separate secondary test family.','historical_panels':rows,'historical_tests':len(tests)},allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);q=p.parse_args();main(pathlib.Path(q.private),pathlib.Path(q.output))
