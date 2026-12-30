"""Separate frugivory, bee morphology and within-survey quantitative networks."""
import argparse,json,pathlib
import pandas as pd,numpy as np
import fit_networks as f
from metrics import context,prep_traits,G,M,E
def run(a):
    s=pathlib.Path(a.sources);c=pathlib.Path(a.carrier);p=pathlib.Path(a.private)
    rec=json.loads((c/'receipt.json').read_text());native=f.read(c/'native.csv.gz')[['island_id','plant_key','genus']].drop_duplicates()
    q={x['axis']:pd.read_csv(c/(x['axis']+'.csv.gz'),dtype={'island_id':str}) for x in rec['panels']}
    ids=pd.concat([x[['island_id','genus']] for x in q.values()]).drop_duplicates()
    traits,fields=prep_traits(pd.read_csv(s/'visitor_traits.csv.gz'))
    out={'network_audit':{},'panels':[]}
    clades=f.read(c/'strict_clades.csv.gz')
    def add(name,ctx,metric,m,eff):
        cl=clades.merge(ctx,on=['island_id','genus'])
        out['network_audit'][name]['strict_candidate_clade_support']={'clades':len(cl),'islands':int(cl.island_id.nunique()),'genera':int(cl.genus.nunique())}
        for spec in rec['panels']:
            axis=spec['axis'];d=q[axis].merge(ctx,on=['island_id','genus'],validate='one_to_one')
            for k in m+eff:d[k]=pd.to_numeric(d[k],errors='coerce')
            r=f.align(d,spec['y'],spec['x'],m,eff)
            out['panels'].append({'source_scope':name,'axis':axis,'metric_family':metric,'paired':r})
            print(name,axis,r['extended']['support'],r['extended']['result']['status'],flush=True)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
    if not a.eu_only:
        fr=f.read(s/'fricke_local.csv.gz')
        for name,d in [('frugivore_native',f.native_context(fr,native)),('frugivore_all',fr)]:
            out['network_audit'][name]=f.audit(d)
            add(name,context(d,ids,None,fields),'guild_or_taxon',G,E)
        flower=pd.concat([f.older(p,k) for k in ['flower','eu','wol']],ignore_index=True)
        flower=flower[['island_id','plant_key','plant_genus','visitor_key','guild','study','provider']]
        flower=pd.concat([flower,f.read(s/'noori_local.csv.gz')],ignore_index=True)
        print('flower guilds',flower.guild.value_counts().to_dict(),flush=True)
        bees=flower[flower.guild.isin(['bombus','non_bombus_bees','other_bee','other_bees','bee','bees'])]
        if len(bees):
            name='flower_bee_only_all'
            out['network_audit'][name]=f.audit(bees)
            add(name,context(bees,ids,traits,fields),'measured_mass_itd',M,E+['morph_coverage'])
    else:
        name='eu_quantitative_native';ctx=f.read(s/'eu_weighted_context.csv.gz')
        out['network_audit'][name]={'context_rows':len(ctx),'context_islands':int(ctx.island_id.nunique())}
        add(name,ctx,'within_survey_weighted',G,E)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['sources','carrier','private','output']:p.add_argument('--'+k,required=True)
    p.add_argument('--eu-only',action='store_true')
    run(p.parse_args())
