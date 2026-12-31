"""Integrate recovered actual flower interaction source records, keeping global and island-local scopes separate."""
import argparse,ast,collections,hashlib,io,json,pathlib,re,sys,zipfile
import numpy as np,pandas as pd,rdata
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v161'),str(ROOT/'b_own_db_radiation_v148')]
from parse_sources import unseal,noori,fontaine,points,make,species,flower_guild,ident,measured_traits
from seal import decrypt
COL=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(folder):
    for s in json.loads((folder/'receipt.json').read_text()):
        for f in s['files']:
            p=folder/s['source']/f['name'];assert p.stat().st_size==f['bytes'] and sha(p)==f['sha256']
def load_funcs(v,file,names,ns):
    t=ast.parse((ROOT/f'b_own_db_radiation_v{v}'/file).read_text())
    nodes=[n for n in t.body if (isinstance(n,ast.FunctionDef) and n.name in names) or (isinstance(n,ast.Assign) and any(isinstance(x,ast.Name) and x.id in names for x in n.targets))]
    exec(compile(ast.Module(body=nodes,type_ignores=[]),file,'exec'),ns)
def audit(d):
    return dict(claims=len(d),edges=len(d[['plant_key','visitor_key']].drop_duplicates()),plants=d.plant_key.nunique(),partners=d.visitor_key.nunique(),islands=d.island_id.nunique() if 'island_id' in d else None)
def main(p):
    s=p/'v176_sources';dest=p/'v176_network';dest.mkdir(exist_ok=True)
    key=serialization.load_pem_private_key((p/'key.pem').read_bytes(),None)
    gpkg=str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    raw=[];loc=[];receipt={}
    with zipfile.ZipFile(p/'v158_species_links.zip') as z:
        rec=json.loads(z.read('receipt.json'));sealed=z.read('species_claims.sealed')
        assert rec['complete_scan'] and rec['source_rows']['raw_rows']==24577183 and hashlib.sha256(sealed).hexdigest()==rec['sealed_sha256']
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,key))) as z:d=pd.read_csv(z.open('species_claims.csv'),keep_default_na=False)
    assert len(d)==rec['distinct_cited_claims'];raw.append(d[COL]);receipt['GloBI']=audit(d)
    for k in ['flower','eu','wol']:
        f=p/f'v155_{k}_matched.csv.gz';r=json.loads((p/f'v155_{k}_receipt.json').read_text())
        assert sha(f)==r['exact_match']['matched_csv_sha256']
        x=pd.read_csv(f,dtype={'island_id':str},keep_default_na=False);assert len(x)==r['exact_match']['positive_site_link_claims'];loc.append(x[['island_id']+COL]);receipt[k+'_local']=audit(x)
    for k in ['noori','fontaine']:
        z,r=unseal(s/(k+'.zip'),key)
        if k=='noori':
            n,g,au=noori(z);n=points(n,gpkg);loc.append(n[['island_id']+COL]);raw.append(g[COL]);receipt[k]={'global':audit(g),'local':audit(n),'audit':au}
        else:
            g,au=fontaine(z);raw.append(g[COL]);receipt[k]={'global':audit(g),'audit':au}
        print(k,receipt[k],flush=True)
    union=pd.concat(raw+[x[COL] for x in loc],ignore_index=True).drop_duplicates()
    g=union[['visitor_key','guild']].drop_duplicates();g=g[~g.guild.isin(['','unresolved'])];g=g[~g.visitor_key.duplicated(keep=False)];registry=g.set_index('visitor_key').guild.to_dict()
    # The recovered v164/v165 originals are verified against the acquisition receipt.
    check(s/'v164');check(s/'v165')
    ns=dict(globals());load_funcs(164,'sources.py',{'ANCHORS','named','guild','additional_network','emln'},ns)
    d,au=ns['additional_network'](s/'v164',gpkg,registry);loc.append(d[['island_id']+COL]);receipt['v164_named']={'counts':audit(d),'audit':au}
    d,au=ns['emln'](s/'v164',gpkg,registry);loc.append(d[['island_id']+COL]);receipt['EMLN']={'counts':audit(d),'audit':au}
    # v165 parser uses folder name v165_sources. Symlink resolved original source files, no network.
    pp=s/'v165_sources'
    if not pp.exists():pp.symlink_to((s/'v165').resolve(),target_is_directory=True)
    ns=dict(globals(),guild=ns['guild']);load_funcs(165,'expand.py',{'ANCHORS','SOUTH','NORTH','named','locality','networks'},ns)
    d,au=ns['networks'](s,gpkg,registry);loc.append(d[['island_id']+COL]);receipt['v165']={'counts':audit(d),'audit':au}
    # Independent bee functional traits, original observed records (never model filled).
    z,r=unseal(s/'pollimetry.zip',key);m=measured_traits(z);m.to_csv(dest/'visitor_traits.csv.gz',index=False);receipt['pollimetry']={k:int(m[k].notna().sum()) for k in ['mass','itd','body_length','tongue']}
    local=pd.concat(loc,ignore_index=True).drop_duplicates();union=pd.concat(raw+[local[COL]],ignore_index=True).drop_duplicates()
    receipt['global_union']=audit(union);receipt['local_union']=audit(local)
    local.to_csv(dest/'local.csv.gz',index=False);union.to_csv(dest/'global.csv.gz',index=False)
    (dest/'receipt.json').write_text(json.dumps(receipt,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    print('SOURCE READY',receipt['global_union'],receipt['local_union'],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
