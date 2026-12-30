"""Download original Smith & Brown 2018 v0.1 GenBank-only dated trees.
Public release metadata, no private species roster uploaded. Primary GBOTB;
independent backbone arrangement GBMB sensitivity (same underlying loci).
"""
import argparse,hashlib,io,json,pathlib,tarfile,zipfile,re
import requests
from Bio import Phylo
RELEASE='https://api.github.com/repos/FePhyFoFum/big_seed_plant_trees/releases/tags/v0.1'
NAMES={'GBOTB.tre':79881,'GBMB.tre':79874}
def sha(b):return hashlib.sha256(b).hexdigest()
def obtain(out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=True)
    rr=requests.get(RELEASE,timeout=60);rr.raise_for_status();r=rr.json();assert r['tag_name']=='v0.1'
    assets=r['assets'];receipt={'doi':'10.1002/ajb2.1019','release':r['html_url'],'tag':r['tag_name'],'release_id':r['id'],'assets':[],'trees':{}}
    for a in assets:
        url=a['browser_download_url'];name=a['name'];print('release asset',name,a['size'],flush=True)
        # Assets from exact original release, no alternate taxonomy-grafted tree.
        if not (name.lower().endswith(('.zip','.tar.gz','.tgz','.tar','.tre','.newick','.nwk','.gz'))):continue
        x=requests.get(url,timeout=(30,240));x.raise_for_status();b=x.content;assert len(b)==a['size']
        receipt['assets'].append({'name':name,'asset_id':a['id'],'bytes':len(b),'sha256':sha(b),'url':url})
        files={}
        if name.lower().endswith('.zip'):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                for n in z.namelist():
                    if pathlib.PurePosixPath(n).name in NAMES:files[pathlib.PurePosixPath(n).name]=z.read(n)
        elif name.lower().endswith(('.tar.gz','.tgz','.tar')):
            with tarfile.open(fileobj=io.BytesIO(b)) as t:
                for m in t:
                    if m.isfile() and pathlib.PurePosixPath(m.name).name in NAMES:files[pathlib.PurePosixPath(m.name).name]=t.extractfile(m).read()
        elif name in NAMES:files[name]=b
        elif name.endswith('.gz') and name[:-3] in NAMES:
            import gzip;files[name[:-3]]=gzip.decompress(b)
        for n,data in files.items():
            assert n not in receipt['trees']
            tree=Phylo.read(io.StringIO(data.decode()),'newick');tips=tree.get_terminals();assert len(tips)==NAMES[n]
            depths=tree.depths();ds=[depths[t] for t in tips];lengths=[c.branch_length for c in tree.find_clades() if c is not tree.root]
            assert all(v is not None and v>=0 for v in lengths)
            rec={'tips':len(tips),'unique_tip_labels':len(set(t.name for t in tips)),'root_tip_min':min(ds),'root_tip_max':max(ds),'sha256':sha(data),'bytes':len(data),'positive_edge_count':sum(v>0 for v in lengths),'zero_edge_count':sum(v==0 for v in lengths)}
            receipt['trees'][n]=rec;(out/n).write_bytes(data);print(n,rec,flush=True)
        if set(receipt['trees'])==set(NAMES):break
    assert set(receipt['trees'])==set(NAMES),receipt
    (out/'source_receipt.json').write_text(json.dumps(receipt,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);obtain(p.parse_args().out)
