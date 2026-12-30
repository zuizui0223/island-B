"""Independent CI acquisition, source fingerprints; never sends the own floristic DB."""
import hashlib,json,pathlib,csv,io,urllib.request
GLO='https://raw.githubusercontent.com/idiv-biodiversity/pollen-limitation-data-descriptor/abbe193770981b2c61713e75a0f01e004bdded8e/Output/GloPL.csv'
GSH='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
RSH='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B-v163-source-verification'}),timeout=40) as r:return r.read()
def check(urls,sha,name,out):
    tries=[]
    for u in urls:
        try:
            b=get(u);h=hashlib.sha256(b).hexdigest()
            if h!=sha:tries.append({'url':u,'status':'hash_mismatch','sha256':h});continue
            (out/name).write_bytes(b)
            return {'status':'verified','url':u,'sha256':h,'bytes':len(b),'attempts':tries}
        except Exception as e:tries.append({'url':u,'status':type(e).__name__,'message':str(e)[:250]})
    return {'status':'not_acquired','attempts':tries}
def main():
    out=pathlib.Path('v163-public');out.mkdir(exist_ok=True)
    g=check([GLO],GSH,'GloPL.csv',out)
    if g['status']=='verified':
        rows=list(csv.DictReader(io.StringIO((out/'GloPL.csv').read_bytes().decode('latin1'))))
        assert len(rows)==2969;g['experiments']=len(rows);g['accepted_species']=len(set(x['Species_accepted_names'] for x in rows));assert g['accepted_species']==1265
    r=check(['https://api.figshare.com/v2/file/download/28041726','https://figshare.com/ndownloader/files/28041726'],RSH,'S3_pc_publish.csv',out)
    if r['status']=='verified':
        rows=list(csv.DictReader(io.StringIO((out/'S3_pc_publish.csv').read_bytes().decode('latin1'))))
        assert len(rows)==1528;good=0
        for row in rows:
            k=row['pc.comb.fec.var']
            a,o=float(row['auto.'+k+'.x']),float(row['open.'+k+'.x'])
            if o<=0:continue
            assert abs(max(0,min(1,1-a/o))-float(row['pc.comb.r']))<1e-9
            good+=1
        assert good==1504;r['records']=len(rows);r['raw_ratio_verified']=good
    ebase='https://raw.githubusercontent.com/Ecological-Complexity-Lab/emln/e66e8702910728358e71f7814d01afd3c7b00c30/data/'
    epins={'emln60_spatial_trojelsgaard_2015.rda':'e4f046f2cce1f84b4513e79611c731fe7cda37c94be1a0dab1726b901a30ddc2','emln71_temporal_perturbation_kaiser_bunbury_2009.rda':'89f5acf9a746975c42583a3cd329d5aa604a9b5e5f49534bdeb5168e4fa13e2b'}
    e={n:check([ebase+n],h,n,out) for n,h in epins.items()}
    result={'GloPL':g,'Rodger_full_original':r,'EMLN':e}
    (out/'receipt.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))
    # All pinned originals must be recovered and verified.
    if g['status']!='verified' or r['status']!='verified' or any(x['status']!='verified' for x in e.values()):raise SystemExit('One or more pinned originals not verified on runner')
if __name__=='__main__':main()
