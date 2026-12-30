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
    result={'GloPL':g,'Rodger_full_original':r,'Rodger_fallback':'Owner-local previously verified exclusion snapshot; no natural denominator or coordinates in snapshot.'}
    (out/'receipt.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))
    # Source acquisition status is reported explicitly; optional original endpoint failure is not fabricated.
    if g['status']!='verified':raise SystemExit('GloPL original not verified on runner')
if __name__=='__main__':main()
