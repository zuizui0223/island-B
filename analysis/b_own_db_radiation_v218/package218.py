import pathlib,json,gzip,base64,hashlib
p=pathlib.Path(__file__).resolve().parent;O=pathlib.Path('private_inputs/v218_owner')
m=json.loads((O/'matched218.json').read_text());c=json.loads((O/'conditional218.json').read_text());g=json.loads((O/'genetic218.json').read_text())
source=json.loads(pathlib.Path('private_inputs/v218_public_tables/receipt.json').read_text())
src={'attempted':len(source),'xml_success':sum(x['ok'] for x in source if x['pmc'].startswith('PMC')),'table_count':sum(x.get('tables',0) for x in source),'pdf_success':source[-1]['ok'],'artifact_id':18439985985,'run':53234053268,'archive_sha256':hashlib.sha256(pathlib.Path('private_inputs/v218_public_tables.zip').read_bytes()).hexdigest()}
v={'receipt':{'matched_fits':len(m['moments']),'conditional_fits':len(c['moments']),'source':src,'v216_carrier':m['source'],'conditioned_pairs':c['conditioned']},'genetics':g,'matched':m,'conditional':c}
d=p/'results';d.mkdir(exist_ok=True);raw=gzip.compress(json.dumps(v,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in d.glob('replay.part*'):f.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(d/f'replay.part{i:03}').write_bytes(base64.b64encode(raw[j:j+45000]))
(d/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'genetics':g,'sources':source,'replay_sha256':hashlib.sha256(raw).hexdigest()},ensure_ascii=False,indent=2))
print(len(raw),len(list(d.glob('replay.part*'))),v['receipt'])
