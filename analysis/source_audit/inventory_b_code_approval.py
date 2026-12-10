#!/usr/bin/env python3
"""Bounded code/configuration approval inventory of the frozen B review kit.
No biological data, no network, no permission or file-level legal certification.
"""
import argparse, collections, hashlib, json, re, zipfile
from pathlib import Path, PurePosixPath
KIT_SHA='55a8ffa41d86a1c5d66c7837f342b2be4ae58b431482e6508b5a65101e8c8365'
KIT_COMMIT='b3ad855e8efb6a412da2d0425b4a39f0c5e077bf'
CODE_SUFFIXES={'.py','.mjs','.r','.sh','.yml','.yaml','.txt'}
NOTICE=re.compile(r'^\s*(?:#|//|/\*|\*|<!--)?\s*(?:SPDX-License-Identifier:|Copyright\s*(?:\(c\)|©|[12][0-9]{3})|Licensed under |Permission is hereby granted)',re.I)
def sha(b):return hashlib.sha256(b).hexdigest()
def git_blob(b):return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def scope(p):return (p.startswith(('analysis/','scripts/')) or p=='verify_kit.py') and PurePosixPath(p).suffix.lower() in CODE_SUFFIXES
def inventory(kit):
    assert sha(kit.read_bytes())==KIT_SHA
    with zipfile.ZipFile(kit) as z:
        assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
        m=json.loads(z.read('KIT_MANIFEST.json'));assert m['source_commit']==KIT_COMMIT
        assert len(m['files'])==304 and set(z.namelist())==set(m['files'])|{'KIT_MANIFEST.json'}
        assert not any(m[k] for k in ('rights_cleared','reviewer_access_verified','biological_reestimation_verified','submitted'))
        def get(p):return json.loads(z.read(p))
        for p,f in m['files'].items():
            b=z.read(p);assert sha(b)==f['sha256'] and len(b)==f['bytes']
            if 'git_blob_sha1' in f:assert git_blob(b)==f['git_blob_sha1']
        origins={}
        def add(p,source):
            assert p not in origins and p in m['files'] and scope(p)
            origins[p]=source
        for path in ('analysis/legacy/SOURCE_INVENTORY.json','analysis/legacy/PREDICTION_SOURCE_INVENTORY.json'):
            j=get(path)
            for f in j['files']:
                add(f['destination'],{'classification':'exact_migrated','repository':j['source_repository'],'commit':j['source_commit'],'path':f['source_path'],'original_git_blob':f['git_blob_sha1'],'inventory':path})
        path='analysis/portable/CORE_DEPENDENCIES.json'
        for f in get(path)['files']:
            add(f['destination'],{'classification':'exact_migrated' if f['copy']=='exact' else 'extracted_or_adapted','repository':f['source_repository'],'commit':f['source_commit'],'path':f['source_path'],'original_git_blob':f['source_blob_sha1'],'inventory':path})
        path='analysis/portable/REPLAY_DEPENDENCIES.json'
        for f in get(path)['source_files']:
            add(f['destination'],{'classification':'exact_migrated','repository':f['source_repository'],'commit':f['source_commit'],'path':f['source_path'],'original_git_blob':f['git_blob_sha1'],'inventory':path})
        path='analysis/portable/PREDICTION_DEPENDENCIES.json';j=get(path)
        for f in j['source_files'][:3]:
            p='analysis/portable/prediction/'+PurePosixPath(f['path']).name
            add(p,{'classification':'extracted_or_adapted','repository':j['source_repo'],'commit':j['source_commit'],'path':f['path'],'original_git_blob':f['blob_sha'],'inventory':path})
        add('analysis/portable/prediction/prediction_shared.py',{'classification':'extracted_or_adapted','repository':j['source_repo'],'commit':j['source_commit'],'source_files':j['source_files'][3:],'inventory':path})
        rows=[]
        for p in sorted(x for x in m['files'] if scope(x)):
            b=z.read(p);s=b.decode('utf-8');o=origins.get(p,{'classification':'no_separate_source_map_in_selected_inventories','repository':'not established by these inventories'})
            if o['classification']=='exact_migrated':assert git_blob(b)==o['original_git_blob'],p
            inert=p.startswith('analysis/legacy/') and p.endswith(('.yml.txt','.py.txt'))
            role='inert_archival_recipe_or_source_copy' if inert else 'dependency_declaration' if PurePosixPath(p).name.startswith('requirements') else 'code_or_configuration_not_inert_archive'
            rows.append({'path':p,'bytes':len(b),'sha256':sha(b),'git_blob_sha1':git_blob(b),'role':role,'origin':o,'explicit_notice_line_count':sum(bool(NOTICE.match(l)) for l in s.splitlines()),'approval':'pending','redistribution_authorized':False})
        assert len(rows)==180 and set(origins)<={r['path'] for r in rows}
        req=[]
        for path in ('analysis/portable/requirements.txt','analysis/portable/requirements-replay.txt'):
            for l in z.read(path).decode().splitlines():
                l=l.strip()
                if l and not l.startswith(('-r','#')):
                    assert re.fullmatch(r'[A-Za-z0-9_-]+(?:==[A-Za-z0-9.\-+]+)?',l),l
                    package,_,version=l.partition('==');req.append({'package':package,'pinned_version':version or None,'declaration':path,'package_bundled_by_inventory':False,'licence_review':'pending'})
        assert len({r['package'].lower() for r in req})==len(req)
    counts=lambda v:dict(sorted(collections.Counter(v).items()))
    return {'schema_version':1,'kit_sha256':KIT_SHA,'kit_source_commit':KIT_COMMIT,'manifest_members_verified':304,'scope':'code/config files in exact existing standalone kit only; later audit scripts, manuscript, figures and data not covered','code_config_files':len(rows),'origin_counts':counts(r['origin']['classification'] for r in rows),'mapped_origin_repository_counts':counts(r['origin']['repository'] for r in rows if r['origin']['classification']!='no_separate_source_map_in_selected_inventories'),'role_counts':counts(r['role'] for r in rows),'files_with_detected_explicit_notice':sum(r['explicit_notice_line_count']>0 for r in rows),'notice_scan_is_bounded_regex_not_legal_review':True,'direct_requirements_count':len(req),'pinned_direct_requirements':sum(bool(r['pinned_version']) for r in req),'unpinned_direct_requirements':sum(not r['pinned_version'] for r in req),'transitive_dependency_licences_reviewed':False,'file_level_rights_review_complete':False,'code_licence_selected':False,'code_redistribution_authorized':False,'source_data_rights_cleared':False,'reviewer_access_authorized':False,'submitted':False,'files':rows,'declared_dependencies':req}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kit',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();v=inventory(a.kit)
    with a.output.open('x') as f:json.dump(v,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:x for k,x in v.items() if k not in ('files','declared_dependencies')},sort_keys=True))
