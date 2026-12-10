#!/usr/bin/env python3
"""Author-local verification of already fitted panel aggregates, not a refit.
Keep source companion in authorized custody; export only the non-identifying receipt.
"""
import argparse,collections,csv,hashlib,io,itertools,json,math,os,re,zipfile
from pathlib import Path
OUTER='8f3bd4e30c1401b2372e719454c3257d095120957603f2e3639b3a380fea3ad2'
INNER='c8a96396cfe8b6a3df6ebe70511911b4e4a5a6578b00c6ef3a9c7194c764a226'
KIT='55a8ffa41d86a1c5d66c7837f342b2be4ae58b431482e6508b5a65101e8c8365'
INTERNAL='Table_S11d_joint_prediction_all_panels.csv'
EXTERNAL='Table_S11e_external_prediction_all_panels.csv'
HASHES={INTERNAL:'d555269f572e065eeb51a5e87550da310dfb3b484d5090cb5bba015937694516',EXTERNAL:'ecf7e8cb2e11e7e65d02d03ed80a35326bf8d188a04c55616efff5eb5492781b'}
SCOPES={'strict':'Exact atomic Direct','axis':'Axis-level Direct','high':'High only','native':'Literal native','strict_n30':'Exact atomic Direct, ≥30'}
REGIONS={'northern_midlatitude':'Northern midlatitude','northern_high_latitude':'Northern high latitude','tropical':'Tropical','southern_extratropical':'Southern extratropical'}
TRAITS=('plain_colour','generalized_form','actinomorphic_symmetry','shallow_open_tube')
METRICS=('profile_squared_error','log_loss','association_squared_error')
def sha(b):return hashlib.sha256(b).hexdigest()
def unpack(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=z.namelist();assert len(names)==len(set(names)) and z.testzip() is None
        return {n:z.read(n) for n in names}
def csvlist(b):return list(csv.reader(io.StringIO(b.decode('utf-8'))))
def records(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8'))))
def close(a,b):return math.isclose(a,b,abs_tol=1e-10,rel_tol=0)
def cols(s):return [c.strip() for c in s.split('|')[1:-1]]
def main(companion,kit):
    raw=companion.read_bytes();assert sha(raw)==OUTER
    z=unpack(raw);assert set(z)=={'B_PREDICTION_AGGREGATES_AUTHOR_ONLY.zip'}
    inner=z[next(iter(z))];assert sha(inner)==INNER
    z=unpack(inner);m=json.loads(z['MANIFEST.json']);assert set(z)==set(m['files'])|{'MANIFEST.json'}
    assert m['moved_panel_rows']==150 and not m['cross_repo_release_approved'] and not m['new_fit']
    for n,s in m['files'].items():assert (len(z[n]),sha(z[n]))==(s['bytes'],s['sha256'])
    for n,h in HASHES.items():assert sha(z[n])==h
    d,e=records(z[INTERNAL]),records(z[EXTERNAL]);assert len(d)==120 and len(e)==30
    keys=[(r['scope'],tuple(json.loads(r['pair'])),r['region']) for r in d]
    assert len(set(keys))==120 and set(keys)==set(itertools.product(SCOPES,itertools.combinations(TRAITS,2),REGIONS))
    ext_scopes=('primary','n5','strict_native','unannotated','publisher_binary')
    ek=[(r['scope'],r['pair'],r['region']) for r in e]
    assert len(set(ek))==30 and set(ek)==set(itertools.product(ext_scopes,('flower_colour_symmetry','flower_shape_symmetry'),('north','tropical','south')))
    status_counts={};fit=[];extfit=[]
    for rs,good,tag,n,b,sc,first in ((d,fit,'internal','islands','blocks','scored_islands','gains'),(e,extfit,'external','eligible_targets','blocks','scored_targets','block_equal_gain')):
        for r in rs:
            yes=int(r[n])>=50 and int(r[b])>=10 and int(r[sc])==int(r[n])
            assert r['status']==('fit' if yes else 'insufficient_target_support')
            vals=list(r.values())[list(r).index(first):]
            assert all(vals) if yes else not any(vals)
            if yes:good.append(r)
        status_counts[tag]=dict(collections.Counter(r['status'] for r in rs))
    assert len(fit)==83 and len(extfit)==5
    errors=[];algebra_checks=0
    for r in fit:
        s=json.loads(r['stratified_or']);c=json.loads(r['common_or_comparison']);g=json.loads(r['gains'])
        for k,t in enumerate(METRICS):assert close(c['metrics'][t]['block_equal_mean'][2],g['block_equal_mean'][k])
        for v in (c,s['matched_independence'],s['pooled_OR']):
            for k in METRICS:
                t=v['metrics'][k]
                for fld in ('block_equal_mean','island_equal_mean'):
                    a,b,ab=t[fld];errors.append(abs(a+b-ab));algebra_checks+=1
                a,b,ab=t['island_equal_mean'];x,y,w=v['model_means'][k]
                errors.extend((abs(x-y-a),abs(y-w-b),abs(x-w-ab)));algebra_checks+=3
    assert max(errors)<=1e-10
    s21=[];scope_summary={};orig_summary={}
    for scope,label in SCOPES.items():
        f=[r for r in fit if r['scope']==scope];v=[json.loads(r['stratified_or'])['matched_independence'] for r in f]
        stats=[(sum(all(x['metrics'][k]['block_equal_mean'][i]>0 for k in METRICS[:2]) for x in v),sum(all(x['metrics'][k]['fixed_fold_range_025_975'][i][0]>0 for k in METRICS[:2]) for x in v)) for i in range(3)]
        slope=sum(x['slope_audit']['association']['error_gain'][2]>0 for x in v)
        s21.append([label,f'{len(f)}/24',*[f'{a} ({b})' for a,b in stats],str(slope)])
        scope_summary[scope]={'fit':len(f),'positive_both_and_lower_ranges_positive':stats,'matched_slope_improved':slope}
        orig_summary[scope]={'both_positive':sum(all(x>0 for x in json.loads(r['gains'])['block_equal_mean'][:2]) for r in f),'both_lower_positive':sum(all(x[0]>0 for x in json.loads(r['gains'])['fixed_fold_range_025_975'][:2]) for r in f),'slope_improved':sum(json.loads(r['slope_audit'])['association']['absolute_slope_error_gain']>0 for r in f)}
    assert orig_summary['strict']=={'both_positive':13,'both_lower_positive':10,'slope_improved':9}
    strict=[r for r in fit if r['scope']=='strict'];ss=[json.loads(r['stratified_or']) for r in strict]
    genus=sum(all(x[1]>0 for x in s['matched_independence']['genus_equal_proper_score_gains']) for s in ss)
    pooled=sum(all(s['pooled_OR']['metrics'][k]['block_equal_mean'][0]>0 for k in METRICS[:2]) for s in ss)
    assert (genus,pooled)==(11,4)
    s22=[];ratios=[];wrong=0;cs_positive=0;genus_negative=0;informative=[]
    for reg,label in REGIONS.items():
        r=next(r for r in strict if r['region']==reg and json.loads(r['pair'])==['plain_colour','actinomorphic_symmetry'])
        v=json.loads(r['stratified_or']);x=v['matched_independence'];g=json.loads(r['gains']);cs_positive+=all(y>0 for y in g['block_equal_mean'][:2])
        vals=[*x['metrics'][METRICS[0]]['block_equal_mean'][:2],*x['metrics'][METRICS[1]]['block_equal_mean'][:2],x['genus_equal_proper_score_gains'][0][1]]
        genus_negative+=vals[-1]<0;s22.append([label,r['islands'],*[f'{y:.5f}' for y in vals]])
        a,b,ab=json.loads(r['common_or_comparison'])['metrics'][METRICS[0]]['block_equal_mean'];ratios.append(100*a/ab)
        s=x['slope_audit']['association'];wrong+=s['observed']*s['predicted'][2]<0;informative.extend(v['fold_support']['informative_genera'])
    assert (cs_positive,genus_negative,wrong)==(4,3,3) and [round(min(ratios),1),round(max(ratios),1)]==[78.7,97.6]
    assert min(informative)==10 and max(informative)==18
    primary=[r for r in extfit if r['scope']=='primary'];assert len(primary)==1
    r=primary[0];assert (r['region'],r['pair'],r['eligible_targets'],r['blocks'])==('north','flower_colour_symmetry','71','35')
    ep=[*json.loads(r['block_equal_gain'])[:2],json.loads(r['genus_equal_gain'])[0]];assert [f'{x:.5f}' for x in ep]==['0.00663','0.01910','-0.00154']
    n5=[r for r in extfit if r['scope']=='n5'];assert {(r['region'],r['eligible_targets']) for r in n5}=={('north','106'),('tropical','56')} and all(all(x>0 for x in json.loads(r['block_equal_gain'])[:2]) for r in n5)
    kraw=kit.read_bytes();assert sha(kraw)==KIT;k=unpack(kraw)
    km=json.loads(k['KIT_MANIFEST.json']);assert set(k)==set(km['files'])|{'KIT_MANIFEST.json'}
    for n,v in km['files'].items():assert (len(k[n]),sha(k[n]))==(v['bytes'],v['sha256'])
    si=k['manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md'];assert hashlib.sha1(f'blob {len(si)}\0'.encode()+si).hexdigest()=='c86b615246693ecde1565e2fb23f16e6ba4be5e1'
    tab=[m[0].rstrip().splitlines() for m in re.finditer(r'(?:^\|[^\n]*\|\r?\n)+',si.decode(),re.M)];assert len(tab)==25
    for i,rows in ((20,s21),(21,s22)):
        assert [cols(x) for x in tab[i][2:]]==rows
        assert csvlist(k[f'TABLES/S{i+1}.csv'])[1:]==rows
    assert csvlist(k['figures/joint_repertoire_review/figure_5.csv'])[1:]==s22
    return {'source_run':47774068840,'source_artifact':16038274549,'outer_sha256':OUTER,'inner_sha256':INNER,'source_table_hashes':HASHES,'manifest_members_verified':len(m['files']),'source_companion_bytes_verified':True,'kit_sha256':KIT,'kit_manifest_members_verified':len(km['files']),'source_panel_status':status_counts,'all_planned_slots_and_support_checked':150,'internal_comparator_algebra_checks':algebra_checks,'max_abs_algebra_error':max(errors),'S21_all_rows_exact':len(s21),'S22_all_rows_exact':len(s22),'figure5_matches_source':True,'scope_summary':scope_summary,'original_summary':orig_summary,'strict_genus_equal_joint_vs_common_both_positive':genus,'strict_stratified_vs_pooled_both_positive':pooled,'strict_colour_symmetry_pooled_brier_share_percent_range':[round(min(ratios),1),round(max(ratios),1)],'strict_colour_symmetry_wrong_slope_sign':wrong,'strict_colour_symmetry_genus_equal_negative_brier':genus_negative,'external_primary_fit':1,'external_primary_reported_values_exact':True,'external_n5_reported_support_and_sign_exact':True,'external_complete_nested_semantics_verified':False,'aggregate_verification_not_refit':True,'protected_biological_inputs_opened':False,'source_panel_tables_exported':False,'cross_repo_release_approved':False,'reviewer_access_verified':False,'rights_cleared':False,'submitted':False}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--companion',type=Path,required=True);p.add_argument('--kit',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();os.umask(0o077)
    result=main(a.companion,a.kit)
    with a.output.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
