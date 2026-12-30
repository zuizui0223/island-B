"""Replay pooled covariance likelihoods and anonymous driver moment fits."""
import argparse,importlib.util,pathlib,math
import numpy as np
import rates as r
import covariance_alt as alt
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v157_verify',ROOT/'b_own_db_radiation_v157'/'verify.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
def likelihood(rec):
    S=np.array(rec['covariance_crossproduct']);df=rec['df']
    assert df>0
    ll=r.logscore({'S':S,'df':df,'ld':rec['logdet_contrast_covariance_sum']},S/df)
    assert np.isclose(ll,rec['loglik'],rtol=1e-9,atol=1e-7),(ll,rec['loglik'])
    return ll
def main(a):
    r.selftest();alt.selftest()
    d=prev.prev.read(a.results);e=prev.prev.read(a.alt)
    assert d['reference']=={'rows':1858,'species_island_rows':10132,'endemic_rows':622}
    assert d['common_exact_binomials']==74895
    assert d['tree_receipt']['doi']=='10.1002/ajb2.1019'
    assert d['tree_receipt']['trees']['GBOTB.tre']['sha256']=='39ea18b8001df7cd23fecb38ee9be7da20940a77d8e958558d448a71e765c22a'
    assert d['tree_receipt']['trees']['GBMB.tre']['sha256']=='cdb6b8c3589a83656bf8308693ecbb8ba9ca2c06b08ac5dd0cae10e15ed1e87d'
    assert d['reference_coverage']['endemic']['tree_matched_unique_species']==210
    assert d['reference_coverage']['endemic']['unique_species']==618
    assert d['ledger_coverage']['endemic']['tree_matched']==3205
    assert d['fixed_OU_half_life_Ma']==10 and d['half_life_grid_Ma']==r.HL
    assert len(d['panels'])==7 and len(e['panels'])==3
    for s in d['strict_clades'].values():
        assert s['candidate_clades']==147 and s['islands']==13 and s['sampled_endemic_tips']==637
        assert s['driver_support']=='insufficient for global rate regression'
    c={'moments':0,'slopes':0};n=0
    for p in d['panels']:
        for k in ('model','count_conditioned_sensitivity','historical_no_LGM'):
            prev.check(p.get(k),r.v.GROUPS,c)
        for b in p['biotic']:
            assert b['baseline']['support']==b['extended']['support']
            prev.check(b['baseline'],r.v.GROUPS,c)
            name=b['relation']
            prev.check(b['extended'],{**r.v.GROUPS,name+'_observed':['observed_'+name]},c)
        for q in p['profiles'].values():
            assert q['n_units']==p['model']['support']['rows']
            records=q['common_alpha_profile'];assert [x['half_life_Ma'] for x in records]==r.HL
            ll=[likelihood(x) for x in records];n+=len(ll);k=int(np.argmax(ll))
            assert q['selected_model']==('BM' if k==0 else 'OU') and q['selected_half_life_Ma']==r.HL[k]
            assert np.isclose(q['composite_loglik_gain_vs_BM'],ll[k]-ll[0])
            assert 0<=q['held_positive_folds']<=q['held_spatial_folds']<=5
    assert list(map(tuple,e['candidate_families']))==alt.C
    for p in e['panels']:
        ref=next(x for x in d['panels'] if x['tree']=='GBOTB.tre' and x['axis']==p['axis'])
        assert p['rows']==ref['model']['support']['rows'] and p['islands']==ref['model']['support']['islands']
        for axis,q in p['profiles'].items():
            assert q['units']==p['rows']
            records=q['profile'];ll=[likelihood(x) for x in records];n+=len(ll)
            assert [(x['family'],x['parameter']) for x in records]==alt.C
            for x,y in zip(records,ref['profiles'][axis]['common_alpha_profile']):
                assert np.isclose(x['loglik'],y['loglik'],rtol=1e-8,atol=1e-7)
            for fam,b in q['best_full_by_family'].items():
                k=max((k for k,x in enumerate(records) if x['family']==fam),key=lambda k:ll[k])
                assert b['parameter']==records[k]['parameter'] and np.isclose(b['loglik'],ll[k])
            for x in q['held_composite_gain'].values():
                assert x['min']<=x['mean_per_contrast']+1e-12<=x['max']+1e-12 and 0<=x['positive_folds']<=x['folds']<=5
    print('PASS',c['moments'],'whole-panel anonymous moment refits;',c['slopes'],'slope/contrast checks;',n,'pooled covariance log-likelihood refits. Private joins/cluster intervals/held predictions computed owner-locally.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--alt',required=True);main(p.parse_args())
