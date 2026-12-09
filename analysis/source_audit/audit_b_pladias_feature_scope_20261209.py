"""Owner-local Pladias source audit; never export species/trait rows.
Use the restored archive and pinned historic checkout, custody scripts on
PYTHONPATH, and an optional owner-local current-source observation list.
The feature mapping is authenticated from public restart_pladias_reviewed_
20260907.json (blob 725fe52fe00523bc226f116c1ed35d5dc6057803).
"""
import argparse, collections, hashlib, json, os, tempfile, zipfile
from pathlib import Path
import pandas as pd
import run_b_trait_evidence_tier_overlap_20261209 as prior
import run_island_b_historical_legacy_schema_recovery as legacy
from run_island_b_native_status_budget import INPUTS, TRAITS
from run_b_trait_evidence_tier_overlap_offline_20261209 import ZIP_SHA, extract_verified, sha
from run_island_b_historical_trait_packet_audit import blob, validurl

ATOMIC = 'trait-source/direct_species_trait_ledger.csv.gz'
SNAPSHOT = 'snapshot/chapter1_trait_ledger_direct_only.csv.gz'
MEMBER_HASHES = {
    ATOMIC: '7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577',
    SNAPSHOT: 'd7d6a0372ce7f3ebe958047a222ae0504f01564e364f93bab360273235c6661b',
}
FEATURES = {
    'pladias:feature:319:641bb97c4472e29264c10f5d': 'flower_primary_color',
    'pladias:feature:323:ee062f3f6427cb134d901f04': 'inflorescence_display',
    'pladias:feature:9:1899667812903838d03fe440': 'floral_symmetry',
    'pladias:feature:7:890e3c1e6c0650cb63d8205c': 'floral_form',
}
# Exact singleton subset of the pinned Pladias importer; unmapped values hold.
# No attempt to collapse multistate observations or infer from relatives.
SINGLETON = {
    'flower_primary_color': {'blue': 'blue_purple', 'white': 'white'},
    'floral_symmetry': {'actinomorphic': 'actinomorphic', 'zygomorphic': 'zygomorphic'},
    'floral_form': {'funnel-shaped': 'funnel_trumpet'},
}

def disposition(trait, tokens):
    own = {x for x in tokens if FEATURES.get(x) == trait}
    other = tokens - own
    return own, other

def counts(keys, token_map, B, quality):
    c = collections.Counter({'provider_pointer': 0, 'matching_feature': 0,
                             'mixed_features': 0, 'other_features_only': 0,
                             'any_other_feature': 0, 'matching_feature_and_quality': 0})
    for k in keys:
        p = token_map.get(k, set())
        if not p: continue
        own, other = disposition(k[1], p)
        c['provider_pointer'] += 1
        c['matching_feature'] += bool(own)
        c['mixed_features'] += bool(own and other)
        c['other_features_only'] += not own
        c['any_other_feature'] += bool(other)
        c['matching_feature_and_quality'] += bool(own) and k in quality
    return dict(c)

def fixture():
    correct = next(t for t, n in FEATURES.items() if n == 'floral_form')
    unrelated = next(t for t, n in FEATURES.items() if n == 'inflorescence_display')
    assert disposition('floral_form', {correct, unrelated}) == ({correct}, {unrelated})
    assert not disposition('floral_symmetry', {correct})[0]
    assert 'pink-violet' not in SINGLETON['flower_primary_color']

def run(archive, historical, observations=None):
    fixture()
    assert sha(archive) == ZIP_SHA
    assert all(blob(Path(m.__file__)) == h for m, h in prior.PINS.items())
    with tempfile.TemporaryDirectory(prefix='b-pladias-private-') as tmp:
        root = Path(tmp)
        extract_verified(archive, root, INPUTS)
        out, (B, L) = prior.instrument(legacy, '(B,old_kept|new)')(root, historical)
    assert len(B) == 6702 and len(L) == 2871
    assert out['union_old_and_legacy_exact_state_quality_locator']['cells'] == 2871
    missing = set(B) - L
    P, Q, full = {}, {}, collections.defaultdict(set)
    covered = set()
    with zipfile.ZipFile(archive) as z:
        for member in (ATOMIC, SNAPSHOT):
            assert hashlib.sha256(z.read(member)).hexdigest() == MEMBER_HASHES[member]
            P[member], Q[member] = {}, set()
            frame = pd.read_csv(z.open(member), compression='gzip', dtype=str, keep_default_na=False)
            assert not frame.duplicated(['accepted_species','trait_name']).any()
            for r in frame.to_dict('records'):
                k = r['accepted_species'], r['trait_name']
                if k not in missing or r['normalized_value'] != B[k][0]: continue
                if member == ATOMIC and json.loads(r['state_set']) != [B[k][0]]: continue
                tokens = {t.strip() for t in r['source_lineages'].split('|') if t.strip()}
                covered.add(k)
                full[k] |= tokens
                p = {t for t in tokens if t.startswith('pladias:')}
                assert p <= set(FEATURES), 'unknown Pladias feature token'
                if p: P[member][k] = p
                if r['quality'] == B[k][1]: Q[member].add(k)
    assert len(missing) == 3831 and len(covered) == 3612
    scope = set(P[ATOMIC]) | set(P[SNAPSHOT])
    union = {k: P[ATOMIC].get(k,set()) | P[SNAPSHOT].get(k,set()) for k in scope}
    assert len(scope) == 1609
    results = {m: counts(scope,P[m],B,Q[m]) for m in (ATOMIC,SNAPSHOT)}
    assert results[ATOMIC]['provider_pointer'] == results[ATOMIC]['matching_feature'] == 1588
    assert results[ATOMIC]['any_other_feature'] == 0
    assert results[SNAPSHOT]['mixed_features'] == 926 and results[SNAPSHOT]['other_features_only'] == 21
    missing_correct = {k for k in scope if not disposition(k[1],union[k])[0]}
    assert len(missing_correct) == 21
    no_other_family = {k for k in missing_correct if all(t.startswith('pladias:') for t in full[k])}
    assert not no_other_family
    pilot = collections.Counter()
    checked_species = set()
    if observations:
        rows = json.loads(observations.read_bytes())
        seen = set()
        for r in rows:
            k = (r['species'], r['trait'])
            assert k not in seen and validurl(r['url']) and r['source_taxon']==r['species']
            seen.add(k)
            if k not in scope: continue
            assert r['retrieval_kind'] == 'provider_public_page_read'
            checked_species.add(k[0]); pilot['checked'] += 1
            v = SINGLETON.get(k[1],{}).get(r['raw_value'])
            if v is None: pilot['unmapped_hold'] += 1
            elif v == B[k][0]: pilot['current_source_value_matches'] += 1
            else: pilot['different_value_hold'] += 1
            pilot['matching_feature_pointer'] += bool(disposition(k[1],union[k])[0])
            pilot['checked_'+k[1]] += 1
    return {
        'reference_cells': len(B), 'historical_locator_cells':len(L), 'complement_cells':len(missing),
        'scope_species':len({k[0] for k in scope}), 'scope_cells':len(scope),
        'pladias_only_family_cells':sum(all(t.startswith('pladias:') for t in full[k]) for k in scope),
        'representation_counts':results,
        'combined_by_trait': {t:counts({k for k in scope if k[1]==t},union,B,Q[ATOMIC]|Q[SNAPSHOT]) for t in TRAITS},
        'other_feature_only_cells':len(missing_correct),
        'other_feature_only_without_alternative_family':len(no_other_family),
        'current_source_pilot':dict(pilot), 'current_source_pilot_species':len(checked_species),
        'current_source_pilot_representative':False,
        'archive_sha256':ZIP_SHA, 'member_sha256':MEMBER_HASHES,
        'feature_mapping_public_blob':'725fe52fe00523bc226f116c1ed35d5dc6057803',
        'new_original_selected_lineage_cells_certified':0, 'new_redistribution_permission_cells_certified':0,
        'new_biological_fits':0,'new_trait_labels':0,'protected_identifiers_exported':False,
    }

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for n in ('archive','historical','observations','output'): p.add_argument('--'+n,type=Path)
    p.add_argument('--test-only',action='store_true'); a=p.parse_args();fixture()
    if not a.test_only:
        os.umask(0o077)
        assert a.archive and a.historical and a.output and not a.output.exists()
        result=run(a.archive,a.historical,a.observations)
        a.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
        print('Aggregate-only audit completed')
