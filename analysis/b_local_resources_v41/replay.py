import json
from pathlib import Path
r=json.loads(Path(__file__).with_name('results.json').read_text())
assert r['reference']==dict(species=2214,profiles=102,rare_profiles=37)
j=r['mallorca_join']
assert j['matched_positive_plant_contexts']==j['identical_merger']+j['exact_date_rescued']
assert j['matched_positive_plant_contexts']<=j['positive_plant_contexts']
assert j['static_gps_sites']<=j['sites']
for k in ['frozen','audited']:
 assert r[k]['rare_matched_contexts']<=r[k]['rare_positive_contexts']
 assert r[k]['primary_rare_positive_rows']<=r[k]['rare_matched_contexts']
 assert r[k]['rare_positive_contexts']<=r[k+'_site_id_sensitivity']['rare_positive_contexts']
assert r['audited']['rare_positive_contexts']==0
assert r['mahe_trait_overlap']['definitely_rare_rows']==0
assert r['mahe_public']['positive_denominator_rows']==r['mahe_public']['rows']
print('Aggregate gates verified; no eligible rare visitation-rate contrast.')
