"""Independent observed replacement summary on exactly the same pair support.
Use cross-draw identity/function decomposition (not subtract unlike Jaccard
and Hellinger distances). Equal island-pair weight across genus units."""
import pandas as pd,numpy as np,json,pathlib
P=pathlib.Path('private_inputs');O=P/'v208_owner'
q=pd.read_csv(O/'pair_carrier.csv.gz',low_memory=False)
out={}
for origin,z in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
 for scope,w in [('all',z[~z.conspecific]),('strict',z[z.strict]),('same_species',z[z.conspecific]),('disjoint',z[z.disjoint])]:
  for m in [1,2,3]:
   a=w[w.degree.ge(m)].dropna(subset=['guild_cross','replacement','identity_equal'])
   if not len(a):continue
   assert np.allclose(a.guild_cross+a.replacement+a.identity_equal,1)
   g=a.groupby(['island_id','genus'])[['guild_cross','replacement','identity_equal','guild','identity']].mean().reset_index()
   wt=1/g.groupby('island_id').island_id.transform('size')
   a0=dict(pairs=len(a),units=len(g),island_pairs=a.island_id.nunique(),genera=a.genus.nunique(),archipelagos=a.block.nunique(),no_shared_taxon=int(a.identity.eq(1).sum()),identical_guild_composition=int(a.guild.lt(1e-10).sum()),no_shared_taxon_identical_guild=int((a.identity.eq(1)&a.guild.lt(1e-10)).sum()))
   for k in ['guild_cross','replacement','identity_equal','guild','identity']:a0[k]=float(np.average(g[k],weights=wt))
   a0['within_function_fraction_of_replacement']=float(a0['replacement']/(1-a0['identity_equal'])) if a0['identity_equal']<1 else None
   for k in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form']:
    b=a[a[k].notna()&a.climate.notna()]
    a0[k]={'pairs':len(b),'different':int(b[k].gt(0).sum()),'genera':b.genus.nunique(),'archipelagos':b.block.nunique()}
   out[f'{origin}/{scope}/m{m}']=a0
(O/'replacement_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
for k in ['all/all/m2','oceanic/all/m2','oceanic/strict/m1','oceanic/strict/m2','oceanic/same_species/m2']:print(k,out.get(k))
