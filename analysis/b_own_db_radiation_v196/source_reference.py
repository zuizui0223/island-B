"""Published Ogasawara network: within-source geographic reference.
No native status inferred. Geographic pairs pooled across mixed invasion treatments;
descriptive only, not an endemic species comparison or independent global fit."""
import argparse,pathlib,json,itertools,gzip
import pandas as pd,numpy as np
def guild(r):
    if r.Ord_Fam=='Apoidea' and r.visitor.split()[0] in ['Apis','Heriades','Xylocopa','Ceratina','Lithurgus','Hylaeus','Megachile']:return 'bee'
    if r.Ord_Fam in ['Wasps','Formicidae']:return 'nonbee_hymenoptera'
    if r.Order in ['Lepidoptera','Diptera','Coleoptera']:return r.Order
    if r.Clase=='Aves':return 'bird'
def dist(a,b):
    d=1-len(a[0]&b[0])/len(a[0]|b[0]);k=set(a[1])|set(b[1]);h=np.sqrt(sum((np.sqrt(a[1].get(g,0))-np.sqrt(b[1].get(g,0)))**2 for g in k)/2)
    return d,h
def main(o):
    d=pd.read_csv(o/'ogasawara_observed_source.csv.gz')
    d=d.dropna(subset=['plant','visitor']);d['guild']=[guild(r) for r in d.itertuples()];d=d.dropna(subset=['guild']);d['genus']=d.plant.str.split().str[0]
    out={}
    for cutoff in [1,2,3]:
        profiles={}
        for (i,g,p),q in d.groupby(['Island','genus','plant']):
            q=q[['visitor','guild']].drop_duplicates();num=q.visitor.nunique()
            if num>=cutoff and len(q)==num:profiles[(i,g,p)]=(set(q.visitor),q.guild.value_counts(normalize=True).to_dict())
        rows=[]
        for a,b in itertools.combinations(profiles,2):
            if a[0]==b[0] or a[1]!=b[1]:continue
            jj,hh=dist(profiles[a],profiles[b]);rows.append(('|'.join(sorted([a[0],b[0]])),a[1],a[2]==b[2],jj,hh))
        q=pd.DataFrame(rows,columns=['island_pair','genus','same','jaccard','hellinger'])
        z=q.groupby(['island_pair','genus','same'])[['jaccard','hellinger']].mean().reset_index()
        s=z[z.same];t=z[~z.same];u=t.merge(s,on=['island_pair','genus'],suffixes=('','_same'))
        out[str(cutoff)]={'species_island_profiles':len(profiles),'same_species_pairs':int(q.same.sum()),'different_congener_pairs':int((~q.same).sum()),'matched_pair_genus_units':len(u),'matched_island_pairs':u.island_pair.nunique(),'matched_genera':u.genus.nunique(),'mean_excess':{m:float((u[m]-u[m+'_same']).mean()) if len(u) else None for m in ['jaccard','hellinger']}}
    (o/'source_reference.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--out',type=pathlib.Path,required=True);main(a.parse_args().out)
