from sample import sample,pd
families=set('Canellaceae Winteraceae Aristolochiaceae Piperaceae Saururaceae Hydnoraceae Lactoridaceae Calycanthaceae Siparunaceae Gomortegaceae Atherospermataceae Hernandiaceae Monimiaceae Lauraceae Myristicaceae Magnoliaceae Degeneriaceae Himantandraceae Eupomatiaceae Annonaceae'.split())
def counts():
 d=pd.read_csv('v22/flora_private.csv',dtype={'id':str})
 f=set(sample('ALLMB','MA').species)|set(sample('ALLOTB','MA').species)
 d=d[~d.id.isin(d[d.accepted_species.isin(f)].id.dropna())].dropna(subset=['id'])
 mag=d.family.isin(families)
 bad=d.status_conflict|d.origin_status.eq('introduced')|d.alien
 bad=bad.groupby([d.island_id,d.id]).transform('max')
 native=d.origin_status.eq('native')&~bad
 proxy=d.in_range&~bad
 out=d.groupby('island_id').region.first().to_frame()
 for k,v in [('tag',native),('dual',native&proxy),('range',proxy)]:
    for suff,mask in [('',mag),('_other',~mag),('_trim',mag&~d.family.isin(['Myristicaceae','Lauraceae']))]:
        out[k+suff]=d[v&mask].groupby('island_id').id.nunique().reindex(out.index,fill_value=0)
    out.loc[out[k]+out[k+'_other']==0,[k,k+'_other',k+'_trim']]=float('nan')
 return out
if __name__=='__main__':print(counts().to_string(index=False))
