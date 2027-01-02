"""DoPI 2 exact-coordinate, direct-observation filters. Missing interaction count
is an explicit reported presence only, not an invented count. Unknown/restricted
sampling scope excluded from full-community FD pool."""
import pathlib,sys,json,numpy as np,pandas as pd
from integrate215 import P,O,exact_points,taxguild,named
def main():
 q=pd.read_csv(P/'v215_dopi/macaronesia_candidates.csv.gz',low_memory=False)
 n0=len(q);q=q[q.methodology.eq('DO')].copy();count=pd.to_numeric(q.interactions,errors='coerce');q=q[count.isna()|count.gt(0)].copy()
 for k in ['latitude','longitude']:q[k]=pd.to_numeric(q[k],errors='coerce')
 q=q[q.latitude.between(-90,90)&q.longitude.between(-180,180)]
 q['species']=q.plant_species.fillna('').str.strip();q['label']=q.pollinator_species.fillna('').str.strip()
 q=q[q.species.map(named)&q.label.map(named)].copy()
 pts=q[['latitude','longitude']].drop_duplicates().reset_index(drop=True);pts['point_id']=pts.index
 q=q.merge(pts,on=['latitude','longitude']).merge(exact_points(pts),on='point_id')
 q['guild']=[taxguild(o,g,f) if pd.notna(f) or o!='Hymenoptera' else 'unresolved' for o,g,f in zip(q.pollinator_order,q.label.str.split().str[0],q.pollinator_family)]
 q['survey']=q.doi.fillna(q.publication).astype(str)+':'+q.latitude.astype(str)+':'+q.longitude.astype(str)
 q['scope']=np.where(q.pollinator_survey.eq('All')&q.plant_survey.eq('All'),'whole','restricted')
 cols=['island_id','species','label','guild','survey']
 for k,x in q.groupby('scope'):x[cols].to_csv(O/f'dopi_{k}_candidates.csv.gz',index=False)
 receipt={'candidates':n0,'exact_named_direct_island_rows':len(q),'islands':q.island_id.nunique(),'source_publications':q.publication.nunique(),'scope':q.scope.value_counts().to_dict(),'missing_count_reported_presences':int(q.interactions.isna().sum())}
 (O/'dopi215_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
if __name__=='__main__':main()
