"""Recover single-island local assignments from published Fontaine data metadata.
Anchor coordinates identify polygon only, never sampling coordinates."""
import argparse,hashlib,json,pathlib,sys
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v161'))
from parse_sources import fontaine,points,K
# All aggregate IDs are from verified original metadata, titles or study locations;
# multiple-island aggregate IDs remain unassigned.
MAP={
 '9':('Honshu',35.03,135.76,'Ashu Kyoto; original metadata'),
 '36':('Mauritius',-20.40,57.46,'10.1016/j.ppees.2009.04.001; Black River Gorges'),
 '46':('Borneo',4.20,114.02,'10.1002/j.1537-2197.1996.tb12762.x; Lambir Hills Sarawak'),
 '47':('Oahu',21.51,-158.21,'Shay et al. 2016 Pacific Science 70:409–429; Kaena Point'),
 '72':('Cuba',20.02,-75.81,'PMID 12189784; Santiago de Cuba'),
 '107':('Kyushu',33.19,131.42,'Yamazaki & Kato 2003; Mt Yufu'),
 '110':('Tasmania',-42.88,147.32,'Hingston 1999 Australian Journal of Zoology 47:361–384; Hobart'),
 '115':('Honshu',35.63,138.37,'Mt Kushigata; original metadata'),
 '116':('Honshu',35.65,136.07,'Nakaikemi Tsuruga; original metadata'),
 '117':('Honshu',35.03,135.78,'Kyoto University campus; original metadata'),
}
def main(p,o):
 f=p/'v176_sources/v165/fontaine_metadata'
 r=json.loads((f.parent/'receipt.json').read_text())
 for row in next(z for z in r if z['source']=='fontaine_metadata')['files']:
    assert hashlib.sha256((f/row['name']).read_bytes()).hexdigest()==row['sha256']
 class Files:
    def open(self,n):return open(f/n,'rb')
 q,_=fontaine(Files());q=q[q.aggreg_id.isin(MAP)].copy()
 a=pd.DataFrame([(k,*v) for k,v in MAP.items()],columns=['aggreg_id','named_island','latitude','longitude','evidence'])
 q=q.merge(a,on='aggreg_id',validate='many_to_one')
 d=points(q,str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
 assert not d[['named_island','island_id']].drop_duplicates().named_island.duplicated().any()
 assert len(d.named_island.unique())==len(a.named_island.unique()), 'anchor not matched'
 local=pd.read_csv(p/'v176_network/local.csv.gz',keep_default_na=False,dtype={'island_id':str})
 k=['island_id']+K;new=d[k].drop_duplicates();union=pd.concat([local,new],ignore_index=True).drop_duplicates()
 oldedges=set(map(tuple,local[['island_id','plant_key','visitor_key']].drop_duplicates().to_numpy()))
 newedges=set(map(tuple,new[['island_id','plant_key','visitor_key']].drop_duplicates().to_numpy()))
 target=p/'v180_network';target.mkdir(exist_ok=True)
 union.to_csv(target/'local.csv.gz',index=False)
 # These records already exist in global Fontaine archive; do not inflate global claims.
 glob=target/'global.csv.gz'
 if not glob.exists():glob.symlink_to((p/'v176_network/global.csv.gz').resolve())
 out={'source':'https://zenodo.org/records/6630184','mapped_aggregates':len(MAP),'mapped_islands':d.named_island.nunique(),
 'old_local_claims':len(local),'new_local_claims':len(union),'added_claims':len(union)-len(local),
 'new_distinct_island_plant_visitor_edges':len(newedges-oldedges),'old_islands':local.island_id.nunique(),'union_islands':union.island_id.nunique(),
 'sources':[{**dict(zip(['aggregate_id','island','anchor_lat','anchor_lon','evidence'],[k,*v])),
   'claims':int(d.aggreg_id.eq(k).sum())} for k,v in MAP.items()]}
 (o/'recovery.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
 print(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);z=a.parse_args();main(z.private,z.out)
