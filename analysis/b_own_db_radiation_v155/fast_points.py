"""Exact GPKG spatial point join, bounded cache; same strict OGR Contains rule.
Run with OS GDAL Python. SQLite RTree only proposes bounding-box candidates.
"""
import argparse,csv,hashlib,json,sqlite3,pathlib,sys
from functools import lru_cache
from osgeo import ogr
PIN='ad07855d6194b205329f48b052cb93b5057f4fd71d8a0e6aab14740b9c37854a'
def main(a):
    assert hashlib.sha256(pathlib.Path(a.gpkg).read_bytes()).hexdigest()==PIN
    db=sqlite3.connect('file:'+str(pathlib.Path(a.gpkg).resolve())+'?mode=ro',uri=True)
    assert db.execute("select table_name,column_name,srs_id from gpkg_geometry_columns").fetchall()==[('islands','geom',4326)]
    ds=ogr.Open(a.gpkg);layer=ds.GetLayerByName('islands');assert layer.GetFeatureCount()==8256
    @lru_cache(maxsize=8256)
    def geometry(fid):
        f=layer.GetFeature(fid);return str(f.GetField('island_id')),f.GetGeometryRef().Clone()
    n=0;total=0
    with open(a.source,newline='') as f,open(a.output,'w',newline='') as o:
        rd=csv.DictReader(f);wr=csv.DictWriter(o,fieldnames=['location_key','island_id']);wr.writeheader()
        for r in rd:
            lon,lat=float(r['longitude']),float(r['latitude']);total+=1;p=ogr.Geometry(ogr.wkbPoint);p.AddPoint_2D(lon,lat)
            candidates=db.execute('select id from rtree_islands_geom where minx<=? and maxx>=? and miny<=? and maxy>=?',(lon,lon,lat,lat))
            ids={k for fid, in candidates for k,g in [geometry(fid)] if g.Contains(p)}
            if a.audit and total<=a.audit:
                layer.SetSpatialFilterRect(lon,lat,lon,lat);layer.ResetReading();ref={str(f.GetField('island_id')) for f in layer if f.GetGeometryRef().Contains(p)};assert ids==ref,(total,len(ids),len(ref))
                layer.SetSpatialFilter(None)
            if len(ids)==1:wr.writerow({'location_key':r['location_key'],'island_id':next(iter(ids))});n+=1
    print(json.dumps({'source_unique_points':total,'matched_single_polygon':n,'exact_ogr_audit_first_points':min(a.audit,total)}))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['gpkg','source','output']:p.add_argument('--'+k,required=True)
    p.add_argument('--audit',type=int,default=300)
    main(p.parse_args())
