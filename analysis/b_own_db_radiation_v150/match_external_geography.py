"""Owner-local exact geographic join for decrypted external-source summaries.
Requires GDAL/OGR. No location or source-derived island rows are released.
"""
import argparse,csv,json,pathlib
from osgeo import ogr,osr,gdal
gdal.SetConfigOption("OGR_GEOJSON_MAX_OBJ_SIZE","0")
def transform():
    a=osr.SpatialReference();a.ImportFromEPSG(4326);a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    z=osr.SpatialReference();z.ImportFromEPSG(6933);z.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return osr.CoordinateTransformation(a,z)
def point_id(layer,lon,lat):
    p=ogr.Geometry(ogr.wkbPoint);p.AddPoint_2D(lon,lat)
    layer.SetSpatialFilterRect(lon,lat,lon,lat);layer.ResetReading()
    ids={str(f.GetField('island_id')) for f in layer if f.GetGeometryRef().Contains(p)}
    return next(iter(ids)) if len(ids)==1 else None
def bee_features(src):
    # GeoPandas' exact GeoJSON envelope contains very large individual features.
    # Stream just one feature at a time instead of loading the whole 934 MB file.
    if str(src).endswith('.geojson'):
        import mmap
        with open(src,'rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
            token=b'{"id": ';positions=[];p=-1
            while True:
                p=m.find(token,p+1)
                if p<0:break
                positions.append(p)
            assert len(positions)==289
            for i,p in enumerate(positions):
                tail=positions[i+1] if i+1<len(positions) else len(m)
                feature=m[p:tail].rstrip()
                if i+1<len(positions):feature=feature.rstrip(b', ').rstrip()
                else:
                    # final feature ends before FeatureCollection's closing ]}.
                    assert feature.endswith(b']}') or feature.endswith(b']}')
                    feature=feature[:-2].rstrip()
                assert feature.startswith(token) and feature.endswith(b'}')
                split=feature.find(b'"geometry": ')
                assert split>0
                props0=feature.find(b'"properties": ')+len(b'"properties": ')
                props=json.loads(feature[props0:split].rstrip(b', '))
                geom=ogr.CreateGeometryFromJson(feature[split+len(b'"geometry": '):-1].decode())
                if geom is None:raise ValueError('invalid public source geometry')
                yield props,geom
    else:
        d=ogr.Open(str(src));s=d.GetLayer()
        for f in s:
            yield {k:f.GetField(k) for k in ['sid','FinalRichNat','n_records','Cov','coverage_adj']},f.GetGeometryRef().Clone()
def bee_match(layer,src,output):
    tr=transform();edges=[];cache={}
    for ii,(f,g) in enumerate(bee_features(src),1):
        if ii%20==0:print('BEE_GEOGRAPHY_PROGRESS',ii,'candidate pairs',len(edges),flush=True)
        xmin,xmax,ymin,ymax=g.GetEnvelope()
        if xmax-xmin>=180:continue
        a=g.Clone()
        if not a.IsValid():a=a.MakeValid()
        a.Transform(tr);A=a.GetArea()
        if A<=0:continue
        layer.SetSpatialFilterRect(xmin,ymin,xmax,ymax);layer.ResetReading()
        for p in layer:
            key=str(p.GetField('island_id'))
            if key not in cache:
                v=p.GetGeometryRef().Clone();ext=v.GetEnvelope()
                if ext[1]-ext[0]>=180:continue
                if not v.IsValid():v=v.MakeValid()
                v.Transform(tr);cache[key]=(v,v.GetArea())
            v,B=cache[key]
            if B<=0 or min(A,B)/max(A,B)<.9:continue
            inter=a.Intersection(v)
            if inter is None:continue
            z=inter.GetArea()
            if z/A>=.9 and z/B>=.9:
                edges.append({'sid':str(f['sid']),'island_id':key,**{k:f[k] for k in ['FinalRichNat','n_records','Cov','coverage_adj']}})
    from collections import Counter
    a=Counter(z['sid'] for z in edges);b=Counter(z['island_id'] for z in edges)
    rows=[z for z in edges if a[z['sid']]==b[z['island_id']]==1]
    with open(output,'w') as w:
        wr=csv.DictWriter(w,fieldnames=['sid','island_id','FinalRichNat','n_records','Cov','coverage_adj']);wr.writeheader();wr.writerows(rows)
    return len(rows)
def points_match(layer,src,output):
    with open(src,newline='') as f:rows=list(csv.DictReader(f))
    if not rows:return 0
    name_lat='Latitude' if 'Latitude' in rows[0] else 'latitude'
    name_lon='Longitude' if 'Longitude' in rows[0] else 'longitude'
    cache={};out=[]
    for r in rows:
        p=(float(r[name_lon]),float(r[name_lat]))
        if p not in cache:cache[p]=point_id(layer,*p)
        if cache[p]:
            r['island_id']=cache[p];out.append(r)
    with open(output,'w',newline='') as w:
        wr=csv.DictWriter(w,fieldnames=[k for k in rows[0] if k not in (name_lat,name_lon,'island_id')]+['island_id']);wr.writeheader()
        for r in out:wr.writerow({k:r[k] for k in wr.fieldnames})
    return len(out)
def main():
    import hashlib
    p=argparse.ArgumentParser();p.add_argument('--gpkg',required=True);p.add_argument('--source',required=True);p.add_argument('--output',required=True)
    a=p.parse_args();assert hashlib.sha256(pathlib.Path(a.gpkg).read_bytes()).hexdigest()=='ad07855d6194b205329f48b052cb93b5057f4fd71d8a0e6aab14740b9c37854a'
    d=ogr.Open(a.gpkg);layer=d.GetLayerByName('islands');assert layer.GetFeatureCount()==8256
    n=bee_match(layer,a.source,a.output) if a.source.endswith(('.geojson','.gpkg')) else points_match(layer,a.source,a.output)
    print(json.dumps({'matched_external_rows':n,'exact_geometry_islands':8256,'source_family':pathlib.Path(a.source).name}))
if __name__=='__main__':main()
