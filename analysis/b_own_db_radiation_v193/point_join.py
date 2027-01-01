"""Strict within-polygon join using existing GPKG R-tree and GEOS C API.
Equivalent to geopandas.sjoin(..., predicate="within"); no nearest or buffer.
Only EPSG:4326 GPKG POLYGON data allowed. Overlapping assignments excluded.
"""
import ctypes as ct, ctypes.util, pathlib, sqlite3
import pandas as pd
def exact_points(points,path):
    c=sqlite3.connect(f'file:{pathlib.Path(path).resolve()}?mode=ro',uri=True)
    assert c.execute("select table_name,column_name,geometry_type_name,srs_id from gpkg_geometry_columns").fetchall()==[('islands','geom','POLYGON',4326)]
    L=ct.CDLL(ctypes.util.find_library('geos_c') or 'libgeos_c.so.1')
    ptr=ct.c_void_p
    def fn(name,args,ret):f=getattr(L,name);f.argtypes=args;f.restype=ret;return f
    init=fn('GEOS_init_r',[],ptr); finish=fn('GEOS_finish_r',[ptr],None)
    reader=fn('GEOSWKBReader_create_r',[ptr],ptr);read=fn('GEOSWKBReader_read_r',[ptr,ptr,ct.c_char_p,ct.c_size_t],ptr)
    rd_destroy=fn('GEOSWKBReader_destroy_r',[ptr,ptr],None); destroy=fn('GEOSGeom_destroy_r',[ptr,ptr],None)
    point=fn('GEOSGeom_createPointFromXY_r',[ptr,ct.c_double,ct.c_double],ptr);contains=fn('GEOSContains_r',[ptr,ptr,ptr],ct.c_byte)
    ctx=init();r=reader(ctx);cache={};out=[]
    try:
        for row in points.itertuples(index=False):
            x,y=float(row.longitude),float(row.latitude)
            p=point(ctx,x,y);hits=[]
            try:
                for fid,i,b in c.execute('select i.fid,i.island_id,i.geom from rtree_islands_geom r join islands i on i.fid=r.id where r.minx<=? and r.maxx>=? and r.miny<=? and r.maxy>=?',(x,x,y,y)):
                    if fid not in cache:
                        assert b[:2]==b'GP'
                        env=(b[3]>>1)&7;off=8+{0:0,1:32,2:48,3:48,4:64}[env];wkb=b[off:]
                        g=read(ctx,r,wkb,len(wkb));assert g,'bad polygon WKB';cache[fid]=g
                    res=contains(ctx,cache[fid],p);assert res in (0,1),'GEOS geometry error'
                    if res: hits.append(str(i))
            finally:destroy(ctx,p)
            if len(set(hits))==1:out.append((row.point_id,hits[0]))
    finally:
        for g in cache.values():destroy(ctx,g)
        rd_destroy(ctx,r);finish(ctx);c.close()
    return pd.DataFrame(out,columns=['point_id','island_id'])
