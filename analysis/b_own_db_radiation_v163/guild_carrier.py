"""Reconstruct the frozen v162 reported-guild dated carrier locally (no raw export)."""
import argparse,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v162'))
import moderation as m
import latest
r=m.r
def main(a):
    p=pathlib.Path(a.private)
    paths=dict(status='chapter1_status_flora.csv.gz',traits='master.zip',geo='corrected_geo.csv',raster='island_raster_metrics_v1461.csv.gz',effort='effort.csv',key='v155_recipient_key.pem',sealed_zip='v157_centroid_sealed.zip',recovery_zip='v157_centroid_recovery.zip',raster_archive='v1461_geo.zip',latest='v160_carruthers_tree.zip')
    for k,v in paths.items():setattr(a,k,str(p/v))
    s,known,c,T,g=r.f.load_public_own(a)
    panels,_,_=r.load_centroids(a,known);cent,meta=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,meta['env'],c,(),3);q=r.f.attach(q,g,s,T['reported'])
    xs=[k for z in r.v.GROUPS.values() for k in z]+r.v.BASE
    q=r.v.clean(q,['endemic','raw','excess'],xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    b=cent.merge(q[m.K],on=m.K,validate='many_to_one').merge(T['reported'][['pollination_guild']],left_on='species',right_index=True,how='left',validate='many_to_one')
    op,_=r.ra.opportunity(a,meta['sd'])
    ctx=q[m.K+['block','group']+[x for x in xs if x!='mean_log_cells']].copy()
    tree,_=latest.load(a.latest)
    d,states=m.dated_carrier(tree,b,ctx,op,meta['env'],xs)
    d.island_id=d.island_id.astype(str);d.to_csv(a.output,index=False)
    print('reported guild',m.support(d),'states',states,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);main(p.parse_args())
