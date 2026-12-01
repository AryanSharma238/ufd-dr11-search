"""tiny-object mode. usage: tiny.py tiles.json outdir [nproc]"""
import sys,json,os,glob
sys.path.insert(0,"/home/claude/run2/dr11"); sys.path.insert(0,"/home/claude/run2/dr11/v5")
from common import *
from scipy.spatial import cKDTree
from scipy import stats
from ufd import simple_adapter
R15,R1,R3=15/3600,60/3600,180/3600
def proj(ra,dec,ra0,dec0):
    x=(ra-ra0)*np.cos(np.radians(dec0)); x=(x+180)%360-180; return np.c_[x,dec-dec0]
def run_tile(t,st,ns,iso):
    need=tiles.input_tiles(t); d=st.get_many(need)
    if not len(d) or not len(st.get(t)): return dict(tile=t,status="no data")
    mb=d.maskbits.values.astype(np.int64); d=d[((mb>>1)&1==0)&((mb>>11)&1==0)].reset_index(drop=True)
    ra0,dec0=tiles.center(t); xy=proj(d.ra.values,d.dec.values,ra0,dec0); intile=tiles.tile_of(d.ra.values,d.dec.values)==t
    peaks=[]
    for dm in np.arange(16.0,22.01,0.5):
        iso.distance_modulus=dm
        k=ns["cut_isochrone_path"](d.g.values,d.r.values,d.eg.values,d.er.values,iso,radius=0.1)
        if k.sum()<10: continue
        P=xy[k]; T=cKDTree(P); src=np.flatnonzero(k)
        n15=T.query_ball_point(P,R15,return_length=True)-1
        n3=T.query_ball_point(P,R3,return_length=True); n1=T.query_ball_point(P,R1,return_length=True)
        rate=(n3-n1)/(np.pi*(R3**2-R1**2)); exp=np.maximum(rate*np.pi*R15**2,1e-3)
        z=stats.norm.isf(stats.poisson.sf(n15-1,exp)).clip(-10,40)
        for j in np.flatnonzero((z>=4)&(n15>=4)&intile[src]):
            peaks.append(dict(ra=float(d.ra.values[src[j]]),dec=float(d.dec.values[src[j]]),dm=float(dm),z=float(z[j]),n=int(n15[j]),exp=float(exp[j])))
    peaks.sort(key=lambda p:-p["z"]); keep=[]
    for p in peaks:
        if all(tiles.sep_arcmin(p["ra"],p["dec"],q["ra"],q["dec"])>0.5 for q in keep): keep.append(p)
    return dict(tile=t,status="ok",rows=int(intile.sum()),peaks=keep)
if __name__=="__main__":
    T=json.load(open(sys.argv[1])); out=sys.argv[2]; os.makedirs(out,exist_ok=True)
    done=set(os.path.basename(p)[:-5] for p in glob.glob(os.environ.get("DONE","/nonexistent")+"/*.json"))
    T=[t for t in T if str(t) not in done]
    sh,nsh=map(int,os.environ.get("SHARD","0/1").split("/"))
    cfg=load_cfg(); config.use_isochrones(cfg); st=store(cfg)
    import ugali.isochrone
    ns=simple_adapter.load_namespace(cfg["paths"]["simple_utils"],24.5)
    for p in glob.glob(out+"/*.json"):
        if json.load(open(p)).get("status","").startswith("error"): os.remove(p)
    iso=ugali.isochrone.factory(name="Bressan2012",survey="des",band_1="g",band_2="r"); iso.age=12.0; iso.metallicity=1e-4
    sys.path.insert(0,"/home/claude/run2/dr11"); import sweep, collections
    g=collections.OrderedDict()
    for x in T: g.setdefault(sweep.cells(int(x))[0],[]).append(x)
    mine=[x for b in list(g.values())[sh::nsh] for x in b]
    for t in mine:
        p=f"{out}/{t}.json"
        if os.path.exists(p): continue
        try: r=run_tile(int(t),st,ns,iso)
        except Exception as e: r=dict(tile=int(t),status=f"error {type(e).__name__}: {e}"[:300])
        json.dump(r,open(p,"w")); print(t,r["status"],len(r.get("peaks",[])),"peaks max z",round(max([x["z"] for x in r.get("peaks",[])],default=0),1),flush=True)
