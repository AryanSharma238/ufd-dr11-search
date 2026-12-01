import sys, json, os, copy
sys.path.insert(0,"/home/claude/run2/dr11")
from dr11lib import *
from ufd import coverage
OFF=(fetch.TapTransport("https://datalab.noirlab.edu/tap/sync",280,4,30,allowed=True) if os.environ.get("LIVE") else fetch.TapTransport("x",1,1,0,allowed=False))
def store(cfg): return Both(CACHE,SURVEY,cfg,OFF)
def tile_limit(st,t):
    d=st.get(t)
    if not len(d): return 24.0
    try: return float(np.clip(coverage.depth10(d.g.values,d.eg.values),23.0,24.5))
    except Exception: return 24.0
def cfg_for(version,st,t):
    cfg=load_cfg(); config.use_isochrones(cfg)
    if version=="v5": cfg["surveys"][SURVEY]["simple_mag_max"]=tile_limit(st,t)
    return cfg
class Injected:
    """real stars + fake rows; real_rows stays real only (coverage)"""
    def __init__(self,st,fake): self.st=st; self.fake=fake; self.ft=tiles.tile_of(fake.ra.values,fake.dec.values) if len(fake) else np.array([])
    def real_rows(self,ts): return self.st.get_many(ts)
    def stars(self,ts):
        r=self.st.get_many(ts); f=self.fake[np.isin(self.ft,list(ts))]
        return pd.concat([r,f.reindex(columns=r.columns,fill_value=0)],ignore_index=True) if len(f) else r
    def gaia(self,ts): return None
def evaluate(cfg,src,t,ra,dec,radius_am,i_frac):
    st,o=chain.simple_unit(cfg,SURVEY,src,t)()
    near=[s for s in o["seeds"] if tiles.sep_arcmin(ra,dec,s["ra"],s["dec"])<=radius_am]
    out=dict(limit=cfg["surveys"][SURVEY]["simple_mag_max"],n_seeds=len(o["seeds"]))
    if not near: return dict(out,result="miss")
    s=max(near,key=lambda s:s["sig"]); out.update(sig=s["sig"])
    if s["sig"]<=5.5: return dict(out,result="fail")   # rule needs count>5.5; fits cannot change that
    noi=i_frac<0.5
    for b in (("r",) if noi else "ri"):
        _,f=chain.ugali_unit(cfg,SURVEY,src,s,b)(); out["g"+b]=f["sqrt_ts"]
    ok=out["gr"]>=5 and (noi or out["gi"]>=5)
    return dict(out,result="pass" if ok else "fail")
