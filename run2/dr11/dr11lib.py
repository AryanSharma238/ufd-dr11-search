import os as _os
"""Exploratory DR11 adapter. Separate from the locked v0.1.2 pipeline: the detector code is imported unchanged;
only the star query (Legacy Surveys DR11 south) and a survey config entry are supplied here. NOT CALIBRATED."""
import sys
sys.path.insert(0,"/home/claude/ufd2")
import numpy as np, pandas as pd
from ufd import config, fetch, sources, chain, tiles, scoring
SURVEY="LS_DR11"
BAD=(1<<1)|(1<<13)   # v2: BRIGHT, globular CLUSTER. SGA GALAXY mask (bit 12) removed: it deleted known dwarfs' own stars
def star_query(scfg,gmax):
    cols=",".join(["ra","dec"]+[f"dered_mag_{b} AS {b}" for b in "gri"]+[f"1.0857/snr_{b} AS e{b}" for b in "gri"]+["0 AS ext","maskbits"])
    where=f"type='PSF' AND brick_primary=1 AND snr_g>5 AND snr_r>5 AND snr_i>0 AND dered_mag_g<{gmax}"
    return cols, scfg["table"], where
fetch.star_query=star_query
def load_cfg():
    cfg=config.load("/home/claude/ufd2/config/pipeline.yaml")
    cfg["paths"]["ugali_dir"]="/home/claude/untrusted/parsec_data"
    cfg["paths"]["simple_utils"]="/home/claude/darkenergysurvey/simple/simple/simple_utils.py"
    cfg["surveys"][SURVEY]=dict(table=("ls_dr11.tractor_n" if _os.environ.get("DATASET")=="north" else "ls_dr11.tractor_s"),ext_column="type",ugali_ext=[0,0],simple_ext=[0,0],
        simple_mag_max=24.0,thresholds=dict(gr=8.0,gi=7.5,sig=6.5))   # DELVE DR3 cuts BORROWED, uncalibrated here
    cfg["query"]["gmax"]=24.5
    return cfg
class Store(fetch.TileStore):
    def get(self,t):
        d=super().get(t)
        if len(d):
            d=d[(d.maskbits.astype(np.int64)&BAD)==0].reset_index(drop=True)
        return d
import os as _os
CACHE=_os.environ.get("UFD_CACHE","/home/claude/run2/dr11/cache")

# Faster, identical tile fetch: nside-32 tile == contiguous nest4096 range (indexed). Verified row-for-row
# against the original cone query on tile 3848 (44024/44024 rows identical). Server COUNT(*) check kept.
import io, healpy as hp
def fetch_region(transport,select,table,ra,dec,rad,extra,strips):
    t=int(tiles.tile_of(np.array([ra]),np.array([dec]))[0]); p=int(hp.ring2nest(32,t))
    where=f"nest4096>={p*16384} AND nest4096<{(p+1)*16384} AND {extra}"
    n=int(pd.read_csv(io.StringIO(transport(f"SELECT COUNT(*) AS n FROM {table} WHERE {where}")))["n"].iloc[0])
    if n==0: return None
    text=transport(f"SELECT {select} FROM {table} WHERE {where}")
    if not text.startswith("ra,"): raise fetch.FetchError("unexpected reply: "+text[:200])
    d=pd.read_csv(io.StringIO(text))
    if len(d)!=n: raise fetch.IncompleteDownload(f"got {len(d)} rows, server counts {n}")
    return d
fetch.fetch_region=fetch_region

# v3: deep areas. If the error never reaches S/N~10 before the download cutoff (g<24.5), use the faintest
# well-populated 0.1-mag bin as the limit (i.e. the data cutoff) instead of crashing.
from ufd import coverage as _cov
_orig_depth10=_cov.depth10
def depth10(mag,err):
    try: return _orig_depth10(mag,err)
    except Exception:
        mag=np.asarray(mag,float); ok=np.isfinite(mag)&(mag>19)&(mag<27)
        edges=np.arange(19,27.01,0.1); h=np.histogram(mag[ok],edges)[0]; j=np.flatnonzero(h>30)
        if not len(j): raise
        return float(edges[j[-1]]+0.05)
_cov.depth10=depth10

# v4: stars with no usable i (no i images, or i S/N<=0). Downloaded separately (survey key LS_DR11_NOI) with
# i=99, ei=9.9, so the g-r star count and g-r fit use them and the g-i fit ignores them (fit keeps i < limit).
def star_query(scfg,gmax):
    base=["ra","dec"]+[f"dered_mag_{b} AS {b}" for b in "gr"]
    if scfg.get("noi"):
        cols=",".join(base+["99.0 AS i"]+[f"1.0857/snr_{b} AS e{b}" for b in "gr"]+["9.9 AS ei","0 AS ext","maskbits"])
        where=f"type='PSF' AND brick_primary=1 AND snr_g>5 AND snr_r>5 AND (snr_i IS NULL OR snr_i<=0) AND dered_mag_g<{gmax}"
    else:
        cols=",".join(base+["dered_mag_i AS i"]+[f"1.0857/snr_{b} AS e{b}" for b in "gri"]+["0 AS ext","maskbits"])
        where=f"type='PSF' AND brick_primary=1 AND snr_g>5 AND snr_r>5 AND snr_i>0 AND dered_mag_g<{gmax}"
    return cols, scfg["table"], where
fetch.star_query=star_query
_load_cfg_v3=load_cfg
def load_cfg():
    cfg=_load_cfg_v3(); cfg["surveys"]["LS_DR11_NOI"]=dict(cfg["surveys"][SURVEY],noi=True); return cfg
class Both(Store):
    """main + no-i rows for one tile; counts as present only when both caches exist.
    v4.1 fix: reads each cache through its own store (v4 read the no-i file twice via an overridden _paths)."""
    def __init__(self,root,survey,cfg,transport):
        super().__init__(root,survey,cfg,transport)
        self.main=Store(root,survey,cfg,transport); self.noi=Store(root,"LS_DR11_NOI",cfg,transport)
    def _paths(self,t):
        a=self.main._paths(t); b=self.noi._paths(t)
        return (b if a[1].exists() else a)
    def get(self,t):
        a=self.main.get(t); b=self.noi.get(t)
        return pd.concat([x for x in (a,b) if len(x)] or [a],ignore_index=True)
def i_fraction(d):
    """share of stars with a real i measurement"""
    return float((d.i<90).mean()) if len(d) else 0.0
# PASS RULE v4 (fixed before any no-i star was examined): measure i_fraction among stars within 0.5 deg of the
# candidate. If >= 0.5: same rules as before. If < 0.5: looser = g-r>=5 and count>5.5; stricter = g-r>=8 and count>6.5.

# NERSC sweep source (env SWEEP=1): same stars as the TAP queries above, read from the published sweep files.
_tap_fetch_region = fetch_region
def fetch_region(transport, select, table, ra, dec, rad, extra, strips):
    if not _os.environ.get("SWEEP"):
        return _tap_fetch_region(transport, select, table, ra, dec, rad, extra, strips)
    import sweep
    t = int(tiles.tile_of(np.array([ra]), np.array([dec]))[0])
    return sweep.tile_stars(t, noi=("snr_i IS NULL" in extra), gmax=24.5, tile_of=tiles.tile_of)
fetch.fetch_region = fetch_region
