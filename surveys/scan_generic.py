"""Survey-agnostic CWoLa bump-hunt scan (v6 depth-matched; complete rings via padded cone loads).
usage: python surveys/scan_generic.py ADAPTER JOB NJOBS TILES.json OUTDIR"""
import sys, os, json, time, traceback, importlib, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
import healpy as hp
from cwola import scan
A = importlib.import_module(sys.argv[1]); job, nj = int(sys.argv[2]), int(sys.argv[3])
tiles = json.load(open(sys.argv[4]))[job::nj]; out = sys.argv[5]; os.makedirs(out, exist_ok=True)
log = open(f"{out}/log_{job}.txt", "a")
def P(*a): print(*a, flush=True); print(*a, file=log, flush=True)
for t in tiles:
    fn = f"{out}/{t}.csv"
    if os.path.exists(fn): continue
    t0 = time.time()
    try:
        ra0, de0 = hp.pix2ang(32, t, lonlat=True)
        d = A.cone(ra0, de0, 1.75)                                   # stars: ra, dec, m1, m2, m3, e1
        if d is None or len(d) < 500: P(f"tile {t} skip: {0 if d is None else len(d)} stars"); open(fn, "w").write("ra,dec,z,n_window,tile\n"); continue
        d = d.reset_index(drop=True); ra_u = ((d.ra.values - ra0 + 180) % 360) - 180 + ra0
        X = np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3]
        cd = np.cos(np.radians(de0)); grid = []
        for dd in np.arange(de0 - 1.5, de0 + 1.5, 4 / 60):
            for aa in np.arange(ra0 - 1.5 / cd, ra0 + 1.5 / cd, 4 / 60 / max(np.cos(np.radians(dd)), 0.05)):
                if hp.ang2pix(32, aa % 360, dd, lonlat=True) == t: grid.append((aa, dd))
        R = scan(ra_u, d.dec.values, X, step=4/60, rw=3/60, r0=6/60, r1=15/60, centres=grid, g=d.m1.values, eg=d.e1.values)
        df = pd.DataFrame(R, columns=["ra", "dec", "z", "n_window"]); df["ra"] %= 360; df["tile"] = t; df.to_csv(fn, index=False)
        P(f"tile {t}: {len(d)} stars, {len(df)} windows, max z {df.z.max():.2f} ({time.time()-t0:.0f}s)")
    except Exception as e:
        P(f"tile {t} ERROR {e!r}"); traceback.print_exc(file=log)
