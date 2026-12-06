"""Survey-agnostic CWoLa bump-hunt scan (v6 depth-matched; complete rings via padded cone loads).
usage: python surveys/scan_generic.py ADAPTER JOB NJOBS TILES.json OUTDIR"""
import sys, os, json, time, traceback, importlib, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
import healpy as hp
from cwola import scan
A = importlib.import_module(sys.argv[1]); job, nj = int(sys.argv[2]), int(sys.argv[3])
_all = json.load(open(sys.argv[4]))
if getattr(A, "CHUNK", False):                      # contiguous sky blocks per worker (region cache reuse)
    _all = sorted(_all, key=lambda t: hp.ring2nest(32, t)); k = -(-len(_all) // nj); tiles = _all[job * k:(job + 1) * k]
else: tiles = _all[job::nj]
out = sys.argv[5]; os.makedirs(out, exist_ok=True)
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
        X = np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3] if not getattr(A, "EXTRA", None) else np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3, d[A.EXTRA].values]
        ST, RW, R0, R1 = (getattr(A, k, v) for k, v in (("STEP", 4), ("RW", 3), ("R0", 6), ("R1", 15)))   # arcmin; per-survey scales
        cd = np.cos(np.radians(de0)); grid = []
        for dd in np.clip(np.arange(de0 - 1.5, de0 + 1.5, ST / 60), -89.99, 89.99):
            for aa in np.arange(ra0 - 1.5 / cd, ra0 + 1.5 / cd, ST / 60 / max(np.cos(np.radians(dd)), 0.05)):
                if hp.ang2pix(32, aa % 360, dd, lonlat=True) == t: grid.append((aa, dd))
        R = scan(ra_u, d.dec.values, X, step=ST/60, rw=RW/60, r0=R0/60, r1=R1/60, centres=grid, g=d.m1.values, eg=d.e1.values)
        df = pd.DataFrame(R, columns=["ra", "dec", "z", "n_window"]); df["ra"] %= 360; df["tile"] = t
        # coverage: fraction of nside-4096 (~0.86') pixels holding >=1 star, in window (<3') and ring (6-15'); flags survey holes/edges
        rho = len(d) / (np.pi * (1.75 * 60) ** 2)                                  # stars per arcmin^2
        ns = int(np.clip(2 ** np.round(np.log2(np.sqrt(4 * np.pi * 3437.75 ** 2 / 12 / (3 / rho)))), 128, 8192))   # ~3 stars/pixel
        occ = set(hp.ang2pix(ns, d.ra.values % 360, d.dec.values, lonlat=True).tolist()); cw, cr = [], []
        for a, b in zip(df.ra, df.dec):
            v = hp.ang2vec(a, b, lonlat=True); pw = hp.query_disc(ns, v, np.radians(RW / 60), inclusive=True)
            p15 = hp.query_disc(ns, v, np.radians(R1 / 60)); p6 = set(hp.query_disc(ns, v, np.radians(R0 / 60), inclusive=True).tolist())
            pr = [p for p in p15.tolist() if p not in p6]
            cw.append(np.mean([p in occ for p in pw.tolist()])); cr.append(np.mean([p in occ for p in pr]))
        cw, cr = np.array(cw), np.array(cr); ref = max(np.percentile(cr[cr > 0], 90) if (cr > 0).any() else 1, 1e-9)   # fully-covered reference level
        df["cov_win"] = np.round(cw / ref, 3); df["cov_ring"] = np.round(cr / ref, 3); df.to_csv(fn, index=False)
        P(f"tile {t}: {len(d)} stars, {len(df)} windows, max z {df.z.max():.2f} ({time.time()-t0:.0f}s)")
    except Exception as e:
        P(f"tile {t} ERROR {e!r}"); traceback.print_exc(file=log)
