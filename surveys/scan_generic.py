"""Survey-agnostic CWoLa bump-hunt scan (v6 depth-matched; complete rings via padded cone loads).
usage: python surveys/scan_generic.py ADAPTER JOB NJOBS TILES.json OUTDIR"""
import sys, os, json, time, traceback, importlib, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
import healpy as hp
from cwola import scan
import cwola5
from sklearn.neighbors import BallTree
from scipy.stats import poisson, norm
def pz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else 0.0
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
        _sc = getattr(A, "SCALES", None) or [(0, 0, 0, getattr(A, "R1", 15))]
        d = A.cone(ra0, de0, 1.35 + max(x[3] for x in _sc) / 60 + 0.05)   # complete rings for the largest scale
        if d is None or len(d) < 500: P(f"tile {t} skip: {0 if d is None else len(d)} stars"); open(fn, "w").write("ra,dec,z,n_window,tile\n"); continue
        d = d.reset_index(drop=True); ra_u = ((d.ra.values - ra0 + 180) % 360) - 180 + ra0
        X = np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3] if not getattr(A, "EXTRA", None) else np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3, d[A.EXTRA].values]
        SCALES = getattr(A, "SCALES", None) or [(getattr(A, "STEP", 4), getattr(A, "RW", 3), getattr(A, "R0", 6), getattr(A, "R1", 15))]
        cd = np.cos(np.radians(de0)); parts = []
        for ST, RW, R0, R1 in SCALES:                      # multi-scale: window radius matched to dwarf size (r_opt = a)
            grid = []
            for dd in np.clip(np.arange(de0 - 1.5, de0 + 1.5, ST / 60), -89.99, 89.99):
                for aa in np.arange(ra0 - 1.5 / cd, ra0 + 1.5 / cd, ST / 60 / max(np.cos(np.radians(dd)), 0.05)):
                    if hp.ang2pix(32, aa % 360, dd, lonlat=True) == t: grid.append((aa, dd))
            if str(RW) not in os.environ.get("DENS_ONLY", "").split(","):   # DENS_ONLY=1.5: skip CWoLa at that scale (density channel only; speed)
                Rk = scan(ra_u, d.dec.values, X, step=ST/60, rw=RW/60, r0=R0/60, r1=R1/60, centres=grid, g=d.m1.values, eg=d.e1.values)
                pk = pd.DataFrame(Rk, columns=["ra", "dec", "z", "n_window"]); pk["scale"] = RW; parts.append(pk)
            if RW <= 3 and not getattr(A, "EXTRA", None):   # blue-star density channel (benchmark fix); scale stored as -RW
                Tb = BallTree(np.radians(np.c_[d.dec.values, ra_u]), metric="haversine"); gr = (d.m1 - d.m2).values; A_ = 1 / (64 - 9); rows = []
                for a_, dd_ in grid:
                    c = np.radians([[dd_, ((a_ - ra0 + 180) % 360) - 180 + ra0]]); w = Tb.query_radius(c, np.radians(RW / 60))[0]
                    rr = np.setdiff1d(Tb.query_radius(c, np.radians(8 * RW / 60))[0], Tb.query_radius(c, np.radians(3 * RW / 60))[0])
                    w, rr = cwola5._depth_cut(d.m1.values, d.e1.values, w, rr, 0.0)
                    sw = w[(gr[w] > -0.3) & (gr[w] < 0.9)]; sr = rr[(gr[rr] > -0.3) & (gr[rr] < 0.9)]
                    rows.append((a_, dd_, pz(len(sw), len(sr) * A_), len(sw)))
                pk = pd.DataFrame(rows, columns=["ra", "dec", "z", "n_window"]); pk["scale"] = -RW; parts.append(pk)
        R = pd.concat(parts, ignore_index=True).values
        df = pd.concat(parts, ignore_index=True); df["ra"] %= 360; df["tile"] = t
        # coverage: fraction of nside-4096 (~0.86') pixels holding >=1 star, in window (<3') and ring (6-15'); flags survey holes/edges
        rho = len(d) / (np.pi * (1.75 * 60) ** 2)                                  # stars per arcmin^2
        ns = int(np.clip(2 ** np.round(np.log2(np.sqrt(4 * np.pi * 3437.75 ** 2 / 12 / (3 / rho)))), 128, 8192))   # ~3 stars/pixel
        occ = set(hp.ang2pix(ns, d.ra.values % 360, d.dec.values, lonlat=True).tolist()); cw, cr = [], []
        for a, b, sc in zip(df.ra, df.dec, df.scale):
            v = hp.ang2vec(a, b, lonlat=True); pw = hp.query_disc(ns, v, np.radians(abs(sc) / 60), inclusive=True)
            p15 = hp.query_disc(ns, v, np.radians(min(5 * abs(sc), 100) / 60)); p6 = set(hp.query_disc(ns, v, np.radians(2 * abs(sc) / 60), inclusive=True).tolist())
            pr = [p for p in p15.tolist() if p not in p6]
            cw.append(np.mean([p in occ for p in pw.tolist()])); cr.append(np.mean([p in occ for p in pr]))
        cw, cr = np.array(cw), np.array(cr); ref = max(np.percentile(cr[cr > 0], 90) if (cr > 0).any() else 1, 1e-9)   # fully-covered reference level
        df["cov_win"] = np.round(cw / ref, 3); df["cov_ring"] = np.round(cr / ref, 3); df.to_csv(fn, index=False)
        P(f"tile {t}: {len(d)} stars, {len(df)} windows, max z {df.z.max():.2f} ({time.time()-t0:.0f}s)")
    except Exception as e:
        P(f"tile {t} ERROR {e!r}"); traceback.print_exc(file=log)
