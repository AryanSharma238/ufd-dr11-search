"""Known-dwarf recovery benchmark, blind-equivalent: for each dwarf, the search grid of the nside-32 tile that contains it
(same lattice as scan_generic), keeping only grid centres within max(r_h, 1.5 step) of the dwarf. Every available survey
adapter is run with its own SCALES plus extra large scales; result = max z over surveys/scales. usage: recover.py JOB NJ OUT [SURVEYS]"""
import os, sys, time, importlib, numpy as np, pandas as pd, healpy as hp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
from cwola import scan
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
import cwola5
def pz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else 0.0
job, nj, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
SURV = (sys.argv[4] if len(sys.argv) > 4 else os.environ.get("BENCH_SURV", "dr11_cone,dr11_north,rubin_dp2,euclid_dr1,gaia_dr4")).split(",")
BIG = [(8, 15, 30, 60), (15, 30, 60, 120)]   # 30' kept for computation; calibrated per survey from blank fields
K = pd.read_csv(ROOT + "/bench/known45.csv")
if os.environ.get("BENCH_NULL") == "multi":   # many blank fields per dwarf (ring of offsets at 1.2 and 2 deg) for per-survey calibration
    rows = []
    for _, k in K.iterrows():
        for rad in (1.2, 2.0):
            for i, th in enumerate(np.arange(8) * np.pi / 4):
                q = k.copy(); q["dec"] = k.dec + rad * np.sin(th); q["ra"] = k.ra + rad * np.cos(th) / np.cos(np.radians(k.dec))
                q["name"] = f"{k['name']}_null{rad}_{i}"; rows.append(q)
    K = pd.DataFrame(rows).reset_index(drop=True)
elif os.environ.get("BENCH_NULL"):   # null control: same pipeline at blank fields 2 deg north/south of each dwarf
    K = K.copy(); K["dec"] = np.where(K.dec < 0, K.dec + 2.0, K.dec - 2.0); K["name"] = K["name"] + "_null"
done = set()
for _, k in K.iloc[job::nj].iterrows():
    if k["name"].split("_null")[0] in ("lmc", "smc", "sagittarius_1", "antlia_2"): continue
    t = hp.ang2pix(32, k.ra, k.dec, lonlat=True); ra0, de0 = hp.pix2ang(32, t, lonlat=True); cd = np.cos(np.radians(de0))
    rs = max(float(k.rhalf) if np.isfinite(k.rhalf) else 3, 3) / 60
    for sv in SURV:
        if (k["name"], sv) in done: continue
        if sv == 'dr11_north' and k.dec < 25: continue
        if sv == 'dr11_cone' and k.dec > 40: continue
        t0 = time.time()
        try:
            if sv == "dr11_north": os.environ["DATASET"] = "north"; A = importlib.import_module("dr11_cone")
            else:
                os.environ["DATASET"] = "south"; A = importlib.import_module(sv)
            SC = list(getattr(A, 'SCALES', None) or [(A.STEP, A.RW, A.R0, A.R1)]) + BIG
            R1 = max(x[3] for x in SC) / 60
            for att in range(6):
                try: d = A.cone(k.ra, k.dec, min(rs + R1 + 0.1, 2.6)); break
                except Exception as e:
                    if att == 5: raise
                    print('retry', k['name'], sv, repr(e)[:80], flush=True); time.sleep(60 * (att + 1))
            if d is None or len(d) < 300: print(k["name"], sv, "no data", flush=True); continue
            d = d.reset_index(drop=True); ra_u = ((d.ra.values - k.ra + 180) % 360) - 180 + k.ra
            ex = getattr(A, "EXTRA", None)
            X = np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3] if not ex else np.c_[d.m1, d.m1 - d.m2, d.m2 - d.m3, d[ex].values]
            row = dict(name=k["name"], survey=sv, n=len(d))
            for ST, RW, R0, R1s in SC:
                if R1s / 60 > 2.5: continue
                lim = max(rs, 1.5 * ST / 60); grid = []
                for dd in np.clip(np.arange(de0 - 1.5, de0 + 1.5, ST / 60), -89.99, 89.99):
                    for aa in np.arange(ra0 - 1.5 / cd, ra0 + 1.5 / cd, ST / 60 / max(np.cos(np.radians(dd)), 0.05)):
                        aa2 = ((aa - k.ra + 180) % 360) - 180 + k.ra
                        if np.hypot((aa2 - k.ra) * np.cos(np.radians(k.dec)), dd - k.dec) < lim: grid.append((aa2, dd))
                if not grid: continue
                Rk = scan(ra_u, d.dec.values, X, step=ST / 60, rw=RW / 60, r0=R0 / 60, r1=R1s / 60, centres=grid, g=d.m1.values, eg=d.e1.values)
                row[f"z{RW}"] = round(float(np.nanmax(Rk[:, 2])) if len(Rk) else 0, 2)
                if RW <= 3 and not ex:   # blue-star density channel (template-light: -0.3<g-r<0.9 removes M-dwarf foreground)
                    Tb = BallTree(np.radians(np.c_[d.dec.values, ra_u]), metric="haversine"); gr = (d.m1 - d.m2).values; zd = 0.0
                    A_ = RW ** 2 / ((8 * RW) ** 2 - (3 * RW) ** 2)
                    for a_, dd_ in grid:
                        c = np.radians([[dd_, a_]]); w = Tb.query_radius(c, np.radians(RW / 60))[0]
                        rr = np.setdiff1d(Tb.query_radius(c, np.radians(8 * RW / 60))[0], Tb.query_radius(c, np.radians(3 * RW / 60))[0])
                        w, rr = cwola5._depth_cut(d.m1.values, d.e1.values, w, rr, 0.0)
                        sel = lambda ix: ix[(gr[ix] > -0.3) & (gr[ix] < 0.9)]
                        zd = max(zd, pz(len(sel(w)), len(sel(rr)) * A_))
                    row[f"zd{RW}"] = round(zd, 2)
                if RW >= 6:   # split-half Hess test: pick CMD cells with excess in half A of window stars, test them on half B (template-free, honest p)
                    Tb = BallTree(np.radians(np.c_[d.dec.values, ra_u]), metric="haversine"); m1 = d.m1.values; gr = (d.m1 - d.m2).values; zh = 0.0
                    A_ = RW ** 2 / (R1s ** 2 - R0 ** 2); rng = np.random.default_rng(0)
                    for a_, dd_ in grid:
                        c = np.radians([[dd_, a_]]); w = Tb.query_radius(c, np.radians(RW / 60))[0]
                        rr = np.setdiff1d(Tb.query_radius(c, np.radians(R1s / 60))[0], Tb.query_radius(c, np.radians(R0 / 60))[0])
                        w, rr = cwola5._depth_cut(m1, d.e1.values, w, rr, 0.0)
                        if len(w) < 20 or len(rr) < 50: continue
                        lo, hi = np.nanpercentile(m1[rr], 1), np.nanmax(m1[rr]) + 1e-6
                        bins = [np.arange(-0.6, 1.8, 0.15), np.linspace(lo, hi, 9)]
                        H = lambda ix: np.histogram2d(gr[ix], m1[ix], bins=bins)[0]
                        Hr = H(rr) * A_ / 2; h = rng.random(len(w)) < 0.5; Ha, Hb = H(w[h]), H(w[~h])
                        cell = Ha > Hr + 2 * np.sqrt(Hr + 1)
                        if cell.any(): zh = max(zh, pz(int(Hb[cell].sum()), float(Hr[cell].sum())))
                    row[f"zh{RW}"] = round(zh, 2)
            row["zmax"] = max(v for kk, v in row.items() if kk.startswith("z") and kk != "zmax"); row["sec"] = int(time.time() - t0)
            import json; print(row, flush=True); open(out, "a").write(json.dumps(row) + "\n")
        except Exception as e: print(k["name"], sv, "ERR", repr(e)[:200], flush=True)
