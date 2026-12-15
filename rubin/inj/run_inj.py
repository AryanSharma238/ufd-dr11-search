"""Injection-recovery on real Rubin DP2 data. usage: python rubin/inj/run_inj.py JOB NJOBS
For each fake dwarf: query the real Rubin field (same adapter/cuts as the search), add the fake's stars with
Rubin-like noise (error-vs-mag measured in that field), and run the SAME CWoLa scan (4 scales) on grid points
near the injection. Also scores the same centres without the fake (null). Output rubin/inj/out_JOB.csv."""
import sys, os, time, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
from cwola import scan
import rubin_dp2 as A
job, nj = int(sys.argv[1]), int(sys.argv[2])
M = pd.read_csv(ROOT + "/rubin/inj/fakes_meta.csv").merge(pd.read_csv(ROOT + "/rubin/inj/fields.csv"), on="fid")
S = pd.read_csv(ROOT + "/rubin/inj/fakes_stars.csv.gz")
out_fn = ROOT + f"/rubin/inj/out_{job}.csv"; import glob as _g
done = set(pd.concat([pd.read_csv(f) for f in _g.glob(ROOT + "/rubin/inj/res1/out_*.csv")]).fid) if _g.glob(ROOT + "/rubin/inj/res1/out_*.csv") else set()
DB = {"g": 0.0, "r": -0.2, "i": -0.6}       # band depth offsets relative to g for the error model
for _, m in M.iloc[job::nj].iterrows():
    if m.fid in done: continue
    t0 = time.time(); ra0, de0 = m.ra, m.dec; cd = np.cos(np.radians(de0))
    d = A.cone(ra0, de0, 0.62)
    if d is None or len(d) < 300: print("field empty", m.fid, flush=True); continue
    d = d.reset_index(drop=True)
    # error model from the real field: median e1 in g bins
    bins = np.arange(18, 26.01, 0.25); gi = np.digitize(d.m1, bins); med = pd.Series(d.e1.values).groupby(gi).median()
    gc = bins[np.clip(med.index.values, 1, len(bins) - 1) - 1] + 0.125; ec = med.values
    sig = lambda mag: np.interp(mag, gc, ec, left=ec[0], right=0.5)
    f = S[S.fid == m.fid]; rng = np.random.default_rng(int(m.fid))
    obs = {}
    for bnd, col in (("g", "m1"), ("r", "m2"), ("i", "m3")):
        s = sig(f[bnd].values - DB[bnd]); obs[bnd] = f[bnd].values + rng.normal(0, s); obs["e" + bnd] = s
    fk = pd.DataFrame(dict(ra=ra0 + f.dx.values / cd, dec=de0 + f.dy.values, m1=obs["g"], m2=obs["r"], m3=obs["i"], e1=obs["eg"]))
    fk = fk[(fk.m1 < 25.8) & (fk.e1 < 0.2)]
    if np.isnan(d.m3).mean() > 0.5: fk["m3"] = np.nan
    res = dict(fid=int(m.fid), n_inj=len(fk), n_field=len(d))
    for tag, D in (("inj", pd.concat([d, fk], ignore_index=True)), ("null", d)):
        X = np.c_[D.m1, D.m1 - D.m2, D.m2 - D.m3]; zmax = 0.0
        for ST, RW, R0, R1 in A.SCALES:
            # search-like grid: fixed lattice of step ST' (random phase), centres within 1 step of the injection
            ph = rng.uniform(0, ST / 60, 2)
            ys = np.arange(-2, 3) * ST / 60 + ph[1] - ST / 120; xs = np.arange(-2, 3) * ST / 60 + ph[0] - ST / 120
            cen = [(ra0 + x / cd, de0 + y) for y in ys for x in xs if np.hypot(x, y) <= 1.5 * ST / 60]
            R = scan(D.ra.values, D.dec.values, X, step=ST / 60, rw=RW / 60, r0=R0 / 60, r1=R1 / 60, centres=cen, g=D.m1.values, eg=D.e1.values)
            z = float(np.nanmax(R[:, 2])) if len(R) else 0.0; res[f"{tag}_z{RW}"] = round(z, 2); zmax = max(zmax, z)
        res[f"{tag}_zmax"] = round(zmax, 2)
    res["sec"] = int(time.time() - t0); print(res, flush=True)
    pd.DataFrame([res]).to_csv(out_fn, mode="a", header=not os.path.exists(out_fn), index=False)
