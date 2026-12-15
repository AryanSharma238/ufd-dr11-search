"""CWoLa (template-free) vs isochrone matched filter on identical Rubin injections. usage: run_cmp.py JOB NJOBS
Set: 36 on-template (12 Gyr, Z=1e-4) + 36 off-template (3 Gyr, Z=0.002) fakes, paired fields; MV -2..-4, 50-200 kpc, r_h 40 pc.
Both methods use the same windows/rings/scales/grid. Nulls: the same centres without the fake + 4 offset centres per field."""
import sys, os, time, numpy as np, pandas as pd
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [ROOT + "/bump", ROOT + "/surveys"]
from cwola import scan
import rubin_dp2 as A
job, nj = int(sys.argv[1]), int(sys.argv[2]); I = ROOT + "/rubin/inj/"
on = pd.read_csv(I + "fakes_meta.csv").merge(pd.read_csv(I + "fields.csv"), on="fid")
on = on[(on.rh == 40) & on.MV.isin([-2., -3., -4.]) & on.dist.isin([50, 100, 200])].assign(pop="on")
off = pd.read_csv(I + "off_meta.csv").merge(pd.read_csv(I + "off_fields.csv"), on="fid")
M = pd.concat([on, off], ignore_index=True)
S = pd.concat([pd.read_csv(I + "fakes_stars.csv.gz").query("fid in @on.fid"), pd.read_csv(I + "off_stars.csv.gz")])
T = pd.read_csv(I + "iso_template.csv"); o = np.argsort(T.G.values); TG, TC = T.G.values[o], T.GR.values[o]
DMS = np.arange(16.0, 23.01, 0.5)
def poisz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu and n > 0 else 0.0
def iso_scan(D, cen, RW, R0, R1):
    tree = BallTree(np.radians(np.c_[D.dec, D.ra]), metric="haversine"); g = D.m1.values; gr = (D.m1 - D.m2).values
    tol = np.maximum(0.1, 2 * 1.4 * D.e1.values); best = 0.0
    sel = {dm: np.abs(gr - np.interp(g - dm, TG, TC, left=np.nan, right=np.nan)) < tol for dm in DMS}
    for a, d in cen:
        c = np.radians([[d, a]]); w = tree.query_radius(c, np.radians(RW / 60))[0]
        rr = np.setdiff1d(tree.query_radius(c, np.radians(R1 / 60))[0], tree.query_radius(c, np.radians(R0 / 60))[0])
        if len(rr) < 50: continue
        area = (R1 ** 2 - R0 ** 2) / RW ** 2
        for dm in DMS:
            s = sel[dm]; best = max(best, poisz(int(s[w].sum()), max(s[rr].sum(), 0.5) / area))
    return best
out_fn = I + f"cmp_{job}.csv"; DB = {"g": 0.0, "r": -0.2, "i": -0.6}
for _, m in M.iloc[job::nj].iterrows():
    t0 = time.time(); ra0, de0 = m.ra, m.dec; cd = np.cos(np.radians(de0))
    d = A.cone(ra0, de0, 0.95)
    if d is None or len(d) < 300: print("empty", m.fid, flush=True); continue
    d = d.reset_index(drop=True); rng = np.random.default_rng(int(m.fid))
    bins = np.arange(18, 26.01, 0.25); gi = np.digitize(d.m1, bins); med = pd.Series(d.e1.values).groupby(gi).median()
    gc = bins[np.clip(med.index.values, 1, len(bins) - 1) - 1] + 0.125; ec = med.values; sig = lambda x: np.interp(x, gc, ec, left=ec[0], right=0.5)
    f = S[S.fid == m.fid]; obs = {}
    for bnd in "gri": s = sig(f[bnd].values - DB[bnd]); obs[bnd] = f[bnd].values + rng.normal(0, s); obs["e" + bnd] = s
    fk = pd.DataFrame(dict(ra=ra0 + f.dx.values / cd, dec=de0 + f.dy.values, m1=obs["g"], m2=obs["r"], m3=obs["i"], e1=obs["eg"]))
    fk = fk[(fk.m1 < 25.8) & (fk.e1 < 0.2)]
    if np.isnan(d.m3).mean() > 0.5: fk["m3"] = np.nan
    pts = [("inj", ra0, de0, True), ("null0", ra0, de0, False)] + [(f"null{k+1}", ra0 + 0.3 * np.cos(k * 1.571 + .7) / cd, de0 + 0.3 * np.sin(k * 1.571 + .7), False) for k in range(4)]
    for tag, ca, cdd, add in pts:
        D = pd.concat([d, fk], ignore_index=True) if add else d
        X = np.c_[D.m1, D.m1 - D.m2, D.m2 - D.m3]; zc = zi = 0.0
        for ST, RW, R0, R1 in A.SCALES:
            ph = rng.uniform(0, ST / 60, 2); ys = np.arange(-2, 3) * ST / 60 + ph[1] - ST / 120; xs = np.arange(-2, 3) * ST / 60 + ph[0] - ST / 120
            cen = [(ca + x / cd, cdd + y) for y in ys for x in xs if np.hypot(x, y) <= 1.5 * ST / 60]
            R = scan(D.ra.values, D.dec.values, X, step=ST / 60, rw=RW / 60, r0=R0 / 60, r1=R1 / 60, centres=cen, g=D.m1.values, eg=D.e1.values)
            zc = max(zc, float(np.nanmax(R[:, 2])) if len(R) else 0.0); zi = max(zi, iso_scan(D, cen, RW, R0, R1))
        r = dict(fid=int(m.fid), pop=m["pop"], MV=m.MV, dist=m.dist, tag=tag, n_inj=len(fk), z_cwola=round(zc, 2), z_iso=round(zi, 2))
        print(r, flush=True); pd.DataFrame([r]).to_csv(out_fn, mode="a", header=not os.path.exists(out_fn), index=False)
    print("sec", int(time.time() - t0), flush=True)
