import sys, numpy as np, pandas as pd
sys.path.insert(0, "bump"); import cwola5 as C
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
K = pd.read_csv("bench/known45.csv").set_index("name")
def pz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else 0.0
rows = []
for nm in sys.argv[1:]:
    k = K.loc[nm]; zz = np.load(f"bench/cache/{nm}.npz"); d = {c: zz[c] for c in zz.files}
    g, gr = d["m1"], d["m1"] - d["m2"]; T = BallTree(np.radians(np.c_[d["dec"], d["ra"]]), metric="haversine")
    rng = np.random.default_rng(0); cd = np.cos(np.radians(k.dec))
    for RW in (1, 1.5, 3, 6):
        R0, R1 = 3 * RW, 8 * RW; A = RW ** 2 / (R1 ** 2 - R0 ** 2)
        pts = [("dwarf", k.ra + dx / 60 / cd, k.dec + dy / 60) for dx in (-RW/2, 0, RW/2) for dy in (-RW/2, 0, RW/2)]
        pts += [("null", k.ra + r * np.cos(a) / cd, k.dec + r * np.sin(a)) for a, r in zip(rng.uniform(0, 6.28, 150), rng.uniform(20, 50, 150) / 60)]
        for tag, a, dd in pts:
            c = np.radians([[dd, a]]); win = T.query_radius(c, np.radians(RW / 60))[0]
            ring = np.setdiff1d(T.query_radius(c, np.radians(R1 / 60))[0], T.query_radius(c, np.radians(R0 / 60))[0])
            w2, r2 = C._depth_cut(g, d["e1"], win, ring, 0.0)
            res = dict(name=nm, RW=RW, tag=tag)
            res["dens"] = pz(len(w2), len(r2) * A)
            sel = lambda ix: ix[(gr[ix] > -0.3) & (gr[ix] < 0.9)]
            res["dens_blue"] = pz(len(sel(w2)), len(sel(r2)) * A)
            selb = lambda ix: ix[(gr[ix] > -0.5) & (gr[ix] < 0.3)]
            res["dens_vblue"] = pz(len(selb(w2)), len(selb(r2)) * A)
            rows.append(res)
    print(nm, flush=True)
R = pd.DataFrame(rows); R.to_csv("bench/variants5.csv", index=False)
for v in ("dens_blue", "dens_vblue"):
    for q in (0.99, 0.999):
        thr = np.quantile(R[R.tag == "null"][v], q); print(v, q, "null", round(thr, 2), (R[R.tag == "dwarf"].groupby("name")[v].max()).round(2).to_dict())
