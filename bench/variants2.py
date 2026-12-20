import sys, numpy as np, pandas as pd
sys.path.insert(0, "bump"); import cwola5 as C
from sklearn.neighbors import BallTree
K = pd.read_csv("bench/known45.csv").set_index("name")
def dcut(g, eg, win, side, elo, ehi, margin):
    def depth(ix):
        e = eg[ix]; m = g[ix]; ok = (e > elo) & (e < ehi)
        return np.median(m[ok]) if ok.sum() >= 5 else np.nan
    dw, dr = depth(win), depth(side); lim = np.nanmin([dw, dr]) - margin if np.isfinite([dw, dr]).any() else 99
    return win[g[win] < lim], side[g[side] < lim]
def z(X, g, eg, win, side, elo, ehi, margin):
    win, side = dcut(g, eg, win, side, elo, ehi, margin)
    if len(win) < 10 or len(side) < 100: return 0.0
    if len(side) > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False)
    if len(win) > 2000: win = np.random.default_rng(1).choice(win, 2000, replace=False)
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]; y = np.r_[np.ones(len(win)), np.zeros(len(side))]
    return C._z95(C._cv_scores(Xa, y, (0,)), y)
CFG = {"10sig_m0": (0.08, 0.12, 0.0), "7sig_m0": (0.13, 0.17, 0.0), "5sig_m0": (0.18, 0.22, 0.0)}
rows = []
for nm in sys.argv[1:]:
    k = K.loc[nm]; zz = np.load(f"bench/cache/{nm}.npz"); d = {c: zz[c] for c in zz.files}
    X = np.c_[d["m1"], d["m1"] - d["m2"], d["m2"] - d["m3"]]; T = BallTree(np.radians(np.c_[d["dec"], d["ra"]]), metric="haversine")
    rng = np.random.default_rng(0); cd = np.cos(np.radians(k.dec))
    for RW in (1.5, 3):
        R0, R1 = 2 * RW, 5 * RW
        pts = [("dwarf", k.ra + dx / 60 / cd, k.dec + dy / 60) for dx in (-RW/2, 0, RW/2) for dy in (-RW/2, 0, RW/2)]
        pts += [("null", k.ra + r * np.cos(a) / cd, k.dec + r * np.sin(a)) for a, r in zip(rng.uniform(0, 6.28, 40), rng.uniform(30, 52, 40) / 60)]
        for tag, a, dd in pts:
            c = np.radians([[dd, a]]); win = T.query_radius(c, np.radians(RW / 60))[0]
            ring = np.setdiff1d(T.query_radius(c, np.radians(R1 / 60))[0], T.query_radius(c, np.radians(R0 / 60))[0])
            rows.append(dict(name=nm, RW=RW, tag=tag, **{k2: z(X, d["m1"], d["e1"], win, ring, *v) for k2, v in CFG.items()}))
    print(nm, flush=True)
R = pd.DataFrame(rows); R.to_csv("bench/variants2.csv", index=False)
for v in CFG:
    thr = np.quantile(R[R.tag == "null"][v], 0.99); print(v, "null99", round(thr, 2), (R[R.tag == "dwarf"].groupby("name")[v].max()).round(2).to_dict())
