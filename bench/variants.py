"""Compare window statistics on cached DR11 fields: dwarf windows vs null windows (>=30' away), same field.
Each variant's sensitivity = dwarf z / null 99.9th percentile (calibrated, so variants are compared at equal false-alarm)."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "bump"); import cwola5 as C
from scipy.stats import poisson, norm, gamma
from sklearn.neighbors import BallTree
K = pd.read_csv("bench/known45.csv").set_index("name")
def stats(X, g, eg, win, side, margin):
    win, side = C._depth_cut(g, eg, win, side, margin) if margin is not None else (win, side)
    if len(win) < 10 or len(side) < 100: return {}
    if len(side) > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False)
    if len(win) > 2000: win = np.random.default_rng(1).choice(win, 2000, replace=False)
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]; y = np.r_[np.ones(len(win)), np.zeros(len(side))]
    p = C._cv_scores(Xa, y, (0, 1)); pw, pr = p[y == 1], np.sort(p[y == 0]); n = len(pw); out = {}
    for q in (0.9, 0.95, 0.98, 0.99):
        k = int((pw > np.quantile(pr, q)).sum()); mu = (1 - q) * n
        out[f"q{int(q*100)}"] = float(norm.isf(np.clip(poisson.sf(k - 1, mu), 1e-300, 1))) if k > mu else 0.0
    out["qmax"] = max(out.values())
    u = (np.searchsorted(pr, pw) + np.searchsorted(pr, pw, side="right")) / (2 * len(pr))
    T = -np.log(np.clip(1 - u, 1 / (2 * len(pr)), 1)).sum(); out["tail"] = float(max(norm.isf(np.clip(gamma.sf(T, n), 1e-300, 1)), 0))
    out["count"] = float((len(win) - len(side) * 0) ); return out
rows = []
for f in sorted(glob.glob("bench/cache/*.npz")):
    nm = f.split("/")[-1][:-4]; k = K.loc[nm]; z = np.load(f); d = {c: z[c] for c in z.files}
    X = np.c_[d["m1"], d["m1"] - d["m2"], d["m2"] - d["m3"]]; T = BallTree(np.radians(np.c_[d["dec"], d["ra"]]), metric="haversine")
    rng = np.random.default_rng(0); cd = np.cos(np.radians(k.dec))
    for RW in (1.5, 3, 6):
        R0, R1 = 2 * RW, 5 * RW
        pts = [("dwarf", k.ra + dx / 60 / cd, k.dec + dy / 60) for dx in (-RW/2, 0, RW/2) for dy in (-RW/2, 0, RW/2)]
        for i in range(25):
            a = rng.uniform(0, 2 * np.pi); r = rng.uniform(30, 60 - R1) / 60; pts.append(("null", k.ra + r * np.cos(a) / cd, k.dec + r * np.sin(a)))
        for tag, a, dd in pts:
            c = np.radians([[dd, a]]); win = T.query_radius(c, np.radians(RW / 60))[0]
            ring = np.setdiff1d(T.query_radius(c, np.radians(R1 / 60))[0], T.query_radius(c, np.radians(R0 / 60))[0])
            for mg in (0.3, 0.0, None):
                s = stats(X, d["m1"], d["e1"], win, ring, mg)
                if s: rows.append(dict(name=nm, RW=RW, tag=tag, margin=str(mg), **s))
    print(nm, flush=True)
R = pd.DataFrame(rows); R.to_csv("bench/variants.csv", index=False)
V = ["q95", "qmax", "tail"]
for mg in ("0.3", "0.0", "None"):
    S = R[R.margin == mg]; thr = {v: np.quantile(S[S.tag == "null"][v], 0.995) for v in V}
    print(f"\nmargin={mg}  null 99.5% thresholds:", {v: round(t, 2) for v, t in thr.items()})
    print((S[S.tag == "dwarf"].groupby("name")[V].max() / pd.Series(thr)).round(2).to_string())
