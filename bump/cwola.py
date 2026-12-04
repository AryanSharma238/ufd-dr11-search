"""CWoLa bump hunt for Milky Way satellites (model-agnostic, no isochrone).
For each sky window: classifier learns window-stars vs sideband-ring stars from colours/mags only.
Score = window stars exceeding the sideband's own 95th-percentile classifier score (cross-validated),
compared with the 5% expected by chance -> Poisson z. A real satellite = a window population the ring lacks."""
import numpy as np, sys
from scipy.stats import poisson, norm
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import BallTree
def load(f):
    z = np.load(f); m = (z["g"] < 24.5) & (z["r"] < 24.5) & np.isfinite(z["g"]) & np.isfinite(z["r"])
    d = {k: z[k][m] for k in ("ra", "dec", "g", "r", "i")}
    ii = np.where((d["i"] > 10) & (d["i"] < 30), d["i"], np.nan)
    X = np.c_[d["g"], d["g"]-d["r"], d["r"]-ii]
    return d["ra"], d["dec"], X
def window_z(X, win, side, q=0.95, seed=0):
    n1, n0 = len(win), len(side)
    if n1 < 10 or n0 < 100: return 0.0, n1
    if n0 > 4000: side = np.random.default_rng(seed).choice(side, 4000, replace=False); n0 = 4000
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, np.isfinite(Xa).any(0)]; y = np.r_[np.ones(n1), np.zeros(n0)]   # drop all-empty columns (e.g. no i band)
    p = np.zeros(len(y)); w = np.where(y == 1, n0/n1, 1.0)
    for tr, te in StratifiedKFold(3, shuffle=True, random_state=seed).split(Xa, y):
        clf = HistGradientBoostingClassifier(max_iter=30, max_depth=3, learning_rate=0.1, l2_regularization=1.0)
        clf.fit(Xa[tr], y[tr], sample_weight=w[tr]); p[te] = clf.predict_proba(Xa[te])[:, 1]
    thr = np.quantile(p[y == 0], q); k = int((p[y == 1] > thr).sum()); mu = (1-q)*n1
    return float(norm.isf(np.clip(poisson.sf(k-1, mu), 1e-300, 1))) if k > mu else 0.0, n1
def scan(ra, dec, X, step=3/60, rw=2.5/60, r0=5/60, r1=15/60, centres=None, g=None, eg=None):
    if g is not None:
        from cwola5 import window_z6
    T = BallTree(np.radians(np.c_[dec, ra]), metric="haversine")
    if centres is None:
        d0, d1 = np.quantile(dec, [.02, .98]); a0, a1 = np.quantile(ra, [.02, .98])
        cd = np.arange(d0+r1, d1-r1+1e-9, step); centres = [(a, dd) for dd in cd for a in np.arange(a0+r1/np.cos(np.radians(dd)), a1-r1/np.cos(np.radians(dd))+1e-9, step/np.cos(np.radians(dd)))]
    out = []
    for a, dd in centres:
        c = np.radians([[dd, a]])
        win = T.query_radius(c, np.radians(rw))[0]
        ring = np.setdiff1d(T.query_radius(c, np.radians(r1))[0], T.query_radius(c, np.radians(r0))[0])
        if g is not None: z, n = window_z6(X, g, eg, win, ring), len(win)
        else: z, n = window_z(X, win, ring)
        out.append((a, dd, z, n))
    return np.array(out)
if __name__ == "__main__":
    ra, dec, X = load(sys.argv[1]); R = scan(ra, dec, X)
    o = np.argsort(-R[:, 2]); np.savetxt(sys.argv[2], R[o], fmt="%.5f", header="ra dec z n_window")
    print(len(R), "windows; top:"); print(np.round(R[o][:10], 3))
