"""Stage-3: score survivors with all four benchmark methods (calibrated p-values) + best isochrone distance; with controls."""
import sys, os, numpy as np, pandas as pd
sys.argv = ["x", "none"]; sys.path[:0] = ["bench", "bump", "ufd2", "run2/dr11"]
import bench8 as B
T = [("cand4", 31.8531, 21.2458, 3787), ("cand6", 7.8637, 22.6672, 3651), ("AndVI(+)", 357.9534, 24.5947, None)]
a = pd.read_csv("vet/candidates.csv"); T[2] = (T[2][0], T[2][1], T[2][2], int(a.tile.iloc[np.argmin(np.hypot(a.ra - 357.9534, a.dec - 24.5947))]))
rows = []
for name, ra, dec, t in T:
    d = B.get(t); rows.append(dict(name=name, ra=ra, dec=dec, **B.scores(d, ra, dec))); print(rows[-1], flush=True)
    rng = np.random.default_rng(t); a0, a1 = np.quantile(d.ra, [.1, .9]); d0, d1 = np.quantile(d.dec, [.1, .9]); k = 0
    while k < 10:
        cra, cde = rng.uniform(a0, a1), rng.uniform(d0, d1)
        if np.hypot((cra - ra) * np.cos(np.radians(dec)), cde - dec) < 0.5: continue
        if ((np.abs(d.ra - cra) < .3) & (np.abs(d.dec - cde) < .3)).sum() < 200: continue
        rows.append(dict(name=f"ctrl_{name}_{k}", ra=cra, dec=cde, **B.scores(d, cra, cde))); k += 1
    pd.DataFrame(rows).to_csv("vet/iso_scores.csv", index=False)
# best-distance scan for candidates
for name, ra, dec, t in T:
    d = B.get(t); cd = np.cos(np.radians(dec)); r = np.hypot((d.ra - ra) * cd, d.dec - dec) * 60
    gr = (d.g - d.r).values; err = np.hypot(d.eg.values, d.er.values)
    from sklearn.neighbors import NearestNeighbors
    best = []
    for dm in B.DMS:
        nn = NearestNeighbors(n_neighbors=1).fit(np.c_[B.TG + dm, B.TC * 5]); ok = nn.kneighbors(np.c_[d.g, gr * 5])[0][:, 0] < 5 * np.maximum(0.1, err)
        nw = int((ok & (r < 3)).sum()); mu = (ok & (r > 6) & (r < 15)).sum() * 9 / (15**2 - 6**2)
        best.append((dm, nw, round(mu, 1), round(B.poisz(nw, mu), 2)))
    print(name, "DM scan (dm, n_win, expected, z):", best, flush=True)
