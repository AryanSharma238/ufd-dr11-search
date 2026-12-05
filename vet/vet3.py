"""Stage-3 on COMPLETE data: Hess difference CMD, radial profile, isochrone distance scan. Centaurus I = known-real comparison."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.argv = ["x", "none"]; sys.path[:0] = ["vet", "bench", "bump", "ufd2", "run2/dr11"]
import vet2, bench8 as B
from scipy.ndimage import gaussian_filter
from sklearn.neighbors import NearestNeighbors
T = [("h5_361", 234.4618, -83.7831), ("h5_211", 297.4660, -30.6333), ("CentaurusI(+)", 189.5956, -40.9103)]
for name, ra, dec in T:
    d = vet2.box(ra, dec); clean = (d.MASKBITS.astype(int) & (2 | 2048)) == 0
    s = d[clean & (d.TYPE == "PSF") & np.isfinite(d.g) & np.isfinite(d.r) & (d.g < 24.5) & (d.r < 24.5)]
    w, g = s[s.rad < 3], s[(s.rad > 6) & (s.rad < 15)]; A = (15**2 - 6**2) / 9
    fig, ax = plt.subplots(1, 3, figsize=(15, 5)); be = [np.arange(-0.5, 1.8, 0.1), np.arange(16, 24.6, 0.25)]
    D = gaussian_filter(np.histogram2d(w.g - w.r, w.g, be)[0] - np.histogram2d(g.g - g.r, g.g, be)[0] / A, 1.0); v = max(np.abs(D).max(), 1e-9)
    ax[0].imshow(D.T, origin="lower", extent=[be[0][0], be[0][-1], be[1][0], be[1][-1]], aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v); ax[0].invert_yaxis()
    best = []; err = np.hypot(s.eg.values, s.er.fillna(0.1).values); gr = (s.g - s.r).values
    for dm in B.DMS:
        nn = NearestNeighbors(n_neighbors=1).fit(np.c_[B.TG + dm, B.TC * 5]); ok = nn.kneighbors(np.c_[s.g, gr * 5])[0][:, 0] < 5 * np.maximum(0.1, err)
        nw = int((ok & (s.rad.values < 3)).sum()); mu = (ok & (s.rad.values > 6) & (s.rad.values < 15)).sum() / A; best.append((dm, nw, round(mu, 1), round(B.poisz(nw, mu), 2)))
    dm0 = max(best, key=lambda x: x[3])[0]; ax[0].plot(B.TC, B.TG + dm0, "k-", lw=1); ax[0].set(xlabel="g-r", ylabel="g", title=f"{name} Hess diff, best DM {dm0}")
    rb = np.arange(0, 15.1, 1.0); cnt, _ = np.histogram(s.rad, rb); ar = np.pi * (rb[1:]**2 - rb[:-1]**2); bg = len(g) / (np.pi * (15**2 - 6**2))
    ax[1].errorbar(0.5 * (rb[1:] + rb[:-1]), cnt / ar, np.sqrt(cnt) / ar, fmt="o"); ax[1].axhline(bg, ls="--", c="k"); ax[1].set(xlabel="arcmin", ylabel="stars/arcmin^2", title="radial profile")
    k = s.rad < 15; ax[2].scatter(s.x[k], s.y[k], s=1, c="k"); ax[2].scatter(w.x, w.y, s=2, c="r"); ax[2].set_aspect(1); ax[2].set(title=f"{ra:.3f} {dec:.3f}")
    fig.tight_layout(); fig.savefig(f"vet/v3_{name}.png", dpi=80); plt.close(fig)
    o = vet2.test(d); print(name, {k: o[k] for k in ("z_star", "debv", "ebv_win", "ebv_ring", "ring_coverage", "G6", "PASS")}, flush=True)
    print(name, "window", len(w), "expected", round(len(g) / A, 1), "| DM scan (dm, n, exp, z):", best, flush=True)
