"""Stage-2 vetting: Hess difference CMD (window - scaled ring) and radial profile for each candidate."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path[:0] = ["ufd2", "run2/dr11"]; import sweep; from ufd import tiles
C = pd.read_csv("vet/cands9.csv"); rows = []
for i, c in C.iterrows():
    ps = [sweep.tile_stars(int(c.tile), noi=n, gmax=24.5, tile_of=tiles.tile_of) for n in (False, True)]
    d = pd.concat([p for p in ps if p is not None], ignore_index=True)
    d = d[(d.g < 24.5) & (d.r < 24.5) & ((d.maskbits.astype(int) & (2 | 2048)) == 0)]
    dra = ((d.ra - c.ra + 180) % 360) - 180; x = dra * np.cos(np.radians(c.dec)) * 60; y = (d.dec - c.dec) * 60; r = np.hypot(x, y)
    w, g = d[r < 3], d[(r > 6) & (r < 15)]; A = (15**2 - 6**2) / 9
    fig, ax = plt.subplots(1, 3, figsize=(15, 5))
    be = [np.arange(-0.5, 1.8, 0.1), np.arange(17, 24.6, 0.25)]
    Hw, _, _ = np.histogram2d(w.g - w.r, w.g, be); Hr, _, _ = np.histogram2d(g.g - g.r, g.g, be)
    from scipy.ndimage import gaussian_filter
    D = gaussian_filter(Hw - Hr / A, 1.0); v = np.abs(D).max()
    ax[0].imshow(D.T, origin="lower", extent=[be[0][0], be[0][-1], be[1][0], be[1][-1]], aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v)
    ax[0].invert_yaxis(); ax[0].set(xlabel="g - r", ylabel="g", title=f"#{i} Hess difference (window - ring)")
    rb = np.arange(0, 15.1, 1.0); ar = np.pi * (rb[1:]**2 - rb[:-1]**2); cnt, _ = np.histogram(r, rb); bg = len(g) / (np.pi * (15**2 - 6**2))
    ax[1].errorbar(0.5 * (rb[1:] + rb[:-1]), cnt / ar, np.sqrt(cnt) / ar, fmt="o"); ax[1].axhline(bg, color="k", ls="--")
    ax[1].set(xlabel="radius (arcmin)", ylabel="stars / arcmin$^2$", title="radial profile")
    s = r < 15; ax[2].scatter(x[s], y[s], s=1, c="k"); ax[2].scatter(x[r < 3], y[r < 3], s=2, c="r"); ax[2].set_aspect(1)
    ax[2].set(title=f"{c.ra:.3f}, {c.dec:.3f}", xlabel="arcmin", ylabel="arcmin")
    fig.tight_layout(); fig.savefig(f"vet/cmd_{i}.png", dpi=80); plt.close(fig)
    inner = (r < 1.5).sum() / (np.pi * 1.5**2) - bg; outer = ((r > 1.5) & (r < 3)).sum() / (np.pi * (9 - 2.25)) - bg
    rows.append(dict(i=i, ra=c.ra, dec=c.dec, inner_excess_density=round(inner, 3), outer_excess_density=round(outer, 3), bg=round(bg, 3)))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("vet/radial.csv", index=False)
