"""Gaia proper-motion clump test: do window stars share a common motion (real cluster) vs the ring field?"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path[:0] = ["vet", "run2/dr11", "bump"]; import vet2
T = [("h5_211", 297.4660, -30.6333), ("h5_361", 234.4618, -83.7831), ("CentaurusI(+)", 189.5956, -40.9103)]
fig, ax = plt.subplots(1, 3, figsize=(15, 5))
for k, (name, ra, dec) in enumerate(T):
    d = vet2.box(ra, dec); pm = (d.PMRA_IVAR > 0) & (d.PMDEC_IVAR > 0) & np.isfinite(d.PMRA)
    epm = np.hypot(1 / np.sqrt(d.PMRA_IVAR.where(pm, np.nan)), 1 / np.sqrt(d.PMDEC_IVAR.where(pm, np.nan)))
    plx_ok = ~((d.PARALLAX_IVAR > 0) & (d.PARALLAX * np.sqrt(d.PARALLAX_IVAR.clip(1e-9)) > 5))          # drop clear nearby foreground
    g = pm & plx_ok & (epm < 1.5)
    W, R = g & (d.rad < 2.5), g & (d.rad > 6) & (d.rad < 15); A = (15**2 - 6**2) / 2.5**2
    # find densest PM clump among window stars, then count window vs (ring scaled) inside 0.7 mas/yr of it
    pw = np.c_[d.PMRA[W], d.PMDEC[W]]; pr = np.c_[d.PMRA[R], d.PMDEC[R]]; best = (0, None, 0)
    for c in pw:
        nw = int((np.hypot(*(pw - c).T) < 0.7).sum()); nr = (np.hypot(*(pr - c).T) < 0.7).sum() / A
        if nw - nr > best[0]: best = (nw - nr, c, nw, nr)
    print(name, f"Gaia stars: window {W.sum()} ring/area-scaled {R.sum()/A:.1f}", "| best PM clump", None if best[1] is None else
          f"at ({best[1][0]:.2f},{best[1][1]:.2f}) mas/yr: window {best[2]} vs expected {best[3]:.2f}", flush=True)
    ax[k].scatter(d.PMRA[R], d.PMDEC[R], s=2, c="0.6", label="ring"); ax[k].scatter(d.PMRA[W], d.PMDEC[W], s=12, c="r", label="window")
    ax[k].set(xlim=(-15, 10), ylim=(-15, 10), xlabel="pmRA (mas/yr)", ylabel="pmDec", title=name); ax[k].legend()
fig.tight_layout(); fig.savefig("vet/pm.png", dpi=80)
