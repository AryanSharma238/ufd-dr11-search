"""Euclid re-search candidates. usage: cands_v2.py TILEDIR OUTPREFIX
OUTPREFIX_flagged.csv: every window above z=5 (any scale, no cuts), one per 2' cell, with the reason it was or was not kept.
OUTPREFIX_cands.csv: coverage>0.75, |b|>20, outside LMC 12 deg / SMC 6 deg, >10' from LVDB objects, one per 15'."""
import sys, glob, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
fs = [f for f in glob.glob(sys.argv[1] + "/*.csv") if f.split("/")[-1][:-4].isdigit() and open(f).read().count("\n") > 1]
D = pd.concat([d[d.z > 5] for d in (pd.read_csv(f) for f in fs)], ignore_index=True)
D = D.sort_values("z", ascending=False); cd = np.cos(np.radians(D.dec))
D = D[~pd.DataFrame(dict(a=(D.ra * cd * 30).round(), b=(D.dec * 30).round()), index=D.index).duplicated()].reset_index(drop=True)
c = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg)
K = pd.concat([pd.read_csv(f)[["ra", "dec", "rhalf"]] for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "ra" in pd.read_csv(f, nrows=1)]).dropna(subset=["ra", "dec"])
_, s, _ = c.match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
D["status"] = "kept"
big = K[K.rhalf > 10 / 3]; BC = SkyCoord(big.ra.values * u.deg, big.dec.values * u.deg)
wide = np.zeros(len(D), bool)
for k, rh in zip(BC, big.rhalf):                      # large galaxies (Fornax etc.) reach far beyond 10'
    wide |= c.separation(k).arcmin <= 3 * rh
for name, bad in (("near_known", (s.arcmin <= 10) | wide),
                  ("magellanic", (c.separation(SkyCoord(80.9*u.deg, -69.75*u.deg)).deg <= 12) | (c.separation(SkyCoord(13.2*u.deg, -72.8*u.deg)).deg <= 6)),
                  ("low_latitude", np.abs(c.galactic.b.deg) <= 20),
                  ("coverage", ~((D.cov_win.fillna(1) > 0.75) & (D.cov_ring.fillna(1) > 0.75)).values)):
    D.loc[bad, "status"] = name
C = D[D.status == "kept"]; xyz = SkyCoord(C.ra.values*u.deg, C.dec.values*u.deg).cartesian.xyz.value.T
lim = 2 * np.sin(np.radians(15 / 60) / 2); keep = []; taken = np.empty((0, 3))
for i, p in enumerate(xyz):
    if len(taken) and np.min(np.linalg.norm(taken - p, axis=1)) < lim: D.loc[C.index[i], "status"] = "duplicate"; continue
    keep.append(C.index[i]); taken = np.vstack([taken, p])
C = D.loc[keep].copy(); C["name"] = [f"e{i}" for i in range(len(C))]
D.to_csv(sys.argv[2] + "_flagged.csv", index=False)
C[["name", "ra", "dec", "z", "scale", "n_window", "tile"]].to_csv(sys.argv[2] + "_cands.csv", index=False)
print(len(fs), "tiles;", len(D), "flagged;", D.status.value_counts().to_dict()); print(C.groupby("scale").size().to_dict()); print("z quantiles", C.z.quantile([.5,.9,.99]).round(1).tolist() if len(C) else [])
