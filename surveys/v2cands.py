"""DR11 v2 candidates: null-calibrated per-scale thresholds, coverage, |b|>20, not within 10' of LVDB objects, dedup 15'. usage: v2cands.py OUTDIR DST"""
import sys, glob, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
TH = {1.5: 5.2, 3: 5.21, 6: 5.18, 12: 7.26, -1.5: 5.45, -3: 5.45}
D = pd.concat([pd.read_csv(f) for f in glob.glob(sys.argv[1] + "/*.csv") if f.split("/")[-1][:-4].isdigit() and open(f).read().count("\n") > 1], ignore_index=True)
D["thr"] = D.scale.map(TH); D = D[(D.z > D.thr) & (D.cov_win.fillna(1) > 0.75) & (D.cov_ring.fillna(1) > 0.75)]
c = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg); D = D[(np.abs(c.galactic.b.deg) > 20) & (c.separation(SkyCoord(80.9*u.deg,-69.75*u.deg)).deg > 12) & (c.separation(SkyCoord(13.2*u.deg,-72.8*u.deg)).deg > 6)]
K = pd.concat([pd.read_csv(f)[["key", "ra", "dec"]] for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "ra" in pd.read_csv(f, nrows=1)]).dropna()
_, s, _ = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
D = D[s.arcmin > 10]; D["ratio"] = D.z / D.thr; o = []
for _, r in D.sort_values("ratio", ascending=False).iterrows():
    if any(np.hypot((r.ra - q.ra) * np.cos(np.radians(r.dec)), r.dec - q.dec) < 15 / 60 for q in o): continue
    o.append(r)
C = pd.DataFrame(o); C["name"] = [f"v{i}" for i in range(len(C))]
C[["name", "ra", "dec", "z", "scale", "ratio", "n_window", "tile"]].to_csv(sys.argv[2], index=False); print(len(C), "candidates"); print(C.head(25).to_string())
