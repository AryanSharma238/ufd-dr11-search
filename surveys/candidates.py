"""All unknown hotspots of a survey: z > ZMIN, |b| > 20, de-duplicated within 15', not within 10' of any LVDB object."""
import sys, glob, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
out, zmin, dst = sys.argv[1], float(sys.argv[2]), sys.argv[3]
D = pd.concat([pd.read_csv(f) for f in glob.glob(f"{out}/*.csv") if not f.split("/")[-1].startswith(("log", "top"))], ignore_index=True)
D["z"] = pd.to_numeric(D.z, errors="coerce"); D = D[D.z > zmin]
if "cov_ring" in D: D = D[(D.cov_win.fillna(1) > 0.75) & (D.cov_ring.fillna(1) > 0.75)]
c = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg); D = D[np.abs(c.galactic.b.deg) > 20]
K = pd.concat([pd.read_csv(f)[["key", "ra", "dec"]] for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "ra" in pd.read_csv(f, nrows=1)]).dropna()
_, s, _ = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
D = D[s.arcmin > 10]; o = []
for _, r in D.sort_values("z", ascending=False).iterrows():
    if any(np.hypot((r.ra - q.ra) * np.cos(np.radians(r.dec)), r.dec - q.dec) < 15 / 60 for q in o): continue
    o.append(r)
C = pd.DataFrame(o); C["name"] = [f"c{i}" for i in range(len(C))]; C[["name", "ra", "dec", "z"]].to_csv(dst, index=False); print(len(C), "candidates")
