"""Per-survey report: known-dwarf recovery (positive controls) + top unknown hotspots. usage: report.py OUTDIR TILES.json"""
import sys, glob, json, numpy as np, pandas as pd, healpy as hp
from astropy.coordinates import SkyCoord; import astropy.units as u
out, tiles = sys.argv[1], set(json.load(open(sys.argv[2])))
D = pd.concat([pd.read_csv(f) for f in glob.glob(f"{out}/*.csv") if not f.split("/")[-1].startswith("log")], ignore_index=True)
D["z"] = pd.to_numeric(D.z, errors="coerce"); D = D[np.isfinite(D.z)]
if "cov_ring" in D: n0 = len(D); D = D[(D.cov_win > 0.75) & (D.cov_ring > 0.75)]; print(f"coverage cut kept {len(D)} of {n0} windows")
print(f"{D.tile.nunique()} of {len(tiles)} tiles done, {len(D)} windows; z quantiles 50/99/99.9/max:",
      np.round(D.z.quantile([.5, .99, .999, 1]).values, 2))
K = []
for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") + glob.glob("lvdb/*.csv"):
    t = pd.read_csv(f)
    if "ra" in t: K.append(t[["key", "ra", "dec"]].assign(cat=f.split("/")[-1].replace(".csv", "")))
K = pd.concat(K).dropna(subset=["ra", "dec"]); kc = SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg)
dc = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg)
done = set(D.tile.unique())
print("\nPOSITIVE CONTROLS (known MW dwarfs inside scanned tiles): best z within 6'")
for _, k in K[K.cat == "dwarf_mw"].iterrows():
    if hp.ang2pix(32, k.ra, k.dec, lonlat=True) not in done: continue
    s = dc.separation(SkyCoord(k.ra * u.deg, k.dec * u.deg)).arcmin; m = s < 6
    print(f"  {k.key:22s} best z = {D.z[m].max() if m.any() else float('nan'):5.2f}  (rank among all windows: top {100*(D.z >= D.z[m].max()).mean() if m.any() else 100:.3f}%)")
D["b"] = dc.galactic.b.deg
i, s, _ = dc.match_to_catalog_sky(kc); D["near"] = K.key.values[i]; D["sep"] = s.arcmin
o = []
for _, r in D[np.abs(D.b) > 20].sort_values("z", ascending=False).iterrows():
    if any(np.hypot((r.ra - q.ra) * np.cos(np.radians(r.dec)), r.dec - q.dec) < 15 / 60 for q in o): continue
    o.append(r)
    if len(o) == 20: break
print("\nTOP 20 HOTSPOTS at |b| > 20 (low-latitude windows:", int((np.abs(D.b) <= 20).sum()), "excluded)")
for r in o: print(f"  {r.ra:9.4f} {r.dec:8.4f}  z={r.z:5.2f} n={int(r.n_window):5d} b={r.b:5.1f}  " + (f"KNOWN {r.near} ({r.sep:.1f}')" if r.sep < 10 else "unknown"))
pd.DataFrame(o).to_csv(f"{out}/top_hotspots.csv", index=False)
