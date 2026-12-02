"""Real-data test: forced significance at every known dwarf galaxy and globular cluster,
with vs without the metallicity cut (same z definition as search.py)."""
import numpy as np, pandas as pd, sys
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
df = pd.read_parquet(sys.argv[1])
if "parallax_error" in df: df = df[~((df.parallax - 3*df.parallax_error) > 0.1)]
kn = pd.read_csv("run2/known_objects.csv", encoding="utf-8-sig"); kn = kn.rename(columns={kn.columns[0]: "Name"})
T = {"chem": df[df.mh_xgboost < -2.0], "nochem": df}
T = {k: BallTree(np.radians(np.c_[v.dec.values, v.ra.values]), metric="haversine") for k, v in T.items()}
C = np.radians(np.c_[kn.dec.values, kn.ra.values]); out = kn[["Name", "type", "ra", "dec", "dm"]].copy()
for k, t in T.items():
    bg = (t.query_radius(C, np.radians(4.0), count_only=True) - t.query_radius(C, np.radians(1.0), count_only=True)) / (np.pi*15)
    zs = []
    for r in (0.1, 0.2, 0.4, 0.8):
        n = t.query_radius(C, np.radians(r), count_only=True); mu = np.maximum(bg*np.pi*r*r, 1e-3)
        zs.append(np.where(n >= 4, norm.isf(np.clip(poisson.sf(n-1, mu), 1e-300, 1)), 0))
    out[f"z_{k}"] = np.max(zs, 0); out[f"det_{k}"] = out[f"z_{k}"] >= 4
out["dist_kpc"] = 10**(out.dm/5 + 1)/1e3
out.to_csv("xpchem/known_test.csv", index=False)
g = out[out.type == "galaxy"].sort_values("dist_kpc")
print(g[g.dist_kpc < 120][["Name", "dist_kpc", "z_chem", "z_nochem"]].round(1).to_string())
print(out.groupby("type")[["det_chem", "det_nochem"]].agg(["sum", "count"]).to_string())
