"""Overdensity maps of faint point sources around a Local Group host. usage: lg_analyze.py HOST
Colour slices in (r-i) and magnitude slices in i; Gaussian kernels 1' and 2'; local background = 15' median; Poisson-like z.
Prints peaks > 5 sigma beyond 3 host half-light radii, and the host's own peak (positive control)."""
import sys, glob, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter, median_filter, maximum_filter
HOSTS = {"NGC6822": (296.236, -14.789, 2.5, 8.5), "IC1613": (16.199, 2.118, 2.5, 5.0), "SextansB": (150.0, 5.333, 1.5, 1.0)}   # r_h here = host extent/3 used for the exclusion zone (3 r_h)   # ra, dec, R deg, host r_h arcmin
h = sys.argv[1]; ra0, de0, R, rh = HOSTS[h]
d = pd.concat([pd.read_parquet(f) for f in glob.glob(f"rubin/lg_{h}/cone_*.parquet")], ignore_index=True)
d = d.round({"ra": 6, "dec": 6}).drop_duplicates(["ra", "dec"]); print(h, len(d), "unique point sources")
x = (d.ra - ra0) * np.cos(np.radians(de0)) * 60; y = (d.dec - de0) * 60; pix = 0.5; n = int(2 * R * 60 / pix) + 1
cov, _, _ = np.histogram2d(x, y, bins=n, range=[[-R * 60, R * 60]] * 2); cov = gaussian_filter((cov > 0).astype(float), 2) > 0.5
res = []
slices = {"all_point": np.isfinite(d.i)} if np.isfinite(d.r).mean() < 0.5 else {"blue_ri<0.2": (d.r - d.i < 0.2), "rgb_0.2-0.7": (d.r - d.i).between(0.2, 0.7), "red_0.7-1.2": (d.r - d.i).between(0.7, 1.2)}
for lab, sel in slices.items():
    for i0, i1 in [(21, 23.5), (22.5, 24.5), (23.5, 25.6)]:
        s = sel & d.i.between(i0, i1); H, _, _ = np.histogram2d(x[s], y[s], bins=n, range=[[-R * 60, R * 60]] * 2)
        for k in (1.0, 2.0):
            sig = k / pix; S = gaussian_filter(H, sig) * (4 * np.pi * sig ** 2)            # counts within ~kernel area
            B = median_filter(gaussian_filter(H, sig) * (4 * np.pi * sig ** 2), size=int(15 / pix)); Z = (S - B) / np.sqrt(np.clip(B, 1, None))
            Z[~cov] = 0; pk = (Z == maximum_filter(Z, size=int(4 / pix))) & (Z > 5)
            for (ix, iy) in zip(*np.where(pk)):
                px = -R * 60 + (ix + 0.5) * pix; py = -R * 60 + (iy + 0.5) * pix
                res.append(dict(slice=lab, imag=f"{i0}-{i1}", k=k, x=px, y=py, sep=np.hypot(px, py), z=Z[ix, iy],
                                ra=ra0 + px / 60 / np.cos(np.radians(de0)), dec=de0 + py / 60))
P = pd.DataFrame(res)
if len(P) == 0: print("no peaks"); raise SystemExit
host = P[(P.sep > 4) & (P.sep < 2.5 * rh)]; print("HOST (control) max z:", round(host.z.max(), 1) if len(host) else "none", "in", host.sort_values("z").tail(1)[["slice", "imag", "k"]].values.tolist())
far = P[P.sep > 3 * rh].copy(); far["cell"] = (far.x // 3).astype(int).astype(str) + "_" + (far.y // 3).astype(int).astype(str)
g = far.sort_values("z", ascending=False).groupby("cell").agg(ra=("ra", "first"), dec=("dec", "first"), sep=("sep", "first"), zmax=("z", "max"), nslice=("slice", "nunique"), nhit=("z", "size"), best=("slice", "first"), imag=("imag", "first")).sort_values("zmax", ascending=False)
print(len(g), "distinct peaks beyond 3 r_h"); print(g.head(25).round(3).to_string()); g.to_csv(f"rubin/lg_{h}_peaks.csv")
