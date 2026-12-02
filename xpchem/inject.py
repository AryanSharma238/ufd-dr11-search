"""A/B injection test: plant fake dwarfs (metal-poor giants, co-moving, Plummer profile) into the
real XP giant catalogue and test detection at the fake's position WITH vs WITHOUT the metallicity cut.
Same detection rule as search.py: any radius in (0.1,0.2,0.4,0.8) deg with n>=4 and Poisson z>=4
against the 1-4 deg annulus. Fake [M/H] ~ N(-2.3, 0.45) (XP noise included), so some members fail the cut."""
import numpy as np, pandas as pd, sys
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
rng = np.random.default_rng(42)
df = pd.read_parquet(sys.argv[1]); out = sys.argv[2]; nfake = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
mh = [c for c in df.columns if c.startswith("mh")][0]
if "parallax_error" in df: df = df[~((df.parallax - 3*df.parallax_error) > 0.1)]
from astropy.coordinates import SkyCoord; import astropy.units as u
# random positions uniform on sky, keep where catalogue has stars
lon = rng.uniform(0, 360, nfake*3); sl = rng.uniform(-1, 1, nfake*3); lat = np.degrees(np.arcsin(sl))
c = SkyCoord(l=lon*u.deg, b=lat*u.deg, frame="galactic").icrs
F = pd.DataFrame(dict(ra=c.ra.deg, dec=c.dec.deg, l=lon, b=lat)).iloc[:nfake]
from astropy.io import fits; from astropy.wcs import WCS
def sfd_ebv(l, b):
    out = np.zeros(len(l))
    for h, m in (("ngp", b >= 0), ("sgp", b < 0)):
        with fits.open(f"/tmp/sfd/SFD_dust_4096_{h}.fits") as f:
            w = WCS(f[0].header); x, y = w.wcs_world2pix(l[m], b[m], 0)
            d = f[0].data; out[m] = d[np.clip(np.round(y).astype(int), 0, d.shape[0]-1), np.clip(np.round(x).astype(int), 0, d.shape[1]-1)]
    return 0.86*out
F["ebv"] = sfd_ebv(F.l.values, F.b.values)
F["N"] = rng.choice([4, 6, 8, 12, 16, 24, 32], len(F)); F["rh"] = rng.choice([0.05, 0.1, 0.2, 0.4], len(F))
def tree_of(d): return BallTree(np.radians(np.c_[d.dec.values, d.ra.values]), metric="haversine")
base = {"chem": df[df[mh] < -2.0], "nochem": df}
trees = {k: tree_of(v) for k, v in base.items()}
def plummer(n, rh):
    a = rh/1.305; x = rng.uniform(0, 1, n); r = a/np.sqrt(x**(-2/3)-1); t = rng.uniform(0, 2*np.pi, n)
    return r*np.cos(t), r*np.sin(t)
res = []
for i, f in F.iterrows():
    dx, dy = plummer(int(f.N), f.rh); fra = f.ra + dx/np.cos(np.radians(f.dec)); fde = f.dec + dy
    e = min(f.ebv, 3.0); fmh = rng.normal(-2.3, 0.45, int(f.N)) + rng.normal(0.5*e, 0.3+0.6*e, int(f.N))
    C = np.radians([[f.dec, f.ra]])
    row = dict(f)
    for k, T in trees.items():
        sel = np.ones(len(fra), bool) if k == "nochem" else (fmh < -2.0)
        FT = BallTree(np.radians(np.c_[fde[sel], fra[sel]]), metric="haversine") if sel.sum() else None
        def cnt(r): 
            n = T.query_radius(C, np.radians(r), count_only=True)[0]
            return n + (FT.query_radius(C, np.radians(r), count_only=True)[0] if FT else 0)
        bg = (cnt(4.0) - cnt(1.0)) / (np.pi*15)
        zs = []
        for r in (0.1, 0.2, 0.4, 0.8):
            n = cnt(r); mu = max(bg*np.pi*r*r, 1e-3)
            zs.append(norm.isf(np.clip(poisson.sf(n-1, mu), 1e-300, 1)) if n >= 4 else 0)
        row[f"z_{k}"] = max(zs); row[f"det_{k}"] = max(zs) >= 4; row[f"nmem_{k}"] = int(sel.sum())
    res.append(row)
R = pd.DataFrame(res); R.to_csv(out, index=False)
R["absb"] = pd.cut(R.b.abs(), [0, 10, 20, 30, 50, 90])
print(R.groupby("absb")[["det_chem", "det_nochem"]].mean().round(3).to_string())
print(R.groupby("N")[["det_chem", "det_nochem"]].mean().round(3).to_string())
b = ((R.det_chem) & (~R.det_nochem)).sum(); c2 = ((~R.det_chem) & (R.det_nochem)).sum()
from scipy.stats import binomtest
print(f"overall chem {R.det_chem.mean():.3f} nochem {R.det_nochem.mean():.3f}; chem-only {b}, nochem-only {c2}, McNemar p={binomtest(b, b+c2).pvalue if b+c2 else 1:.2g}")
