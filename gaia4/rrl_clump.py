"""Local-overdensity test for distant RR Lyrae: count companions (|dm|<0.25, pm-consistent) within 100 pc vs a 0.3–1.5 kpc annulus.
A dwarf is a tight clump; a stream gives a flat profile."""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import poisson, norm
from astropy.coordinates import SkyCoord; import astropy.units as u
exec(open("rrl_groups.py").read().split("def groups")[0])     # same loading/cuts as rrl_groups.py
P = xyz(D.ra.values, D.dec.values); T = cKDTree(P)
dm, pa, pd_, pe = D.dm.values, D.pmra.values, D.pmdec.values, np.hypot(D.pmra_error.values, D.pmdec_error.values)
rows = []
for i in range(len(D)):
    r_in, r0, r1 = 0.10 / D.dist.values[i], 0.3 / D.dist.values[i], 1.5 / D.dist.values[i]
    nb = np.array(T.query_ball_point(P[i], r1)); nb = nb[nb != i]
    if len(nb) == 0: continue
    s = 3 * np.hypot(pe[i], pe[nb]) / np.sqrt(2) + 0.3
    ok = nb[(np.abs(dm[nb] - dm[i]) < 0.25) & (np.abs(pa[nb] - pa[i]) < s) & (np.abs(pd_[nb] - pd_[i]) < s)]
    if len(ok) == 0: continue
    sep = np.arccos(np.clip(P[ok] @ P[i], -1, 1))
    n_in = int((sep < r_in).sum()); n_ann = int(((sep > r0) & (sep < r1)).sum())
    if n_in == 0: continue
    mu = max(n_ann, 0.5) * r_in ** 2 / (r1 ** 2 - r0 ** 2)
    z = float(norm.isf(max(poisson.sf(n_in - 1, mu), 1e-300)))
    rows.append(dict(i=i, ra=D.ra.values[i], dec=D.dec.values[i], l=D.l.values[i], b=D.b.values[i], dist=round(D.dist.values[i], 1),
                     n_in=n_in + 1, n_ann=n_ann, z=round(z, 2), pmra=pa[i], pmdec=pd_[i], feh=D.metallicity.values[i]))
R = pd.DataFrame(rows).sort_values("z", ascending=False)
K = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "rhalf" in pd.read_csv(f, nrows=1)]).dropna(subset=["ra", "dec"])
ix, sep, _ = SkyCoord(R.ra.values * u.deg, R.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
R["known"] = K.iloc[ix].key.values; R["ksep"] = sep.deg.round(2)
R.to_csv("rrl_clump.csv", index=False)
print("recovered known (ksep<0.5):"); print(R[R.ksep < 0.5].drop_duplicates("known")[["known", "dist", "n_in", "z"]].head(25).to_string())
print("\ntop unknown:"); U = R[R.ksep > 0.5]
# one row per clump
keep, used = [], np.zeros(len(U), bool); Q = xyz(U.ra.values, U.dec.values)
for k in range(len(U)):
    if used[k]: continue
    keep.append(k); used |= (Q @ Q[k] > np.cos(np.radians(0.5)))
print(U.iloc[keep][["ra", "dec", "l", "b", "dist", "n_in", "n_ann", "z", "pmra", "pmdec", "feh", "known", "ksep"]].head(25).round(3).to_string())
