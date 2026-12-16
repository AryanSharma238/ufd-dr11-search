"""Template-free search for distant RR Lyrae groups in Gaia DR4 (co-located in 3D + co-moving)."""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord; import astropy.units as u
D = pd.read_csv("rrl_g17.csv")
D = D[(D.ruwe < 1.4) & D.int_average_g.notna()].copy()
A = D.g_absorption.fillna(0).clip(0, 3)
feh = D.metallicity.fillna(-1.5).clip(-3, 0)
MG = 0.32 * feh + 1.11                                   # Muraveva+2018 M_G–[Fe/H]
D["dm"] = D.int_average_g - A - MG; D["dist"] = 10 ** (D.dm / 5 + 1) / 1e3   # kpc
c = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg)
mc = SkyCoord(ra=[81.28, 13.19, 283.76], dec=[-69.78, -72.83, -30.48], unit="deg")
bad = (c.separation(mc[0]).deg < 15) | (c.separation(mc[1]).deg < 8) | (c.separation(mc[2]).deg < 12)
D = D[~bad & (np.abs(D.b) > 15) & (D.dist > 25)].reset_index(drop=True)
print(len(D), "RRL at D>25 kpc, |b|>15, outside LMC/SMC/Sgr core")
def xyz(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def groups(D):
    P = xyz(D.ra.values, D.dec.values); T = cKDTree(P); out = []
    for i in range(len(D)):
        rad = 0.3 / D.dist.values[i]                       # 300 pc projected
        nb = [j for j in T.query_ball_point(P[i], rad) if j != i]
        nb = [j for j in nb if abs(D.dm.values[j] - D.dm.values[i]) < 0.3]
        ok = []
        for j in nb:
            s = np.hypot(D.pmra_error.values[i], D.pmra_error.values[j]) * 3 + 0.3
            if abs(D.pmra.values[j] - D.pmra.values[i]) < s and abs(D.pmdec.values[j] - D.pmdec.values[i]) < s: ok.append(j)
        if ok: out.append((i, len(ok) + 1))
    return out
G = groups(D); print(len(G), "RRL with ≥1 co-located co-moving companion")
# null: shuffle distances (dm) among stars to break 3D association, keep sky + pm
rng = np.random.default_rng(0); nulls = []
for k in range(5):
    Dn = D.copy(); Dn["dm"] = rng.permutation(D.dm.values); Dn["dist"] = 10 ** (Dn.dm / 5 + 1) / 1e3
    nulls.append(len(groups(Dn)))
print("null (shuffled distances):", nulls)
idx = [i for i, n in G]; R = D.loc[idx].assign(n=[n for i, n in G])
K = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "rhalf" in pd.read_csv(f, nrows=1)]).dropna(subset=["ra", "dec"])
ix, sep, _ = SkyCoord(R.ra.values * u.deg, R.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
R["known"] = K.iloc[ix].key.values; R["ksep_deg"] = sep.deg
R.to_csv("rrl_groups.csv", index=False)
U = R[R.ksep_deg > 1.0].sort_values("dist", ascending=False)
print(len(R), "group members;", len(U), "not within 1 deg of a known object")
print(U[["ra", "dec", "l", "b", "dist", "n", "pmra", "pmdec", "int_average_g", "metallicity"]].head(40).round(3).to_string())
