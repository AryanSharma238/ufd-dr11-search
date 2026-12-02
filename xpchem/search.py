"""Chemistry-based satellite search: clumps of metal-poor XP giants that co-move.
Score per HEALPix centre: Poisson excess of [M/H]<cut giants inside r vs local 4 deg annulus,
plus proper-motion clump test. Validates on known dwarfs."""
import numpy as np, pandas as pd, healpy as hp, sys
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree
df = pd.read_parquet(sys.argv[1]); out = sys.argv[2]
mh = [c for c in df.columns if c.startswith("mh")][0]
arg = sys.argv[3] if len(sys.argv) > 3 else "-2.0"
if arg != "none": df = df[(df[mh] < float(arg))]   # "none" = A/B baseline without chemistry
if "parallax_error" in df: df = df[~((df.parallax - 3*df.parallax_error) > 0.1)]   # drop clearly nearby stars
ra, dec = np.radians(df.ra.values), np.radians(df.dec.values)
X = np.c_[dec, ra]; tree = BallTree(X, metric="haversine")
print("stars", len(df))
nside = 256; pix = np.unique(hp.ang2pix(nside, df.ra.values, df.dec.values, lonlat=True))
cra, cdec = hp.pix2ang(nside, pix, lonlat=True); C = np.radians(np.c_[cdec, cra])
rows = []
bg = tree.query_radius(C, np.radians(4.0), count_only=True) - tree.query_radius(C, np.radians(1.0), count_only=True)
dens = bg / (np.pi*(4**2 - 1**2))
for r in (0.1, 0.2, 0.4, 0.8):
    n = tree.query_radius(C, np.radians(r), count_only=True)
    mu = np.maximum(dens*np.pi*r*r, 1e-3)
    p = poisson.sf(n-1, mu); z = norm.isf(np.clip(p, 1e-300, 1))
    rows.append(pd.DataFrame(dict(ra=cra, dec=cdec, r=r, n=n, mu=mu, z=z)))
R = pd.concat(rows); R = R[(R.n >= 4) & (R.z >= 4)]
R = R.sort_values("z", ascending=False)
# merge peaks within 0.5 deg (greedy, tree-based), cap at 5000 strongest
R = R.head(200000).reset_index(drop=True)
RT = BallTree(np.radians(np.c_[R.dec.values, R.ra.values]), metric="haversine")
used = np.zeros(len(R), bool); keep = []
for i in range(len(R)):
    if used[i]: continue
    keep.append(i); used[RT.query_radius(np.radians([[R.dec[i], R.ra[i]]]), np.radians(0.5))[0]] = True
    if len(keep) >= 5000: break
P = R.iloc[keep].reset_index(drop=True)
# proper-motion coherence of members
if "pmra" in df and len(P):
    sc = []
    for _, s in P.iterrows():
        idx = tree.query_radius(np.radians([[s.dec, s.ra]]), np.radians(s.r))[0]
        pm = df[["pmra", "pmdec"]].values[idx]
        if len(pm) < 3: sc.append(np.nan); continue
        med = np.median(pm, 0); sc.append(np.mean(np.hypot(*(pm-med).T) < 0.5))
    P["pm_frac"] = sc
kn = pd.read_csv("run2/known_objects.csv")
rc = [c for c in kn.columns if c.lower() in ("ra", "ra_deg")][0]; dc = [c for c in kn.columns if c.lower() in ("dec", "dec_deg")][0]
nc = kn.columns[0]
def near(s):
    d = np.hypot((kn[rc]-s.ra)*np.cos(np.radians(s.dec)), kn[dc]-s.dec)
    j = d.idxmin(); return kn.loc[j, nc] if d[j] < 0.5 else ""
if len(P): P["known"] = [near(s) for _, s in P.iterrows()]
P["l"], P["b"] = hp.Rotator(coord=["C", "G"])(P.ra.values, P.dec.values, lonlat=True) if len(P) else ([], [])
P.to_csv(out, index=False)
print(P.head(60).to_string())
print("peaks", len(P), "matched known", (P.known != "").sum() if len(P) else 0)
