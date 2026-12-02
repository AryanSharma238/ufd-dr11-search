import sys, json, numpy as np, pandas as pd, healpy as hp
sys.path.insert(0, "ufd2"); sys.path.insert(0, "run2")
from ufd import tiles
from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy import stats
import os; os.chdir("run2"); import stream_match; os.chdir("..")
T = pd.read_csv("rrl/gaia_rrl.csv.gz")
cls = T.best_classification.astype(str).str.upper()
T = T[cls.str.contains("RRAB|RRC")].copy()
feh = T.metallicity.fillna(-1.5).clip(-3, 0); MG = 0.32*feh + 1.11
G0 = T.int_average_g - T.g_absorption.fillna(0); G0 = G0.fillna(T.phot_g_mean_mag)
T["dist"] = 10**((G0 - MG + 5)/5)/1000; c = SkyCoord(T.ra.values*u.deg, T.dec.values*u.deg); T["b"] = c.galactic.b.deg
T = T[(abs(T.b) > 8) & (T.dist > 25) & (T.dist < 250)].copy()
T = T[(tiles.sep_arcmin(80.9, -69.8, T.ra.values, T.dec.values) > 1200) & (tiles.sep_arcmin(13.2, -72.8, T.ra.values, T.dec.values) > 600)]
stream_match.load(); sgr = [v for k, v in stream_match._T.items() if k.lower().startswith("sgr")]
keep = np.ones(len(T), bool)
for tr in sgr:
    tr = tr.iloc[::5]
    for _, p in tr.iterrows():
        s = tiles.sep_arcmin(float(p.ra), float(p.dec), T.ra.values, T.dec.values)/60
        keep &= ~((s < 12) & (abs(T.dist.values/float(p.distance) - 1) < 0.3))
T = T[keep].reset_index(drop=True); print("RR Lyrae used", len(T), flush=True)
nside = 64; pv = hp.ang2vec(T.ra.values, T.dec.values, lonlat=True); lg = np.log10(T.dist.values)
cra, cdec = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)), lonlat=True)
from scipy.spatial import cKDTree
tree = cKDTree(pv); cv = hp.ang2vec(cra, cdec, lonlat=True)
chord = lambda deg: 2*np.sin(np.radians(deg)/2)
peaks = []
for lo in np.arange(np.log10(25), np.log10(250) - 0.149, 0.05):
    sel = (lg >= lo) & (lg < lo + 0.15); idx = np.flatnonzero(sel)
    if len(idx) < 10: continue
    t2 = cKDTree(pv[idx]); nb = t2.query_ball_point(cv, chord(15), return_length=True)
    for R in (1, 2, 3):
        na = t2.query_ball_point(cv, chord(R), return_length=True)
        a_ap = 2*np.pi*(1 - np.cos(np.radians(R))); a_bg = 2*np.pi*(1 - np.cos(np.radians(15))) - a_ap
        mu = np.maximum((nb - na)/a_bg*a_ap, 0.05)
        z = stats.norm.isf(stats.poisson.sf(na - 1, mu)).clip(-10, 40)
        for j in np.flatnonzero((z >= 5) & (na >= 6)):
            peaks.append(dict(ra=float(cra[j]), dec=float(cdec[j]), logd=float(lo + 0.075), d=float(10**(lo + 0.075)), R=R, N=int(na[j]), mu=float(mu[j]), z=float(z[j])))
P = pd.DataFrame(peaks).sort_values("z", ascending=False); keepp = []
for p in P.itertuples():
    if all(tiles.sep_arcmin(p.ra, p.dec, q.ra, q.dec) > 180 or abs(p.logd - q.logd) > 0.1 for q in keepp): keepp.append(p)
P = pd.DataFrame(keepp); print("merged peaks", len(P), flush=True)
rng = np.random.default_rng(20261202)
def clump(sub):
    sub = sub[(sub.pmra_error < 0.6) & (sub.pmdec_error < 0.6) & sub.pmra.notna()]
    if len(sub) < 3: return 0
    X = sub[["pmra", "pmdec"]].values; return int(max(cKDTree(X).query_ball_point(X, 0.4, return_length=True)))
out = []
for p in P.itertuples():
    sel = (abs(lg - p.logd) < 0.075)
    s = tiles.sep_arcmin(p.ra, p.dec, T.ra.values, T.dec.values)/60
    m = clump(T[sel & (s < p.R)]); base = []
    S = T[sel]; sv = hp.ang2vec(S.ra.values, S.dec.values, lonlat=True)
    for _ in range(300):
        k = rng.integers(len(S)); s2 = tiles.sep_arcmin(S.ra.values[k], S.dec.values[k], S.ra.values, S.dec.values)/60
        base.append(clump(S[s2 < p.R]))
    pm = float(np.mean(np.array(base) >= m)) if m > 0 else 1.0
    out.append(dict(p._asdict(), motion_clump=m, p_motion=pm))
R = pd.DataFrame(out).drop(columns=["Index"], errors="ignore"); R.to_csv("rrl/peaks.csv", index=False); print(R.head(40).round(3).to_string(index=False))
