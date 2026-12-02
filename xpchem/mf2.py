"""Matched filter with EMPIRICAL false-alarm calibration.
Null skies: permute weights among stars within the same nside-16 region (keeps density & lucky
single stars, destroys real chemical clumps). Threshold T = z at which null skies give <=1 false peak
(|b|>10, outside Magellanic Clouds). Report known dwarfs and unknown peaks above T."""
import numpy as np, pandas as pd, healpy as hp, sys
rng = np.random.default_rng(1)
df = pd.read_parquet(sys.argv[1], columns=["ra", "dec", "mh_xgboost"]); mh = df.mh_xgboost.values
NS = 1024; pix = hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True)
reg = hp.ang2pix(16, df.ra.values, df.dec.values, lonlat=True)
bins = np.arange(-4.0, 1.01, 0.1); b = np.clip(np.digitize(mh, bins)-1, 0, len(bins)-2)
H = np.zeros((hp.nside2npix(16), len(bins)-1)); np.add.at(H, (reg, b), 1)
H = (H+0.5)/(H+0.5).sum(1, keepdims=True)/0.1
c = 0.5*(bins[1:]+bins[:-1]); pdw = np.exp(-0.5*((c+2.3)/0.5)**2)/(0.5*np.sqrt(2*np.pi))
w = pdw[b]/H[reg, b]; w = np.minimum(w, np.percentile(w, 99.99))
npx = hp.nside2npix(NS); om = hp.nside2pixarea(NS); lmax = 3*NS-1
ra, dec = hp.pix2ang(NS, np.arange(npx), lonlat=True); l, bb = hp.Rotator(coord=["C", "G"])(ra, dec, lonlat=True)
def sep(r0, d0): return np.degrees(np.arccos(np.clip(np.sin(np.radians(dec))*np.sin(np.radians(d0))+np.cos(np.radians(dec))*np.cos(np.radians(d0))*np.cos(np.radians(ra-r0)), -1, 1)))
good = (np.abs(bb) > 10) & (sep(80.9, -69.8) > 12) & (sep(13.2, -72.8) > 6)
def zmap(wt):
    W = np.bincount(pix, wt, npx); Q = np.bincount(pix, wt*wt, npx)
    bgW = hp.smoothing(W, fwhm=np.radians(4.0), lmax=lmax); bgQ = hp.smoothing(Q, fwhm=np.radians(4.0), lmax=lmax)
    best = np.zeros(npx)
    for fw in (4, 8, 16, 32):
        s = np.radians(fw/60)/2.3548; S = hp.smoothing(W, sigma=s, lmax=lmax)
        best = np.maximum(best, (S-bgW)/np.sqrt(np.maximum(bgQ, 1e-12)*om/(4*np.pi*s*s)))
    return best
def peaks(z, zmin=4):
    cnd = np.where((z >= zmin) & good)[0]; nb = hp.get_all_neighbours(NS, cnd)
    return cnd[z[cnd] >= np.nanmax(np.where(nb >= 0, z[nb], -1), 0)]
z = zmap(w); print("real map done", flush=True)
nullmax = []
order = np.argsort(reg, kind="stable"); starts = np.r_[0, np.flatnonzero(np.diff(reg[order]))+1, len(reg)]
for k in range(2):
    wn = w.copy()
    for a, e in zip(starts[:-1], starts[1:]):
        ii = order[a:e]; wn[ii] = w[ii][rng.permutation(e-a)]
    zn = zmap(wn); pk = peaks(zn); nullmax.append(np.sort(zn[pk])[::-1])
    print(f"null {k}: peaks>=4 {len(pk)}, top {np.round(nullmax[-1][:5],1)}", flush=True)
allnull = np.sort(np.concatenate(nullmax))[::-1]
T = allnull[1] if len(allnull) > 1 else 4.0      # <=1 false peak per sky on average over 2 nulls (2nd highest of 2 skies)
print(f"THRESHOLD z >= {T:.2f}  (null skies: {len(allnull)} peaks z>=4 total over 2 skies)")
def fap(zv): return (allnull >= zv).sum()/2.0     # expected false peaks per sky at this z
kn = pd.read_csv("run2/known_objects.csv", encoding="utf-8-sig"); kn = kn.rename(columns={kn.columns[0]: "Name"}).drop_duplicates("Name")
kn["z"] = [z[hp.query_disc(NS, hp.ang2vec(r, d, lonlat=True), np.radians(0.15))].max() for r, d in zip(kn.ra, kn.dec)]
kn["false_per_sky"] = [fap(v) for v in kn.z]
g = kn[kn.type == "galaxy"].copy(); g["dkpc"] = 10**(g.dm/5+1)/1e3; g = g[g.dkpc < 120].sort_values("z", ascending=False)
print(g[["Name", "dkpc", "z", "false_per_sky"]].head(30).round(2).to_string())
print("known dwarfs above threshold:", (g.z >= T).sum(), "of", len(g))
pk = peaks(z); P = pd.DataFrame(dict(ra=ra[pk], dec=dec[pk], l=l[pk], b=bb[pk], z=z[pk]))
from sklearn.neighbors import BallTree
d, _ = BallTree(np.radians(np.c_[kn.dec, kn.ra]), metric="haversine").query(np.radians(np.c_[P.dec, P.ra]), k=1)
P["dknown"] = np.degrees(d[:, 0]); P = P[P.dknown > 0.5]; P["false_per_sky"] = [fap(v) for v in P.z]
P = P.sort_values("z", ascending=False); P.to_csv("xpchem/mf2_candidates.csv", index=False); kn.to_csv("xpchem/mf2_known.csv", index=False)
print("UNKNOWN PEAKS ABOVE THRESHOLD:", (P.z >= T).sum()); print(P.head(25).round(3).to_string())
