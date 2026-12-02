"""Chemical matched filter: weight each giant by p_dwarf([M/H]) / p_field([M/H] | sky region),
build weighted HEALPix maps, Gaussian-smooth at several scales, z = local excess / noise.
Outputs unknown peaks (candidates) + scores at known objects."""
import numpy as np, pandas as pd, healpy as hp, sys
df = pd.read_parquet(sys.argv[1], columns=["ra", "dec", "mh_xgboost"]); mh = df.mh_xgboost.values
NS = 1024; pix = hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True)
reg = hp.ang2pix(16, df.ra.values, df.dec.values, lonlat=True)
bins = np.arange(-4.0, 1.01, 0.1); b = np.clip(np.digitize(mh, bins)-1, 0, len(bins)-2)
H = np.zeros((hp.nside2npix(16), len(bins)-1)); np.add.at(H, (reg, b), 1)
H = (H + 0.5) / (H + 0.5).sum(1, keepdims=True) / 0.1          # field pdf per region
c = 0.5*(bins[1:]+bins[:-1]); pd_ = np.exp(-0.5*((c+2.3)/0.5)**2)/(0.5*np.sqrt(2*np.pi))
w = pd_[b] / H[reg, b]; w = np.minimum(w, np.percentile(w, 99.99))
print("stars", len(w), "weight median/99.9%", np.median(w), np.percentile(w, 99.9), flush=True)
npx = hp.nside2npix(NS); W = np.bincount(pix, w, npx); Q = np.bincount(pix, w*w, npx)
om = hp.nside2pixarea(NS); lmax = 3*NS-1
bgW = hp.smoothing(W, fwhm=np.radians(4.0), lmax=lmax); bgQ = hp.smoothing(Q, fwhm=np.radians(4.0), lmax=lmax)
best = np.zeros(npx); bests = np.zeros(npx)
for fw in (4, 8, 16, 32):                                          # arcmin FWHM
    s = np.radians(fw/60)/2.3548
    S = hp.smoothing(W, sigma=s, lmax=lmax)
    z = (S - bgW) / np.sqrt(np.maximum(bgQ, 1e-12) * om / (4*np.pi*s*s))
    m = z > best; best[m] = z[m]; bests[m] = fw
    print("scale", fw, "max z", z.max(), flush=True)
np.save("/tmp/mfz.npy", best)
ra, dec = hp.pix2ang(NS, np.arange(npx), lonlat=True); l, bb = hp.pix2ang(NS, np.arange(npx), lonlat=True)
l, bb = hp.Rotator(coord=["C", "G"])(ra, dec, lonlat=True)
kn = pd.read_csv("run2/known_objects.csv", encoding="utf-8-sig"); kn = kn.rename(columns={kn.columns[0]: "Name"})
kp = hp.ang2pix(NS, kn.ra.values, kn.dec.values, lonlat=True)
kn["z_mf"] = [best[hp.query_disc(NS, hp.ang2vec(r, d, lonlat=True), np.radians(0.15))].max() for r, d in zip(kn.ra, kn.dec)]
kn.drop_duplicates("Name").to_csv("xpchem/mf_known.csv", index=False)
g = kn.drop_duplicates("Name"); g = g[g.type == "galaxy"].copy(); g["dkpc"] = 10**(g.dm/5+1)/1e3
print(g[g.dkpc < 120].sort_values("z_mf", ascending=False)[["Name", "dkpc", "z_mf"]].head(30).round(1).to_string())
# peaks: local maxima z>=5, exclude near known objects and Magellanic Clouds
cand = np.where(best >= 5)[0]
nb = hp.get_all_neighbours(NS, cand); ismax = best[cand] >= np.nanmax(np.where(nb >= 0, best[nb], -1), 0)
cand = cand[ismax]; P = pd.DataFrame(dict(ra=ra[cand], dec=dec[cand], l=l[cand], b=bb[cand], z=best[cand], fwhm=bests[cand]))
from sklearn.neighbors import BallTree
T = BallTree(np.radians(np.c_[kn.dec, kn.ra]), metric="haversine")
d, _ = T.query(np.radians(np.c_[P.dec, P.ra]), k=1); P["dknown_deg"] = np.degrees(d[:, 0])
def sep(r0, d0): return np.degrees(np.arccos(np.clip(np.sin(np.radians(P.dec))*np.sin(np.radians(d0))+np.cos(np.radians(P.dec))*np.cos(np.radians(d0))*np.cos(np.radians(P.ra-r0)), -1, 1)))
P = P[(sep(80.9, -69.8) > 12) & (sep(13.2, -72.8) > 6) & (P.dknown_deg > 0.5)].sort_values("z", ascending=False)
# require several high-weight stars (not one lucky star) inside 1.5x FWHM
hw = w > 1.0; HT = BallTree(np.radians(np.c_[df.dec.values[hw], df.ra.values[hw]]), metric="haversine"); wh = w[hw]
P = P.head(20000).reset_index(drop=True)
idx = HT.query_radius(np.radians(np.c_[P.dec, P.ra]), np.radians(1.5*P.fwhm.values/60))
P["n_mp"] = [len(i) for i in idx]; P["neff"] = [wh[i].sum()**2/max((wh[i]**2).sum(), 1e-9) for i in idx]
# same statistic at known dwarfs, for calibration
kk = g[g.dkpc < 120].copy(); ki = HT.query_radius(np.radians(np.c_[kk.dec, kk.ra]), np.radians(0.2))
kk["n_mp"] = [len(i) for i in ki]; kk["neff"] = [wh[i].sum()**2/max((wh[i]**2).sum(), 1e-9) if len(i) else 0 for i in ki]
print(kk.sort_values("z_mf", ascending=False)[["Name", "z_mf", "n_mp", "neff"]].head(25).round(1).to_string())
P = P[(P.n_mp >= 4) & (P.neff >= 3)]
P.to_csv("xpchem/mf_candidates.csv", index=False)
print("unknown peaks z>=5 with >=4 metal-poor stars, neff>=3:", len(P)); print(P.head(40).round(3).to_string())
