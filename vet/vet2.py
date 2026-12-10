"""Automatic candidate verification on COMPLETE survey data (no tile truncation).
For each position: read every sweep file overlapping a 0.6-deg box, all objects, extra columns, then:
 G1 star excess: PSF stars window(3') vs full ring(6-15'), Poisson z > 3
 G2 not galaxies: non-PSF excess z < max(3, star-excess z)   (excess must be point-like)
 G3 depth matched: |PSFDEPTH_G window - ring| < 0.15 mag and NOBS_G medians equal within 1
 G4 not just faint-limit: star excess with g < 23.5 has z > 2
 G5 method on full data: depth-matched bump hunt (v6) on complete box, best of 2/3/4/8' patches, z > 4
Positive control (Andromeda VI) and random controls are scored identically."""
import sys, os, numpy as np, pandas as pd, fitsio
sys.path[:0] = ["run2/dr11", "bump"]; import sweep; from cwola5 import window_z6
from scipy.stats import poisson, norm
EXTRA = ["RA", "DEC", "TYPE", "FLUX_G", "FLUX_R", "FLUX_I", "FLUX_IVAR_G", "FLUX_IVAR_R", "MW_TRANSMISSION_G", "MW_TRANSMISSION_R",
         "MASKBITS", "NOBS_G", "NOBS_R", "NOBS_I", "PSFDEPTH_G", "PMRA", "PMDEC", "PMRA_IVAR", "PMDEC_IVAR", "PARALLAX", "PARALLAX_IVAR", "GAIA_PHOT_G_MEAN_MAG"]
def box(ra, dec, h=0.6):
    cd = np.cos(np.radians(dec)); out = []
    names = {sweep.fname(int(5 * np.floor((a % 360) / 5)), int(5 * np.floor(d / 5)))
             for a in np.linspace(ra - h / cd, ra + h / cd, 2 + int(2 * h / cd / 2.5)) for d in (dec - h, dec, dec + h)}   # dense RA sampling (near-pole fix)
    for nm in names:
        p = sweep._ensure(nm)
        if p is None: continue
        f = fitsio.FITS(p); rr = f[1]["RA"][:]; dd = f[1]["DEC"][:]
        dra = ((rr - ra + 180) % 360) - 180; idx = np.where((np.abs(dra * cd) < h) & (np.abs(dd - dec) < h))[0]
        if len(idx): out.append(f[1].read(columns=[c for c in EXTRA if c in f[1].get_colnames()], rows=idx))
        f.close()
    a = np.concatenate(out); d = pd.DataFrame({c: (np.char.strip(a[c].astype(str)) if c == "TYPE" else a[c].astype(float)) for c in a.dtype.names})
    with np.errstate(all="ignore"):
        d["g"] = 22.5 - 2.5 * np.log10(d.FLUX_G / d.MW_TRANSMISSION_G); d["r"] = 22.5 - 2.5 * np.log10(d.FLUX_R / d.MW_TRANSMISSION_R)
        d["eg"] = 1.0857 / (d.FLUX_G * np.sqrt(d.FLUX_IVAR_G)); d["er"] = 1.0857 / (d.FLUX_R * np.sqrt(d.FLUX_IVAR_R))
    d["x"] = (((d.RA - ra + 180) % 360) - 180) * cd * 60; d["y"] = (d.DEC - dec) * 60; d["rad"] = np.hypot(d.x, d.y)
    return d
def pz(n, mu): return float(norm.isf(max(poisson.sf(n - 1, mu), 1e-300))) if n > mu else 0.0
def test(d):
    clean = (d.MASKBITS.astype(int) & (2 | 2048)) == 0; ok = np.isfinite(d.g) & np.isfinite(d.r) & (d.g < 24.5) & (d.r < 24.5)
    star = clean & ok & (d.TYPE == "PSF") & (d.eg < 0.2171) & (d.er < 0.2171); gal = clean & ok & (d.TYPE != "PSF")
    W, R = d.rad < 3, (d.rad > 6) & (d.rad < 15)
    # hole-aware area ratio: fraction of 0.5'x0.5' cells containing ANY catalogued object (stars+galaxies) = covered sky
    def covered(mask_r):
        gx = np.arange(-15, 15, 0.5); X, Y = np.meshgrid(gx + 0.25, gx + 0.25); rr = np.hypot(X, Y); inside = mask_r(rr)
        H, _, _ = np.histogram2d(d.x, d.y, [np.append(gx, 15), np.append(gx, 15)]); return (inside & (H.T > 0)).sum() * 0.25
    aw = covered(lambda rr: rr < 3); ar = covered(lambda rr: (rr > 6) & (rr < 15)); A = ar / max(aw, 1e-9)
    def ex(sel): n = int((sel & W).sum()); mu = (sel & R).sum() / A; return n, mu, pz(n, mu)
    o = {}
    o["n_star"], o["exp_star"], o["z_star"] = ex(star); _, _, o["z_gal"] = ex(gal); _, _, o["z_bright"] = ex(star & (d.g < 23.5))
    o["ddepth"] = float(np.nanmedian(d.PSFDEPTH_G[clean & W]) - np.nanmedian(d.PSFDEPTH_G[clean & R]))
    o["dnobs"] = float(np.nanmedian(d.NOBS_G[clean & W]) - np.nanmedian(d.NOBS_G[clean & R]))
    # G3b (added after lb2753): every band the selection needs must cover window and ring equally
    fr = lambda m, c: float((d[c][m & (d.TYPE == "PSF")] > 0).mean())
    o["dcov_r"] = fr(W, "NOBS_R") - fr(R, "NOBS_R"); o["dcov_g"] = fr(W, "NOBS_G") - fr(R, "NOBS_G")
    o["ddepth_mag"] = float(-2.5 * np.log10(max(np.nanmedian(d.PSFDEPTH_G[clean & W]), 1e-9) / max(np.nanmedian(d.PSFDEPTH_G[clean & R]), 1e-9)) / 2)
    s = d[star].reset_index(drop=True); X = np.c_[s.g, s.g - s.r, np.full(len(s), np.nan)]; zb = []
    for rw in (2, 3, 4, 8):
        zb.append(window_z6(X, s.g.values, s.eg.values, np.where(s.rad < rw)[0], np.where((s.rad > 2 * rw) & (s.rad < 4 * rw))[0]))
    o["z_bump6_full"] = float(max(zb))
    ebv = -2.5 * np.log10(d.MW_TRANSMISSION_G.clip(1e-3)) / 3.214   # SFD E(B-V) from the survey's own extinction column
    o["ebv_win"] = float(np.nanmedian(ebv[W])); o["ebv_ring"] = float(np.nanmedian(ebv[R])); o["debv"] = o["ebv_win"] - o["ebv_ring"]
    o["ring_coverage"] = float(np.histogram(np.degrees(np.arctan2(d.y[R], d.x[R])), np.arange(-180, 181, 30))[0].clip(0, 1).mean())
    # G7 local uniqueness: same star-excess test on a 1' grid over the surrounding 1x1 deg; candidate must beat 99% of it
    from scipy.spatial import cKDTree
    P = d[star]; T = cKDTree(np.c_[P.x, P.y]); zz = []
    for gx in np.arange(-30, 30.1, 1.5):
        for gy in np.arange(-30, 30.1, 1.5):
            if np.hypot(gx, gy) < 6: continue
            n = len(T.query_ball_point([gx, gy], 3)); rg = len(T.query_ball_point([gx, gy], 15)) - len(T.query_ball_point([gx, gy], 6))
            zz.append(pz(n, rg / ((15**2 - 6**2) / 9)))
    o["local_frac_higher"] = float(np.mean(np.array(zz) >= o["z_star"])) if zz else 1.0
    o["G7"] = o["local_frac_higher"] < 0.01
    o["G1"] = o["z_star"] > 3; o["G2"] = o["z_gal"] < max(3, o["z_star"]); o["G3b"] = (abs(o["dcov_r"]) < 0.2) & (abs(o["dcov_g"]) < 0.2); o["G3"] = (abs(o["ddepth_mag"]) < 0.15) & (abs(o["dnobs"]) <= 1)
    o["G4"] = o["z_bright"] > 2; o["G5"] = o["z_bump6_full"] > 4; o["G6"] = (abs(o["debv"]) < 0.02) & (o["ring_coverage"] > 0.99); o["PASS"] = all(o[k] for k in ("G1", "G2", "G3", "G3b", "G4", "G5", "G6", "G7"))
    return o
if __name__ == "__main__":
    C = pd.read_csv(sys.argv[1]); rows = []
    if len(sys.argv) > 4: C = C.iloc[int(sys.argv[3])::int(sys.argv[4])]
    for _, c in C.iterrows():
        try: rows.append(dict(name=c["name"], ra=c.ra, dec=c.dec, **test(box(c.ra, c.dec))))
        except Exception as e: rows.append(dict(name=c["name"], ra=c.ra, dec=c.dec, error=repr(e)))
        print(rows[-1], flush=True); pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
