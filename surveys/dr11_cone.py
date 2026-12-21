"""DECam DR11 (Legacy Surveys sweeps) cone adapter for the CWoLa scan. PSF stars, clean maskbits, S/N>5 in g,r.
Region (south/north) from env DATASET (default south). Features g, g-r, r-i."""
import os, sys, numpy as np, pandas as pd, fitsio
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "run2", "dr11")); import sweep
SCALES = [(2, 1.5, 3, 7.5), (3, 3, 6, 12), (6, 6, 12, 24), (12, 12, 24, 48)]
COLS = ["RA", "DEC", "TYPE", "FLUX_G", "FLUX_R", "FLUX_I", "FLUX_IVAR_G", "FLUX_IVAR_R", "FLUX_IVAR_I", "MW_TRANSMISSION_G", "MW_TRANSMISSION_R", "MW_TRANSMISSION_I", "MASKBITS"]
CHUNK = True   # contiguous tiles per worker so sweep files get reused
def cone(ra, dec, r):
    cd = max(np.cos(np.radians(dec)), 0.05); names = set()
    for a in np.linspace(ra - r / cd, ra + r / cd, 3 + int(2 * r / cd / 2.5)):
        for d in np.linspace(dec - r, dec + r, 3 + int(2 * r / 2.5)):
            if -90 <= d < 90: names.add(sweep.fname(int(5 * np.floor((a % 360) / 5)), int(5 * np.floor(d / 5))))
    out = []
    for nm in names:
        p = sweep._ensure(nm)
        if p is None: continue
        f = fitsio.FITS(p); rr = f[1]["RA"][:]; dd = f[1]["DEC"][:]
        dra = ((rr - ra + 180) % 360) - 180; idx = np.where(np.hypot(dra * cd, dd - dec) < r)[0]
        if len(idx): out.append(f[1].read(columns=[c for c in COLS if c in f[1].get_colnames()], rows=idx))
        f.close()
    if not out: return None
    a = np.concatenate(out); n = a.dtype.names
    typ = np.char.strip(a["TYPE"].astype(str)); clean = (a["MASKBITS"].astype(np.int64) & (2 | 2048)) == 0   # keep SGA-masked (bit 4096): real dwarfs sit inside SGA ellipses
    with np.errstate(all="ignore"):
        snr = {b: a["FLUX_" + b] * np.sqrt(a["FLUX_IVAR_" + b]) if "FLUX_" + b in n else np.zeros(len(a)) for b in "GRI"}
        mag = {b: 22.5 - 2.5 * np.log10(a["FLUX_" + b] / a["MW_TRANSMISSION_" + b]) if "FLUX_" + b in n else np.full(len(a), np.nan) for b in "GRI"}
    k = (typ == "PSF") & clean & (snr["G"] > 5) & (snr["R"] > 5) & np.isfinite(mag["G"]) & np.isfinite(mag["R"]) & (mag["G"] < 24.5)
    mi = np.where(snr["I"] > 3, mag["I"], np.nan)
    return pd.DataFrame(dict(ra=a["RA"][k].astype(float), dec=a["DEC"][k].astype(float), m1=mag["G"][k], m2=mag["R"][k], m3=mi[k], e1=1.0857 / snr["G"][k]))
