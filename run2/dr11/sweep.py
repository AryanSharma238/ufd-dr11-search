"""Read DR11 stars from the NERSC sweep files instead of the NOIRLab TAP service.
Verified on tile 3848: identical stars and magnitudes (|dg| < 3e-6) to the TAP query, both main and no-i sets."""
import os, fcntl, hashlib, urllib.request, collections, time
import numpy as np, pandas as pd, healpy as hp, fitsio
BASE = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr11/{reg}/sweep/11.0/"
DIR = os.environ.get("SWEEP_DIR", "/tmp/sweeps"); KEEP = int(os.environ.get("SWEEP_KEEP", "5"))
COLS = ["RA","DEC","TYPE","FLUX_G","FLUX_R","FLUX_I","FLUX_IVAR_G","FLUX_IVAR_R","FLUX_IVAR_I",
        "MW_TRANSMISSION_G","MW_TRANSMISSION_R","MW_TRANSMISSION_I","MASKBITS"]
_mem = collections.OrderedDict(); _sums = {}
def region(): return "north" if os.environ.get("DATASET") == "north" else "south"
def fname(ra0, dec0):
    s = lambda d: ("p" if d >= 0 else "m") + f"{abs(d):03d}"
    return f"sweep-{ra0:03d}{s(dec0)}-{ra0+5:03d}{s(dec0+5)}.fits"
def cells(tile, nside=32):
    v = hp.boundaries(nside, int(tile), step=8); ra, dec = hp.vec2ang(v.T, lonlat=True)
    c = hp.pix2ang(nside, int(tile), lonlat=True); ra = np.r_[ra, c[0]]; dec = np.r_[dec, c[1]]
    d0, d1 = int(np.floor(dec.min()/5))*5, int(np.floor(dec.max()/5))*5
    r = (ra - c[0] + 180) % 360 - 180 + c[0]; r0, r1 = int(np.floor(r.min()/5))*5, int(np.floor(r.max()/5))*5
    return sorted({(rr % 360, dd) for rr in range(r0, r1+1, 5) for dd in range(d0, d1+1, 5) if -90 <= dd < 90})
def _checksums():
    reg = region()
    if reg not in _sums:
        txt = urllib.request.urlopen(BASE.format(reg=reg) + f"legacysurvey_dr11_{reg}_sweep_11.0.sha256sum", timeout=120).read().decode()
        _sums[reg] = {l.split()[1].lstrip("*"): l.split()[0] for l in txt.splitlines() if len(l.split()) == 2}
    return _sums[reg]
def _sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
def _ensure(name):
    """download + verify once per runner (file lock shared by processes); None if the sky cell has no file"""
    os.makedirs(DIR, exist_ok=True); p = os.path.join(DIR, region() + "-" + name)
    sums = _checksums()
    if name not in sums: return None
    with open(p + ".lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        if not (os.path.exists(p) and os.path.exists(p + ".ok")):
            for attempt in range(8):
                try:
                    urllib.request.urlretrieve(BASE.format(reg=region()) + name, p + ".part")
                    if _sha(p + ".part") != sums[name]: raise IOError("checksum mismatch " + name)
                    os.replace(p + ".part", p); open(p + ".ok", "w").close(); break
                except Exception:
                    if attempt == 7: raise
                    time.sleep(30 * (attempt + 1))
            fs = sorted((f for f in os.listdir(DIR) if f.endswith(".fits")), key=lambda f: os.path.getmtime(os.path.join(DIR, f)))
            for f in fs[:-KEEP]:
                try: os.remove(os.path.join(DIR, f)); os.remove(os.path.join(DIR, f) + ".ok")
                except OSError: pass
        os.utime(p)
    return p
def _read(name):
    if name in _mem: _mem.move_to_end(name); return _mem[name]
    p = _ensure(name)
    if p is None: d = None
    else:
        f = fitsio.FITS(p); have = f[1].get_colnames(); d = f[1].read(columns=[c for c in COLS if c in have]); f.close()
    _mem[name] = d
    while len(_mem) > 3: _mem.popitem(last=False)
    return d
def tile_stars(tile, noi, gmax=24.5, tile_of=None):
    parts = []
    for ra0, dec0 in cells(tile):
        d = _read(fname(ra0, dec0))
        if d is None or not len(d): continue
        d = d[tile_of(d["RA"].astype(float), d["DEC"].astype(float)) == tile]
        if not len(d): continue
        n = d.dtype.names; typ = np.char.strip(d["TYPE"].astype(str))
        with np.errstate(all="ignore"):
            snr = {b: (d["FLUX_"+b]*np.sqrt(d["FLUX_IVAR_"+b]) if "FLUX_"+b in n else np.zeros(len(d))) for b in "GRI"}
            mag = {b: (22.5 - 2.5*np.log10(d["FLUX_"+b]/d["MW_TRANSMISSION_"+b]) if "FLUX_"+b in n else np.full(len(d), np.nan)) for b in "GRI"}
            k = (typ == "PSF") & (snr["G"] > 5) & (snr["R"] > 5) & (mag["G"] < gmax)
            k &= ~(snr["I"] > 0) if noi else (snr["I"] > 0)
            k &= np.isfinite(mag["G"]) & np.isfinite(mag["R"])
        d = d[k]; s = {b: snr[b][k] for b in "GRI"}; m = {b: mag[b][k] for b in "GRI"}
        parts.append(pd.DataFrame(dict(ra=d["RA"].astype(float), dec=d["DEC"].astype(float), g=m["G"], r=m["R"],
            i=np.full(len(d), 99.0) if noi else m["I"], eg=1.0857/s["G"], er=1.0857/s["R"],
            ei=np.full(len(d), 9.9) if noi else 1.0857/s["I"], ext=np.zeros(len(d), int), maskbits=d["MASKBITS"].astype(np.int64))))
    return pd.concat(parts, ignore_index=True) if parts else None
