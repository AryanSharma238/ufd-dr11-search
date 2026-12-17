"""Gaia DR4 adapter: bulk Parquet from ESA CDN (column-projected HTTP range reads). Features: G, BP, RP + pmra, pmdec, parallax.
Region folders are HEALPix-nest digit strings: 1 hex-digit base pixel + quad digits (order = len-2)."""
import io, functools, urllib.request, numpy as np, pandas as pd, healpy as hp, fsspec, pyarrow.parquet as pq
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"
COLS = ["ra", "dec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_g_mean_flux_over_error", "pmra", "pmdec",
        "parallax", "parallax_error", "ruwe", "ebpminrp"]
EXTRA = ["pmra", "pmdec", "parallax"]
CHUNK = True
STEP, RW, R0, R1 = 8, 6, 12, 30          # nearby (Gaia-visible) dwarfs are large on the sky
@functools.lru_cache(1)
def files():
    t = urllib.request.urlopen(CDN + "_data_file_sizes.txt", timeout=120).read().decode()
    m = {}
    for line in t.splitlines():
        p = line.split()[0][2:]; reg = p.split("region=")[1].split("/")[0]; m.setdefault(reg, []).append(p)
    return m
def code(nest_pix, order):
    base, rest = nest_pix >> (2 * order), nest_pix & ((1 << (2 * order)) - 1)
    q = "".join(str((rest >> (2 * (order - 1 - i))) & 3) for i in range(order)); return f"{base:X}" + q
def regions_for(ra, dec, r):
    F = files(); out = set()
    for p in hp.query_disc(32, hp.ang2vec(ra, dec, lonlat=True), np.radians(r), inclusive=True, nest=True):
        c = code(int(p), 5)
        for L in range(len(c), 0, -1):
            if c[:L] in F: out.add(c[:L]); break
        else:
            out.update(k for k in F if k.startswith(c))           # finer regions inside this order-5 pixel
    return sorted(out)
FS = fsspec.filesystem("https")
@functools.lru_cache(64)
def read_region(reg):
    frames = []
    for p in files()[reg]:
        with FS.open(CDN + p, block_size=8 * 2**20) as f:
            frames.append(pq.read_table(f, columns=COLS).to_pandas())
    return pd.concat(frames, ignore_index=True)
def cone(ra, dec, r):
    d = pd.concat([read_region(g) for g in regions_for(ra, dec, r)], ignore_index=True)
    dra = ((d.ra - ra + 180) % 360) - 180; d = d[np.hypot(dra * np.cos(np.radians(dec)), d.dec - dec) < r]
    d = d[(d.ruwe < 1.4) & np.isfinite(d.pmra) & np.isfinite(d.phot_bp_mean_mag) & np.isfinite(d.phot_rp_mean_mag)
          & (d.parallax - 3 * d.parallax_error < 0.1)]                    # drop obvious nearby foreground
    if len(d) == 0: return None
    e = d.ebpminrp.fillna(0).clip(lower=0) / 1.339   # ~E(B-V) from E(BP-RP)
    return pd.DataFrame(dict(ra=d.ra, dec=d.dec, m1=d.phot_g_mean_mag - 2.74 * e, m2=d.phot_bp_mean_mag - 3.37 * e,
                             m3=d.phot_rp_mean_mag - 2.04 * e, e1=1.0857 / d.phot_g_mean_flux_over_error,
                             pmra=d.pmra, pmdec=d.pmdec, parallax=d.parallax))
