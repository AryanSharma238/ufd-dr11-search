"""Coverage and depth built from the catalogue. UNTESTED. These are substitutes for the authors' inputs.
Fix for the edge-tile bug: simple is only ever given COMPLETE tiles, so every nside-32 tile that the
authors' density step averages over was fully downloaded. Nothing is patched; the invariant is asserted."""
import numpy as np
import healpy as hp
from .errors import DepthError, UfdError
from . import tiles

def occupancy(ra, dec, nside=1024):
    """1 where a coverage cell holds any downloaded REAL object, else 0. Never pass injected stars."""
    occ = np.zeros(hp.nside2npix(nside))
    if len(ra):
        occ[hp.ang2pix(nside, ra, dec, lonlat=True)] = 1.0
    return occ

def assert_complete_layout(ra, dec, loaded_tiles):
    extra = set(np.unique(tiles.tile_of(ra, dec)).tolist()) - set(int(t) for t in loaded_tiles)
    if extra:
        raise UfdError(f"data touch tiles that were not loaded completely: {sorted(extra)[:8]}")

def tile_cover_fraction(occ, tile, nside_cov=1024, nside_tile=tiles.NSIDE):
    nest = hp.ring2nest(nside_tile, int(tile)); k = (nside_cov // nside_tile) ** 2
    sub = hp.nest2ring(nside_cov, np.arange(nest * k, (nest + 1) * k))
    return float(occ[sub].mean())

def disc_cover_fraction(occ, ra, dec, radius_arcmin, nside=1024):
    pix = hp.query_disc(nside, hp.ang2vec(ra, dec, lonlat=True), np.radians(radius_arcmin / 60), inclusive=False)
    return float(occ[pix].mean()) if len(pix) else 0.0

def on_covered_cell(occ, ra, dec, nside=1024):
    return occ[hp.ang2pix(nside, ra, dec, lonlat=True)] > 0

def depth10(mag, err):
    """magnitude where the median PSF error reaches 0.1086 (same definition as the earlier rebuild)"""
    mag = np.asarray(mag, float); err = np.asarray(err, float)
    ok = np.isfinite(mag) & (mag > 19) & (mag < 27) & (err > 0) & (err < 1)
    edges = np.arange(19, 27.01, 0.1); k = np.digitize(mag[ok], edges); e = err[ok]
    for i in range(1, len(edges)):
        v = e[k == i]
        if len(v) > 30 and np.median(v) >= 0.1086:
            return float(edges[i] - 0.05)
    raise DepthError("depth not reached")

def depth_spread(d, ra, dec, radius_deg, cell_nside, band="r"):
    """p90-p10 of depth10 over cells near a position; None if fewer than 4 cells are measurable"""
    near = d[tiles.sep_arcmin(ra, dec, d.ra.values, d.dec.values) <= radius_deg * 60]
    if not len(near):
        return None
    pix = hp.ang2pix(cell_nside, near.ra.values, near.dec.values, lonlat=True)
    vals = []
    for p in np.unique(pix):
        s = near[pix == p]
        try:
            vals.append(depth10(s[band].values, s["e" + band].values))
        except DepthError:
            continue
    if len(vals) < 4:
        return None
    return float(np.percentile(vals, 90) - np.percentile(vals, 10))
