"""Stage 3. Applied identically to search, null and injection runs. Every rejection is logged. UNTESTED."""
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from .errors import ConfigError
from . import coverage, tiles

def load_mask(cfg):
    import fitsio
    path = Path(cfg["paths"]["census_data"]) / cfg["paths"]["official_mask"]
    m = fitsio.read(str(path))["T"].ravel()
    if not hp.isnpixok(len(m)):
        raise ConfigError("mask length is not a HEALPix size")
    return m                              # RING order assumed (UNVERIFIED; as in the earlier code)

def mask_bits(mask, ra, dec):
    return int(mask[hp.ang2pix(hp.npix2nside(len(mask)), ra, dec, lonlat=True)])

def load_known(cfg):
    p = cfg["paths"].get("known_objects")
    if not p:
        raise ConfigError("paths.known_objects is not set; the known-object snapshot must be frozen first")
    t = pd.read_csv(p)
    need = {"name", "ra", "dec", "rhalf_arcmin", "type"}
    if not need <= set(t.columns):
        raise ConfigError(f"known-object table needs columns {sorted(need)}")
    return t

def known_match(cfg, known, ra, dec):
    v = cfg["vetoes"]
    radius = np.maximum(v["known_radius_min_deg"] * 60,
                        v["known_radius_rhalf_factor"] * known.rhalf_arcmin.fillna(0).values)
    hit = tiles.sep_arcmin(ra, dec, known.ra.values, known.dec.values) <= radius
    return known.name[hit].tolist()

def evaluate(cfg, cand, mask, known, d_real, occ_real):
    v = cfg["vetoes"]; reasons = []; ra, dec = cand["ra"], cand["dec"]
    bits = mask_bits(mask, ra, dec)
    if bits & v["mask_bad_bits"]:
        reasons.append(f"official_mask_bits={bits}")
    cover = coverage.disc_cover_fraction(occ_real, ra, dec, v["cover_radius_arcmin"])
    if cover < v["min_cover_fraction"]:
        reasons.append(f"coverage={cover:.2f}")
    spread = coverage.depth_spread(d_real, ra, dec, v["depth_radius_deg"], v["depth_cell_nside"])
    if spread is None:
        reasons.append("depth_unmeasurable")
    elif spread > v["depth_spread_mag"]:
        reasons.append(f"depth_step={spread:.2f}")
    return dict(reasons=reasons, known=known_match(cfg, known, ra, dec), mask_bits=bits,
                cover=cover, depth_spread=spread)
