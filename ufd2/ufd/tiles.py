"""HEALPix tile geometry (RING order, lon/lat degrees). UNTESTED."""
import hashlib
import numpy as np
import healpy as hp

NSIDE = 32

def tile_of(ra, dec, nside=NSIDE):
    return hp.ang2pix(nside, ra, dec, lonlat=True)

def center(tile, nside=NSIDE):
    ra, dec = hp.pix2ang(nside, tile, lonlat=True)
    return float(ra), float(dec)

def block_of(tile, nside=NSIDE, block_nside=8):
    nest = hp.ring2nest(nside, tile)
    return int(nest // (nside // block_nside) ** 2)

def neighbors(tile, nside=NSIDE):
    return [int(p) for p in hp.get_all_neighbours(nside, tile) if p >= 0]

def input_tiles(tile, nside=NSIDE):
    """simple's input: the target tile plus its neighbours (all COMPLETE tiles)"""
    return sorted([int(tile)] + neighbors(tile, nside))

def cone_tiles(ra, dec, radius_deg, nside=NSIDE):
    v = hp.ang2vec(ra, dec, lonlat=True)
    return sorted(int(p) for p in hp.query_disc(nside, v, np.radians(radius_deg), inclusive=True))

def sep_arcmin(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    a = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))) * 60

def hash_key(salt, value):
    return hashlib.sha256(f"{salt}:{value}".encode()).hexdigest()
