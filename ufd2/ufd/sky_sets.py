"""Assign sky BLOCKS to search (S), calibration (C), verification (V) and injection hosts (H). UNTESTED.
Uses only footprint, official mask, galactic latitude, development positions and a fixed hash.
No star counts and no detector output."""
import numpy as np
import pandas as pd
import healpy as hp
from .errors import GateError
from . import tiles

TILE_AREA = 41252.96124941928 / hp.nside2npix(tiles.NSIDE)

def good_fraction(footprint, mask, bad_bits, nside_tile=tiles.NSIDE):
    """fraction of each tile that is in the footprint and unmasked. footprint, mask: RING, same nside."""
    nside = hp.npix2nside(len(mask))
    if len(footprint) != len(mask):
        raise ValueError("footprint and mask must have the same resolution")
    good = (footprint > 0) & ((mask.astype(np.int64) & bad_bits) == 0)
    nest = hp.reorder(good.astype(np.float32), r2n=True)
    frac_nest = nest.reshape(hp.nside2npix(nside_tile), (nside // nside_tile) ** 2).mean(1)
    return hp.reorder(frac_nest, n2r=True)

def dev_positions(cfg, repo_root):
    parts = []
    pub = pd.read_csv(repo_root / "data/published_scores.csv")
    pos = pd.read_csv(repo_root / "data/dev_positions.csv")
    m = pos[pos.key.isin(list(pub.key) + ["grus_2"])]
    if not set(pub.key) <= set(m.key):
        raise GateError("some development objects have no position")
    parts.append(m[["ra_deg", "dec_deg"]].rename(columns=dict(ra_deg="ra", dec_deg="dec")))
    extra = cfg["paths"].get("extra_dev_positions")
    if not extra:
        raise GateError("positions of the 8 earlier alerts are required (paths.extra_dev_positions)")
    parts.append(pd.read_csv(extra)[["ra", "dec"]])
    return pd.concat(parts, ignore_index=True)

def injection_dev_positions(sims_tables, dev_cases):
    """sky positions of the 60 earlier fake-galaxy cases (their real data were searched)"""
    return pd.DataFrame([dict(ra=float(sims_tables[r.survey][int(r.row)]["RA"]),
                              dec=float(sims_tables[r.survey][int(r.row)]["DEC"])) for r in dev_cases.itertuples()])

def eligible_tiles(cfg, frac, dev):
    s = cfg["sets"]; out = []
    for t in np.flatnonzero(frac >= s["min_tile_good_fraction"]):
        ra, dec = tiles.center(int(t))
        if len(dev) and tiles.sep_arcmin(ra, dec, dev.ra.values, dev.dec.values).min() <= s["dev_exclusion_deg"] * 60:
            continue
        out.append(dict(tile=int(t), block=tiles.block_of(int(t)), area=float(frac[t] * TILE_AREA)))
    return pd.DataFrame(out)

def block_abs_b(block, block_nside=8):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra, dec = hp.pix2ang(block_nside, block, nest=True, lonlat=True)
    return abs(SkyCoord(ra * u.deg, dec * u.deg).galactic.b.deg)

def assign(cfg, table, abs_b=block_abs_b):
    """Fixed fallback if the footprint is too small: 3, then 2, then 1 search blocks."""
    s = cfg["sets"]
    blocks = table.groupby("block").agg(area=("area", "sum"), ntiles=("tile", "size")).reset_index()
    blocks["b"] = [abs_b(int(x)) for x in blocks.block]
    blocks["stratum"] = pd.qcut(blocks.b.rank(method="first"), 3, labels=False)
    blocks["h"] = [tiles.hash_key(s["salt"], int(x)) for x in blocks.block]
    queues = [list(blocks[blocks.stratum == k].sort_values("h").block) for k in range(3)]
    area = dict(zip(blocks.block, blocks.area)); ntile = dict(zip(blocks.block, blocks.ntiles))
    for n_strata in (3, 2, 1):
        q = [list(x) for x in queues]
        search = [q[k].pop(0) for k in range(n_strata) if q[k]]
        pool = [b for row in range(max(map(len, q))) for k in range(3) if row < len(q[k]) for b in [q[k][row]]]
        a_s = sum(area[b] for b in search)
        out, ok = dict(S=search), True
        for name, ratio in (("C", s["cal_area_ratio"]), ("V", s["ver_area_ratio"])):
            got = []
            while pool and sum(area[b] for b in got) < ratio * a_s:
                got.append(pool.pop(0))
            ok &= sum(area[b] for b in got) >= ratio * a_s; out[name] = got
        hosts = []
        while pool and sum(ntile[b] for b in hosts) < s["host_min_tiles"]:
            hosts.append(pool.pop(0))
        ok &= sum(ntile[b] for b in hosts) >= s["host_min_tiles"]; out["H"] = hosts
        if ok and len(search) == n_strata:
            return {k: dict(blocks=[int(b) for b in v],
                            tiles=sorted(int(t) for t in table[table.block.isin(v)].tile),
                            area=float(sum(area[b] for b in v))) for k, v in out.items()}
    raise GateError("footprint too small for the preregistered null areas: STOP (do not shrink the nulls)")
