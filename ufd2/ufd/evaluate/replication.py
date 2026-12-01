"""Gate B only. TRUTH-ASSISTED on purpose, to mirror how the paper scores its injections:
position and distance of the fake galaxy are given to the scorer. Never used to search. UNTESTED."""
import numpy as np
from ..errors import Status
from .. import tiles, coverage, simple_adapter, ugali_adapter
from ..inject import fakes
from ..inject.source import InjectedSource
import pandas as pd

def _assisted_scores(cfg, survey, src, real, occ, cone, ra, dec, dm, need):
    """[sqrtTS_gr, sqrtTS_gi, simple SIG] at the GIVEN position and distance"""
    scores = []
    grid = ugali_adapter.distance_grid(cfg); g = float(grid[np.abs(grid - dm).argmin()])
    nside = cfg["ugali"]["nside_pixel"]
    lo_, la_ = tiles.center(int(tiles.tile_of(ra, dec, nside)), nside)
    for b2 in ("r", "i"):
        ll, _ = ugali_adapter.build(cfg, cone, occ, ra, dec, b2)
        TS, _, _ = ugali_adapter.scan(ll, [lo_], [la_], [g], [e / 60 for e in cfg["ugali"]["ext_arcmin"]])
        scores.append(float(np.sqrt(TS.max())))
    sv = cfg["surveys"][survey]; mm = sv["simple_mag_max"]; tile = int(tiles.tile_of(ra, dec))
    sin = src.stars(need)
    coverage.assert_complete_layout(sin.ra.values, sin.dec.values, need)
    ns = simple_adapter.load_namespace(cfg["paths"]["simple_utils"], mm)
    real_in = real.stars(need)
    occ_s = coverage.occupancy(real_in.ra.values, real_in.dec.values, cfg["coverage"]["nside"])
    peaks = simple_adapter.search_one_distance(ns, simple_adapter.to_records(sin, mm, sv["simple_ext"]), g, tile, mm, occ_s)
    near_p = [p["sig"] for p in peaks if np.isfinite(p["sig"]) and tiles.sep_arcmin(ra, dec, p["ra"], p["dec"]) <= 6]
    scores.append(float(max(near_p)) if near_p else 0.0)
    return scores

def object_unit(cfg, survey, real, ra, dec, dm, pub):
    """listed-object regression: no injection, same truth-assisted scoring"""
    def fn():
        need = tiles.input_tiles(int(tiles.tile_of(ra, dec)))
        every = sorted(set(need) | set(tiles.cone_tiles(ra, dec, cfg["ugali"]["roi_radius_deg"])))
        base = real.stars(every)
        occ = coverage.occupancy(base.ra.values, base.dec.values, cfg["coverage"]["nside"])
        lo, hi = cfg["surveys"][survey]["ugali_ext"]
        cone = base[(tiles.sep_arcmin(ra, dec, base.ra.values, base.dec.values) <= 120)
                    & (base.ext >= lo) & (base.ext <= hi)].reset_index(drop=True)
        return Status.OK, dict(pub=[float(x) for x in pub],
                               mine=_assisted_scores(cfg, survey, real, real, occ, cone, ra, dec, dm, need))
    return fn

def case_unit(cfg, survey, real, row_index, table):
    def fn():
        row = table[row_index]
        ra, dec, dm = float(row["RA"]), float(row["DEC"]), float(row["DISTANCE_MODULUS"])
        tile = int(tiles.tile_of(ra, dec)); need = tiles.input_tiles(tile)
        cone_need = tiles.cone_tiles(ra, dec, cfg["ugali"]["roi_radius_deg"])
        base = real.stars(sorted(set(need) | set(cone_need)))
        occ = coverage.occupancy(base.ra.values, base.dec.values, cfg["coverage"]["nside"])
        near = base[tiles.sep_arcmin(ra, dec, base.ra.values, base.dec.values) <= 120]
        lim = {b: coverage.depth10(near[b].values, near["e" + b].values) for b in "gri"}
        fk = fakes.observed(cfg, survey, row, ra, dec, lim, occ, seed=int(row_index))
        out = dict(row=int(row_index), pub=[float(row["UGALI_GR_SIG"]), float(row["UGALI_GI_SIG"]), float(row["SIMPLE_SIG"])])
        for tag, src in (("with", InjectedSource(real, fk, pd.DataFrame())), ("without", real)):
            d = src.stars(sorted(set(need) | set(cone_need)))
            cone = d[tiles.sep_arcmin(ra, dec, d.ra.values, d.dec.values) <= 120].reset_index(drop=True)
            lo, hi = cfg["surveys"][survey]["ugali_ext"]; cone = cone[(cone.ext >= lo) & (cone.ext <= hi)]
            out[tag] = _assisted_scores(cfg, survey, src, real, occ, cone, ra, dec, dm, need)
        out["n_fake"] = int(len(fk))
        return Status.OK, out
    return fn
