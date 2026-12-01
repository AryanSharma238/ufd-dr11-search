"""Stage 6. Variations can only DOWNGRADE a candidate. They must also be run on recovered injections
to measure what they cost. Shape (ellipticity) variation is NOT implemented in this wrapper. UNTESTED."""
from . import ugali_adapter, scoring, tiles

def variations(cfg):
    h = cfg["hostile"]
    v = {"annulus": dict(annulus_deg=h["annulus_deg"]),
         "strict_stars": dict(star_ext_max=h["star_ext_max"]),
         "shallower": dict(maglim_offset=h["maglim_offset"]),
         "drop_brightest": dict(drop_brightest=h["drop_brightest"])}
    for age, z in h["single_isochrones"]:
        v[f"iso_{age:g}_{z:g}"] = dict(isochrones=[(age, z)])
    for e in cfg["ugali"]["ext_arcmin"]:
        v[f"size_{e:g}"] = dict(ext_arcmin=[e], coarse_ext_arcmin=e)
    return v

def variation_unit(cfg, survey, source, rec, name, b2):
    from .chain import _cone
    from .errors import Status
    def fn():
        opt = variations(cfg)[name]
        seed = dict(ra=rec["seed_ra"], dec=rec["seed_dec"])
        d, _, occ = _cone(cfg, source, seed)
        lo, hi = cfg["surveys"][survey]["ugali_ext"]
        d = d[(d.ext >= lo) & (d.ext <= min(hi, opt.get("star_ext_max", hi)))]
        if "drop_brightest" in opt:
            d = ugali_adapter.drop_brightest(cfg, d, occ, rec, b2, opt["drop_brightest"])
        best = ugali_adapter.search_seed(cfg, d, occ, seed["ra"], seed["dec"], b2, options=opt)
        return Status.OK, best
    return fn

def verdict(cfg, survey, rec, fits_by_variation):
    """fits_by_variation: {name: {'r': fit, 'i': fit}}. Every variation must be present."""
    need = set(variations(cfg))
    if set(fits_by_variation) != need or any(set(f) != {"r", "i"} for f in fits_by_variation.values()):
        return dict(complete=False, downgrade=True, failed=sorted(need - set(fits_by_variation)))
    thr = cfg["surveys"][survey]["thresholds"]
    failed = [n for n, f in fits_by_variation.items()
              if scoring.s0(f["r"]["sqrt_ts"], f["i"]["sqrt_ts"], rec["sig"], thr)
              < cfg["hostile"]["keep_fraction"] * rec["s0"]]
    return dict(complete=True, downgrade=bool(failed), failed=sorted(failed))
