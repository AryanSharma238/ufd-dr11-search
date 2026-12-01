"""The blind chain for one tile. This module must not import ufd.inject or ufd.evaluate and takes no truth.
Inputs are 'sources' (real or, unknown to this code, real plus extra rows). UNTESTED.

Source protocol:
    stars(tile_list)      -> DataFrame ra,dec,g,r,i,eg,er,ei,ext
    real_rows(tile_list)  -> DataFrame of real rows only, used ONLY for coverage and image-quality vetoes
    gaia(tile_list)       -> DataFrame with gaia.COLS
"""
from .errors import Status
from . import config, tiles, coverage, simple_adapter, ugali_adapter, seeds, scoring, vetoes, gaia
from .budget import check_memory

def simple_unit(cfg, survey, source, tile):
    def fn():
        need = tiles.input_tiles(tile)
        real = source.real_rows(need)
        if not len(source.real_rows([tile])):
            return Status.NO_COVERAGE, dict(seeds=[])
        occ = coverage.occupancy(real.ra.values, real.dec.values, cfg["coverage"]["nside"])
        out = simple_adapter.run_tile(cfg, survey, source.stars(need), need, tile, occ)
        out["seeds"] = seeds.work_list(out.pop("peaks"), cfg["simple"]["loose_sig"], cfg["simple"]["seed_merge_arcmin"])
        out["cover_fraction"] = coverage.tile_cover_fraction(occ, tile)
        check_memory(cfg["run"]["max_rss_gb"])
        return Status.OK, out
    return fn

def _cone(cfg, source, seed):
    need = tiles.cone_tiles(seed["ra"], seed["dec"], cfg["ugali"]["roi_radius_deg"])
    d = source.stars(need); real = source.real_rows(need)
    keep = tiles.sep_arcmin(seed["ra"], seed["dec"], d.ra.values, d.dec.values) <= cfg["ugali"]["roi_radius_deg"] * 60
    occ = coverage.occupancy(real.ra.values, real.dec.values, cfg["coverage"]["nside"])
    return d[keep].reset_index(drop=True), real, occ

def ugali_unit(cfg, survey, source, seed, b2):
    def fn():
        d, _, occ = _cone(cfg, source, seed)
        lo, hi = cfg["surveys"][survey]["ugali_ext"]
        best = ugali_adapter.search_seed(cfg, d[(d.ext >= lo) & (d.ext <= hi)], occ, seed["ra"], seed["dec"], b2)
        check_memory(cfg["run"]["max_rss_gb"])
        return Status.OK, best
    return fn

def gaia_unit(cfg, source, seed, cand, mask, known):
    def fn():
        config.use_isochrones(cfg)
        import ugali.isochrone
        d, real, occ = _cone(cfg, source, seed)
        veto = vetoes.evaluate(cfg, cand, mask, known, real, occ)
        need = tiles.cone_tiles(cand["ra"], cand["dec"], cfg["gaia"]["annulus_deg"][1])
        g = gaia.clean(source.gaia(need), cfg["gaia"])
        m = gaia.match_photometry(d, g, cfg["gaia"]["match_arcsec"])
        ns = simple_adapter.load_namespace(cfg["paths"]["simple_utils"], 30.0)
        iso = ugali.isochrone.factory(name="Bressan2012", survey="des", band_1="g", band_2="r")
        iso.age = 12.0; iso.metallicity = 1e-4; iso.distance_modulus = cand["dm"]
        on = ns["cut_isochrone_path"](m.g.values, m.r.values, m.eg.values, m.er.values, iso,
                                      radius=cfg["gaia"]["iso_radius_mag"]) if len(m) else m.index.values.astype(bool)
        members, pool = gaia.select(cfg, cand, m, on)
        ev = gaia.pm_evidence(members, pool, cfg["gaia"], cfg["gaia"]["seed"])
        return Status.OK, dict(veto=veto, gaia=ev)
    return fn

def run_tile(cfg, survey, source, tile, ledger, mask, known, budget=None, prefix="", seed_filter=None,
             estimates=None):
    """Runs or resumes every unit of one tile. Returns dict(complete, status, records).
    seed_filter is a scheduling filter used only by the injection harness. Each seed is scored
    independently, so skipping far seeds cannot change a scored seed (Gate A checks this)."""
    est = estimates or dict(simple=300.0, ugali=300.0, gaia=300.0)
    base = f"{prefix}{survey}/{tile}"
    s = ledger.run(f"simple/{base}", simple_unit(cfg, survey, source, tile), budget, est["simple"])
    if s["status"] == Status.NO_COVERAGE:
        return dict(complete=True, status=Status.NO_COVERAGE, records=[])
    if s["status"] != Status.OK:
        return dict(complete=False, status=s["status"], records=[])
    records, complete = [], True
    thr = cfg["surveys"][survey]["thresholds"]
    for n, seed in enumerate(s["payload"]["seeds"]):
        if seed_filter is not None and not seed_filter(seed):
            continue
        fits = {}
        for b2 in ("r", "i"):
            u = ledger.run(f"ugali/{base}/{n}/g{b2}", ugali_unit(cfg, survey, source, seed, b2), budget, est["ugali"])
            if u["status"] != Status.OK:
                complete = False
                break
            fits[b2] = u["payload"]
        if len(fits) != 2:
            continue
        value = scoring.s0(fits["r"]["sqrt_ts"], fits["i"]["sqrt_ts"], seed["sig"], thr)
        cand = dict(ra=fits["r"]["ra"], dec=fits["r"]["dec"], dm=fits["r"]["dm"], ext=fits["r"]["ext"])
        rec = dict(id=f"{base}/{n}", tile=int(tile), s0=value, gr=fits["r"]["sqrt_ts"], gi=fits["i"]["sqrt_ts"],
                   sig=seed["sig"], seed_ra=seed["ra"], seed_dec=seed["dec"], E=None, vetoed=False, known=[], **cand)
        if value > cfg["decision"]["s0_floor"]:
            q = ledger.run(f"extra/{base}/{n}", gaia_unit(cfg, source, seed, cand, mask, known), budget, est["gaia"])
            if q["status"] != Status.OK:
                complete = False
                continue
            veto = q["payload"]["veto"]
            rec.update(E=q["payload"]["gaia"]["E"], gaia=q["payload"]["gaia"], vetoed=bool(veto["reasons"]),
                       veto_reasons=veto["reasons"], known=veto["known"])
            records.append(rec)
    return dict(complete=complete, status=Status.OK if complete else "INCOMPLETE", records=records)
