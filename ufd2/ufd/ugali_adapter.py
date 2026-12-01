"""ugali 1.9.0 wrapper, adapted from the earlier ug.py. UNTESTED.
Changes: coverage comes from REAL rows only; ROI is centred on a data-driven seed; options for Stage 6.
UNVERIFIED API: the membership-probability attribute used by drop_brightest()."""
import os
import numpy as np
from .errors import UfdError
from . import config, coverage, tiles

def _imports(cfg):
    config.use_isochrones(cfg); os.environ.setdefault("OMP_NUM_THREADS", "1")
    import healpy as hp
    from ugali.utils.config import Config
    from ugali.utils.logger import logger; logger.setLevel(50)
    from ugali.utils import constants
    import ugali.observation.roi, ugali.observation.mask, ugali.observation.catalog
    from ugali.analysis.loglike import LogLikelihood, createSource, Observation
    constants.MAGERR_PARAMS["census"] = {"g": [-0.9133, -2.0625, 0.0003], "r": [-0.9127, -2.1588, 0.0005],
                                         "i": [-0.9044, -2.2738, 0.0005]}
    chunk = cfg["run"]["color_chunk"]
    def chunked_color(self, distance_modulus, mass_steps=10000, n=chunk):
        c = self.catalog; a = (c.mag_1, c.mag_2, c.mag_err_1, c.mag_err_2)
        return np.concatenate([self.isochrone.pdf(*(v[i:i + n] for v in a), distance_modulus, self.delta_mag, mass_steps)
                               for i in range(0, len(c.mag_1), n)])
    LogLikelihood.calc_signal_color = chunked_color
    return dict(hp=hp, Config=Config, ugali=__import__("ugali"), LogLikelihood=LogLikelihood,
                createSource=createSource, Observation=Observation)

def distance_grid(cfg):
    d = cfg["ugali"]["dm"]
    return np.arange(d["start"], d["stop"] + d["step"] / 2, d["step"])

def nominal_isochrones(cfg):
    u = cfg["ugali"]
    return [(a, z) for z in u["metallicities"] for a in u["ages_gyr"]]

def _config(M, cfg, b2, options):
    u = cfg["ugali"]; inner, outer = options.get("annulus_deg", u["annulus_deg"])
    iso = [dict(name="Bressan2012", age=a, metallicity=z) for a, z in options.get("isochrones", nominal_isochrones(cfg))]
    ext = [e / 60 for e in u["ext_arcmin"]]
    c = M["Config"]({
        "data": {"survey": "des", "release": "census"},
        "catalog": {"dirname": ".", "basename": "x", "lon_field": "RA", "lat_field": "DEC", "objid_field": "ID",
                    "mag_1_band": "g", "mag_2_band": b2, "mag_1_field": "MAG_1", "mag_2_field": "MAG_2",
                    "mag_err_1_field": "ERR_1", "mag_err_2_field": "ERR_2", "mc_source_id_field": "MC",
                    "band_1_detection": True, "selection": None},
        "mask": {"dirname": ".", "basename_1": "x", "basename_2": "x", "minimum_solid_angle": 0.1},
        "coords": {"nside_catalog": u["nside_catalog"], "nside_mask": u["nside_mask"],
                   "nside_likelihood": u["nside_likelihood"], "nside_pixel": u["nside_pixel"],
                   "roi_radius": u["roi_radius_deg"], "roi_radius_annulus": inner, "roi_radius_interior": 0.5,
                   "coordsys": "cel"},
        "mag": {"min": 16.0, "max": 24.5, "n_bins": 85}, "color": {"min": -0.5, "max": 1.0, "n_bins": 15},
        "likelihood": {"delta_mag": 0.03}, "isochrone": {"name": "Bressan2012"}, "kernel": {"name": "RadialPlummer"},
        "scan": {"full_pdf": False, "distance_modulus_array": distance_grid(cfg).tolist(), "extension_array": ext},
        "source": {"richness": {"name": "Richness", "richness": 1000.0},
                   "kernel": {"name": "RadialPlummer", "extension": 0.07},
                   "isochrone": {"name": "Composite", "isochrones": [
                       dict(i, survey="des", band_1="g", band_2=b2, band_1_detection=True) for i in iso]}},
        "output": {k: "x" for k in ["likedir", "likefile", "mergefile", "roifile", "searchdir", "labelfile",
                                     "objectfile", "assocfile", "candfile", "mcmcdir", "mcmcfile"]},
        "batch": {}})
    if outer != u["roi_radius_deg"]:
        c["coords"]["roi_radius"] = outer
    c.filename = None
    return c

def build(cfg, d, occ_real, ra, dec, b2, options=None):
    """d: cone rows around (ra, dec). Returns (LogLikelihood, info)."""
    options = options or {}; M = _imports(cfg); ugali = M["ugali"]
    import ugali.observation.roi, ugali.observation.mask, ugali.observation.catalog
    conf = _config(M, cfg, b2, options)
    off = options.get("maglim_offset", 0.0)
    lim = {b: coverage.depth10(d[b].values, d["e" + b].values) + off for b in ("g", b2)}
    roi = ugali.observation.roi.ROI(conf, ra, dec)
    s = d[(d.g < lim["g"]) & (d[b2] < lim[b2]) & (d.g > 0) & (d[b2] > 0) & (d.eg > 0) & (d["e" + b2] > 0)]
    rec = np.zeros(len(s), dtype=[("ID", "i8"), ("RA", "f8"), ("DEC", "f8"), ("MAG_1", "f4"), ("ERR_1", "f4"),
                                  ("MAG_2", "f4"), ("ERR_2", "f4"), ("MC", "i8")])
    rec["ID"] = np.arange(len(s)); rec["RA"] = s.ra; rec["DEC"] = s.dec
    rec["MAG_1"] = s.g; rec["ERR_1"] = s.eg; rec["MAG_2"] = s[b2]; rec["ERR_2"] = s["e" + b2]
    cat = ugali.observation.catalog.Catalog(conf, data=rec.view(np.recarray))
    frac = occ_real[M["hp"].ang2pix(M["hp"].get_nside(occ_real), roi.pixels.lon, roi.pixels.lat, lonlat=True)].astype(float)

    class ArrayBand(ugali.observation.mask.MaskBand):
        def __init__(self, maglim):
            self.roi = roi; self.config = roi.config; self.nside = 4096
            self.frac_roi_sparse = frac.copy(); self.mask_roi_sparse = np.where(frac > 0, maglim, 0.0)

    mask = ugali.observation.mask.Mask.__new__(ugali.observation.mask.Mask)
    mask.config = conf; mask.roi = roi; mask.mask_1 = ArrayBand(lim["g"]); mask.mask_2 = ArrayBand(lim[b2])
    mask._fracRoiSparse(); mask.minimum_solid_angle = conf["mask"]["minimum_solid_angle"]
    mask._solidAngleCMD(); mask._pruneCMD(mask.minimum_solid_angle); mask._photometricErrors()
    src = M["createSource"](conf, None, lon=ra, lat=dec)
    ll = M["LogLikelihood"](conf, M["Observation"](roi=roi, mask=mask, catalog=cat), src)
    return ll, dict(lim=lim, nstar=int(len(s)), cover=float(frac.mean()))

def scan(ll, lons, lats, dms, exts_deg):
    shape = (len(dms), len(lons)); TS = np.zeros(shape); EX = np.zeros(shape); RI = np.zeros(shape)
    for i, dm in enumerate(dms):
        ll.set_params(distance_modulus=float(dm))
        for j in range(len(lons)):
            ll.set_params(lon=float(lons[j]), lat=float(lats[j]))
            for e in exts_deg:
                ll.set_params(extension=float(e)); ll.sync_params()
                v, rich, _ = ll.fit_richness()
                if not np.isfinite(v):
                    raise UfdError("non-finite likelihood value")
                if 2 * v > TS[i, j]:
                    TS[i, j] = 2 * v; EX[i, j] = e * 60; RI[i, j] = rich
    return TS, EX, RI

def disc_points(nside, ra, dec, radius_arcmin, clip=None):
    import healpy as hp
    p = hp.query_disc(nside, hp.ang2vec(ra, dec, lonlat=True), np.radians(radius_arcmin / 60))
    lo, la = hp.pix2ang(nside, p, lonlat=True)
    if clip is not None:
        k = tiles.sep_arcmin(clip[0], clip[1], lo, la) <= clip[2]
        lo, la = lo[k], la[k]
    return lo, la

def pick_fine_seeds(TS, lons, lats, n, min_sep_arcmin):
    order = np.dstack(np.unravel_index(np.argsort(TS, axis=None, kind="stable")[::-1], TS.shape))[0]
    out = []
    for i, j in order:
        if all(not (abs(int(i) - a) <= 1 and tiles.sep_arcmin(lons[j], lats[j], lons[b], lats[b]) < min_sep_arcmin)
               for a, b in out):
            out.append((int(i), int(j)))
        if len(out) == n:
            break
    return out

def search_seed(cfg, d, occ_real, ra, dec, b2, options=None, ll_info=None):
    """coarse then fine search within window_arcmin of the seed. Can miss the true maximum."""
    u = cfg["ugali"]; options = options or {}
    ll, info = ll_info or build(cfg, d, occ_real, ra, dec, b2, options)
    dms = distance_grid(cfg); ext = [e / 60 for e in options.get("ext_arcmin", u["ext_arcmin"])]
    clip = (ra, dec, u["window_arcmin"])
    lo, la = disc_points(u["coarse_nside"], ra, dec, u["window_arcmin"], clip)
    TS, _, _ = scan(ll, lo, la, dms, [options.get("coarse_ext_arcmin", u["coarse_ext_arcmin"]) / 60])
    best = dict(ts=0.0, ra=float(ra), dec=float(dec), dm=float(dms[0]), ext=float(ext[0] * 60), rich=0.0)
    for i, j in pick_fine_seeds(TS, lo, la, u["n_fine_seeds"], u["fine_seed_sep_arcmin"]):
        flo, fla = disc_points(u["nside_pixel"], lo[j], la[j], u["fine_radius_arcmin"], clip)
        for dm in dms[max(i - 1, 0):i + 2]:
            T, E, R = scan(ll, flo, fla, [dm], ext)
            k = int(T[0].argmax())
            if T[0, k] > best["ts"]:
                best = dict(ts=float(T[0, k]), ra=float(flo[k]), dec=float(fla[k]), dm=float(dm),
                            ext=float(E[0, k]), rich=float(R[0, k]))
    best["sqrt_ts"] = float(np.sqrt(best["ts"])); best.update(info)
    return best

def drop_brightest(cfg, d, occ_real, best, b2, n):
    """rows of d without the n brightest likely members (p > 0.5) of the nominal best fit"""
    ll, _ = build(cfg, d, occ_real, best["ra"], best["dec"], b2)
    ll.set_params(lon=best["ra"], lat=best["dec"], distance_modulus=best["dm"], extension=best["ext"] / 60)
    ll.sync_params(); ll.fit_richness()
    p = getattr(ll, "p", None)
    if p is None:
        raise UfdError("ugali membership probability attribute not found (unverified API)")
    cat = ll.catalog; idx = np.flatnonzero(np.asarray(p) > 0.5)
    idx = idx[np.argsort(np.asarray(cat.mag_1)[idx])][:n]
    keep = np.ones(len(d), bool)
    for k in idx:
        keep &= tiles.sep_arcmin(cat.lon[k], cat.lat[k], d.ra.values, d.dec.values) > 0.5 / 60
    return d[keep]
