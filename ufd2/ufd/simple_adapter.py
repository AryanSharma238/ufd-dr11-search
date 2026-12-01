"""Runs the AUTHORS' simple functions (DarkEnergySurvey/simple @ 14dc9fa). UNTESTED.
Same shim as the earlier simple_port.py. Differences: complete tile+neighbour input, projector/tile centre
instead of an object position, and 'no peaks' is reported separately from failure."""
import ast, itertools, types
from pathlib import Path
import numpy as np
from .errors import UfdError
from . import config, tiles, coverage

WANT = ["cut_isochrone_path", "compute_char_density", "compute_local_char_density", "find_peaks",
        "fit_aperture", "search_by_distance"]
NO_PEAKS_MESSAGE = "need at least one array to concatenate"

def extract_functions(source_text, names):
    tree_lines = source_text.split("\n"); out = {}
    for name in names:
        i = next((k for k, l in enumerate(tree_lines) if l.startswith(f"def {name}(")), None)
        if i is None:
            raise UfdError(f"simple source has no function {name}")
        j = i + 1
        while j < len(tree_lines) and (tree_lines[j] == "" or tree_lines[j][0] in " \t"):
            j += 1
        out[name] = "\n".join(tree_lines[i:j])
    return out

def load_namespace(path, mag_max):
    """executes only the six named functions from the pinned file (its hash is part of the lock)"""
    import scipy.ndimage, scipy.interpolate, scipy.stats, healpy as hp
    import ugali.utils.healpix as uh, ugali.utils.projector, ugali.isochrone
    if not hasattr(np, "in1d"):
        np.in1d = np.isin
    class _P:
        def format(self, *a, **k):
            return None
    nd = types.SimpleNamespace(filters=types.SimpleNamespace(gaussian_filter=scipy.ndimage.gaussian_filter),
                               measurements=types.SimpleNamespace(label=scipy.ndimage.label))
    sp = types.SimpleNamespace(ndimage=nd, interpolate=scipy.interpolate, stats=scipy.stats)
    H = types.SimpleNamespace(
        angToPix=lambda n, lon, lat: uh.ang2pix(n, lon, lat),
        subpixel=uh.ud_grade_ipix if not hasattr(uh, "subpixel") else uh.subpixel,
        angToDisc=lambda n, lon, lat, r: uh.ang2disc(n, lon, lat, r))
    ug = types.SimpleNamespace(utils=types.SimpleNamespace(healpix=H, projector=ugali.utils.projector),
                               isochrone=ugali.isochrone)
    ns = dict(np=np, scipy=sp, hp=hp, ugali=ug, print=lambda *a, **k: _P(),
              itertools=types.SimpleNamespace(izip=zip), isoname="Bressan2012", isosurvey="des",
              band_1="G", band_2="R", basis_1="RA", basis_2="DEC", mag_1="G_MAG", mag_2="R_MAG",
              mag_err_1="G_ERR", mag_err_2="R_ERR", mag_dered_1="G_MAG", mag_dered_2="R_MAG", mag_max=mag_max)
    src = Path(path).read_text()
    for name, body in extract_functions(src, WANT).items():
        exec(compile(body, str(path), "exec"), ns)
    return ns

def to_records(d, mag_max, ext_range):
    s = d[(d.ext >= ext_range[0]) & (d.ext <= ext_range[1]) & (d.g < mag_max) & (d.g > 0) & (d.r > 0) & (d.r < 90)]
    names = ["RA", "DEC", "G_MAG", "R_MAG", "G_ERR", "R_ERR"]
    a = np.zeros(len(s), dtype=[(k, "f8") for k in names]).view(np.recarray)
    for k, c in zip(names, ["ra", "dec", "g", "r", "eg", "er"]):
        a[k] = s[c].values
    return a

def dm_grid(cfg, mag_max):
    c = cfg["simple"]
    return np.arange(c["dm_min"], min(mag_max, c["dm_max"]) - 1e-9, c["dm_step"])

def search_one_distance(ns, arr, dm, tile, mag_max, occ):
    """returns a list of peaks; [] means the authors' code ran and found nothing"""
    ra0, dec0 = tiles.center(tile)
    try:
        res = ns["search_by_distance"](32, arr, float(dm), int(tile), ra0, dec0, mag_max, occ)
    except ValueError as e:
        if NO_PEAKS_MESSAGE in str(e):
            return []
        raise
    return [dict(ra=float(res[0][k]), dec=float(res[1][k]), r=float(res[2][k]), sig=float(res[3][k]),
                 dm=float(res[4][k]), nobs=int(res[5][k]), nexp=float(res[7][k])) for k in range(len(res[0]))]

def run_tile(cfg, survey, d, loaded_tiles, tile, occ_real, namespace=None):
    """d: rows of the complete input tiles (may include injected rows; the function cannot tell).
    occ_real: occupancy built from real rows only."""
    config.use_isochrones(cfg)
    s = cfg["surveys"][survey]; mm = s["simple_mag_max"]
    coverage.assert_complete_layout(d.ra.values, d.dec.values, loaded_tiles)
    ns = namespace or load_namespace(cfg["paths"]["simple_utils"], mm)
    arr = to_records(d, mm, s["simple_ext"])
    peaks, empty = [], 0
    for dm in dm_grid(cfg, mm):
        found = search_one_distance(ns, arr, dm, tile, mm, occ_real) if len(arr) else []
        empty += not found
        peaks += found
    return dict(peaks=peaks, n_distances=len(dm_grid(cfg, mm)), n_empty_distances=int(empty), n_stars=int(len(arr)))
