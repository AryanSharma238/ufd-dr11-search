"""Fake satellite photometry, adapted from the earlier fake.py. UNTESTED.
Added: stars falling on cells with no REAL object are removed (they could not have been observed)."""
import numpy as np
import pandas as pd
from .. import config, coverage

SIM_FILES = {"DES_Y6": "DELVE_Census_sims_DESY6_v2.fits", "DELVE_DR3": "DELVE_Census_sims_DELVEDR3_v2.fits"}
ERRPAR = {"g": [-0.9133, -2.0625, 0.0003], "r": [-0.9127, -2.1588, 0.0005], "i": [-0.9044, -2.2738, 0.0005]}

def sims_table(cfg, survey):
    import fitsio
    from pathlib import Path
    return fitsio.read(str(Path(cfg["paths"]["census_data"]) / SIM_FILES[survey]))

def member_magnitudes(row, seed):
    """apparent g,r,i of member stars above about 0.1 Msun (paper: 0.08)"""
    from ugali.isochrone import factory
    kw = dict(name="Bressan2012", survey="des", age=float(row["AGE"]),
              metallicity=float(np.clip(round(float(row["METAL_Z"]), 5), 1e-4, 1e-3)),
              distance_modulus=float(row["DISTANCE_MODULUS"]))
    a = factory(band_1="g", band_2="r", **kw); b = factory(band_1="g", band_2="i", **kw)
    n = int(round(float(row["STELLAR_MASS"]) / a.stellar_mass()))
    np.random.seed(seed % 2 ** 32)
    m = a.imf.sample(n, np.min(a.mass_init), np.max(a.mass_init))
    f = lambda iso, y: np.interp(m, iso.mass_init, y) + iso.distance_modulus
    return f(a, a.mag_1), f(a, a.mag_2), f(b, b.mag_2)

def efficiency(r, r50, peak, width):
    return peak / (1 + np.exp((r - r50) / width))

def r50_for(cfg, survey, row):
    e = cfg["inject"]["eff_r50"]
    return e["DES_Y6"] if survey == "DES_Y6" else e["DELVE_DR3_offset"] + float(row["MAGLIM_R"])

def plummer_positions(row, n, ra0, dec0, rng):
    u = rng.random(n) * 0.999; R = float(row["EXTENSION"]) * np.sqrt(u / (1 - u)); th = rng.random(n) * 2 * np.pi
    x = R * np.cos(th); y = R * np.sin(th) * (1 - float(row["ELLIPTICITY"])); pa = np.radians(float(row["POSITION_ANGLE"]))
    east = x * np.sin(pa) + y * np.cos(pa); north = x * np.cos(pa) - y * np.sin(pa)
    return (ra0 + east / np.cos(np.radians(dec0 + north))) % 360, dec0 + north

def observed(cfg, survey, row, ra0, dec0, lim, occ_real, seed):
    """returns a DataFrame with the same columns as real star rows (no truth column)"""
    config.use_isochrones(cfg)
    g, r, i = member_magnitudes(row, seed); rng = np.random.default_rng(seed)
    c = cfg["inject"]
    keep = (r < 27) & (rng.random(len(r)) < efficiency(r, r50_for(cfg, survey, row), c["eff_peak"], c["eff_width"]))
    g, r, i = g[keep], r[keep], i[keep]; n = len(r); out = {}
    for b, m in (("g", g), ("r", r), ("i", i)):
        p = ERRPAR[b]; err = 0.01 + np.exp(p[0] * (lim[b] - m) + p[1]) + p[2]
        flux = 10 ** (-0.4 * m); obs = flux + rng.normal(0, flux * err / 1.0857)
        out[b] = np.where(obs > 0, -2.5 * np.log10(np.where(obs > 0, obs, 1)), 99.0); out["e" + b] = err
    out["ra"], out["dec"] = plummer_positions(row, n, ra0, dec0, rng)
    out["ext"] = np.zeros(n, int)
    d = pd.DataFrame(out)
    return d[coverage.on_covered_cell(occ_real, d.ra.values, d.dec.values)].reset_index(drop=True)
