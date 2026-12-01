"""Gaia rows for fake stars, using real stars as templates. UNTESTED.
For each fake star pick a REAL donor of similar g and g-r from the same area. If the donor has no Gaia
entry, the fake has none (real selection function). Otherwise it inherits the donor's errors, correlation,
RUWE and G-g offset. No external colour transformation and no assumed error curve.
Limit: ignores crowding and any difference between members and field stars (binaries, metallicity)."""
import numpy as np
import pandas as pd
from .. import gaia

def systemic_motion(ra, dec, distance_kpc, sigma_kms, rng):
    """halo-like draw: isotropic Gaussian Galactocentric velocity, including solar reflex motion.
    It is NOT chosen to be easy to separate from the foreground."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, ICRS
    c = SkyCoord(ra * u.deg, dec * u.deg, distance=distance_kpc * u.kpc).transform_to(Galactocentric())
    v = rng.normal(0, sigma_kms, 3) * u.km / u.s
    s = SkyCoord(x=c.x, y=c.y, z=c.z, v_x=v[0], v_y=v[1], v_z=v[2], frame=Galactocentric(),
                 representation_type="cartesian", differential_type="cartesian").transform_to(ICRS())
    return float(s.pm_ra_cosdec.to_value(u.mas / u.yr)), float(s.pm_dec.to_value(u.mas / u.yr))

def donor_index(fake_g, fake_gr, real_g, real_gr, rng, min_cell=10):
    w = 1.0
    while True:
        idx = np.flatnonzero((np.abs(real_g - fake_g) <= 0.25 * w) & (np.abs(real_gr - fake_gr) <= 0.15 * w))
        if len(idx) >= min_cell:
            return int(rng.choice(idx))
        if w > 16:
            return None
        w *= 2

def fake_gaia_rows(cfg, fake_stars, real_stars, real_gaia, pm_truth, distance_kpc, seed):
    rng = np.random.default_rng(seed)
    m = gaia.match_photometry(real_stars, real_gaia, cfg["gaia"]["match_arcsec"])
    # real survey star (identified by its exact g, r) -> matched Gaia row
    lookup = {(row.g, row.r): row for row in m.itertuples(index=False)}
    rg = real_stars.g.values; rgr = (real_stars.g - real_stars.r).values; out = []
    for s in fake_stars.itertuples(index=False):
        j = donor_index(s.g, s.g - s.r, rg, rgr, rng)
        if j is None:
            continue
        donor = lookup.get((real_stars.g.values[j], real_stars.r.values[j]))
        if donor is None or not np.isfinite([donor.pmra_error, donor.pmdec_error, donor.parallax_error]).all():
            continue
        C = gaia.covariances(pd.DataFrame([donor._asdict()]))[0]
        pm = rng.multivariate_normal(pm_truth, C)
        out.append(dict(ra=s.ra, dec=s.dec, parallax=rng.normal(1.0 / distance_kpc, donor.parallax_error),
                        parallax_error=donor.parallax_error, pmra=pm[0], pmdec=pm[1], pmra_error=donor.pmra_error,
                        pmdec_error=donor.pmdec_error, pmra_pmdec_corr=donor.pmra_pmdec_corr,
                        phot_g_mean_mag=s.g + (donor.phot_g_mean_mag - donor.g), ruwe=donor.ruwe))
    return pd.DataFrame(out, columns=gaia.COLS)
