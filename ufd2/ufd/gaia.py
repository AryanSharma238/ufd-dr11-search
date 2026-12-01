"""Stage 4: do stars chosen WITHOUT proper motion move together? UNTESTED.
Missing or too little data returns available=False. That is 'no information', never pass or fail."""
import numpy as np
import pandas as pd
from . import tiles

COLS = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
        "pmra_pmdec_corr", "phot_g_mean_mag", "ruwe"]

def clean(g, gcfg):
    """quality cuts. The parallax cut is allowed: parallax is not the tested quantity. No proper-motion cut."""
    g = g.dropna(subset=[c for c in COLS])
    return g[(g.ruwe < gcfg["ruwe_max"]) & (g.parallax - gcfg["parallax_nsigma"] * g.parallax_error <= 0)
             & (g.phot_g_mean_mag < gcfg["gmax"])].reset_index(drop=True)

def match_photometry(stars, g, match_arcsec):
    """attach survey g, r to each Gaia row (nearest neighbour, one-to-one)"""
    from scipy.spatial import cKDTree
    def unit(ra, dec):
        a, d = np.radians(ra), np.radians(dec)
        return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
    if not len(stars) or not len(g):
        return g.iloc[0:0].assign(g=[], r=[], eg=[], er=[])
    dist, idx = cKDTree(unit(stars.ra.values, stars.dec.values)).query(
        unit(g.ra.values, g.dec.values), distance_upper_bound=2 * np.sin(np.radians(match_arcsec / 3600) / 2))
    ok = np.isfinite(dist)
    out = g[ok].copy()
    for c in ["g", "r", "eg", "er"]:
        out[c] = stars[c].values[idx[ok]]
    out["_star"] = idx[ok]; out["_dist"] = dist[ok]
    return out.sort_values("_dist").drop_duplicates("_star").drop(columns=["_star", "_dist"]).reset_index(drop=True)

def covariances(t):
    sa, sd, rho = t.pmra_error.values, t.pmdec_error.values, t.pmra_pmdec_corr.values
    C = np.zeros((len(t), 2, 2))
    C[:, 0, 0] = sa ** 2; C[:, 1, 1] = sd ** 2; C[:, 0, 1] = C[:, 1, 0] = rho * sa * sd
    return C

def gauss2(dx, C):
    det = C[..., 0, 0] * C[..., 1, 1] - C[..., 0, 1] ** 2
    q = (C[..., 1, 1] * dx[..., 0] ** 2 - 2 * C[..., 0, 1] * dx[..., 0] * dx[..., 1]
         + C[..., 0, 0] * dx[..., 1] ** 2) / det
    return np.exp(-0.5 * q) / (2 * np.pi * np.sqrt(det))

def background_density(x, C, ref_pm, bandwidth):
    H = np.eye(2) * bandwidth ** 2
    out = np.empty(len(x))
    for i in range(len(x)):
        out[i] = gauss2(x[i] - ref_pm, np.broadcast_to(C[i] + H, (len(ref_pm), 2, 2))).mean()
    return np.maximum(out, 1e-12)

def mixture_ts_batch(x, C, b, sigma_int, n_em=50):
    """x (B,n,2), C (B,n,2,2), b (B,n). For each of B member sets: 2*max over (common motion mu,
    fraction f) of sum log(1 + f (signal/background - 1)), with one EM start per member."""
    Ct = C + np.eye(2) * sigma_int ** 2
    Ci = np.linalg.inv(Ct)
    mu = x.copy(); f = np.full(x.shape[:2], 0.5); alive = np.ones(f.shape, bool)       # (B, starts)
    def signal(m):
        return gauss2(x[:, None, :, :] - m[:, :, None, :], Ct[:, None, :, :, :])        # (B, starts, n)
    for _ in range(n_em):
        s = signal(mu)
        w = f[..., None] * s / (f[..., None] * s + (1 - f[..., None]) * b[:, None, :])
        alive &= w.sum(-1) >= 1e-9                                                       # dead starts freeze
        A = np.einsum("bsi,bijk->bsjk", w, Ci); v = np.einsum("bsi,bijk,bik->bsj", w, Ci, x)
        A = np.where(alive[..., None, None], A, np.eye(2))
        new_mu = np.linalg.solve(A, v[..., None])[..., 0]
        mu = np.where(alive[..., None], new_mu, mu)
        f = np.where(alive, np.clip(w.mean(-1), 1e-4, 1 - 1e-4), f)
    ts = 2 * np.log1p(f[..., None] * (signal(mu) / b[:, None, :] - 1)).sum(-1)
    return np.maximum(ts.max(1), 0.0)

def mixture_ts(x, C, b, sigma_int, n_em=50):
    return float(mixture_ts_batch(x[None], C[None], b[None], sigma_int, n_em)[0])

def matched_pool_indices(target, pool, rng, n_draws, mag_step=0.5, colour_step=0.2, min_cell=10):
    """for each target star, n_draws pool indices of similar G and g-r (cells widen until populated)"""
    pg = pool.phot_g_mean_mag.values; pc = (pool.g - pool.r).values
    out = np.empty((n_draws, len(target)), int)
    for j, (G, col) in enumerate(zip(target.phot_g_mean_mag.values, (target.g - target.r).values)):
        w = 1.0
        while True:
            idx = np.flatnonzero((np.abs(pg - G) <= w * mag_step) & (np.abs(pc - col) <= w * colour_step))
            if len(idx) >= min_cell or w > 16:
                break
            w *= 2
        if len(idx) < min_cell:
            return None
        out[:, j] = rng.choice(idx, n_draws)
    return out

def pm_evidence(members, pool, gcfg, seed):
    """E = -log10 p against matched control stars.
    The pool is split in two random halves: one models the background, the other supplies control draws,
    so a control star is never scored against a density that contains itself.
    The control draws destroy real spatial correlation of motions (streams); the full-chain null,
    not this p, sets the false-alarm rate."""
    def no(reason):
        return dict(available=False, reason=reason, E=None, n=int(len(members)))
    if len(members) < gcfg["min_members"]:
        return no("too_few_members")
    if len(pool) < gcfg["min_pool"]:
        return no("control_pool_too_small")
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(pool)); half = len(pool) // 2
    ref = pool.iloc[order[:half]].reset_index(drop=True); draw = pool.iloc[order[half:]].reset_index(drop=True)
    ref_pm = ref[["pmra", "pmdec"]].values
    pm = lambda t: t[["pmra", "pmdec"]].values
    def prep(t):
        C = covariances(t)
        return pm(t), C, background_density(pm(t), C, ref_pm, gcfg["kde_bandwidth"])
    x, C, b = prep(members)
    T = mixture_ts(x, C, b, gcfg["intrinsic_sigma"])
    idx = matched_pool_indices(members, draw, rng, gcfg["n_control"])
    if idx is None:
        return no("no_matched_controls")
    dx, dC, db = prep(draw)                       # background evaluated once per draw star
    chunk = max(1, 1_000_000 // len(members) ** 2)                # bounds memory
    n_ge = 0
    for k in range(0, len(idx), chunk):
        rows = idx[k:k + chunk]
        n_ge += int((mixture_ts_batch(dx[rows], dC[rows], db[rows], gcfg["intrinsic_sigma"]) >= T).sum())
    p = (1 + n_ge) / (1 + gcfg["n_control"])
    return dict(available=True, reason=None, E=float(-np.log10(p)), p=float(p), T=float(T), n=int(len(members)))

def select(cfg, cand, matched, iso_mask):
    """members: inside the aperture AND on the isochrone. pool: annulus AND on the same isochrone."""
    g = cfg["gaia"]
    radius = max(g["select_radius_min_arcmin"], g["select_radius_ext_factor"] * cand["ext"])
    sep = tiles.sep_arcmin(cand["ra"], cand["dec"], matched.ra.values, matched.dec.values)
    inner, outer = g["annulus_deg"]
    inside = np.flatnonzero(iso_mask & (sep <= radius))
    # cost cap: the nearest max_members by SKY position only (never by proper motion)
    inside = np.sort(inside[np.argsort(sep[inside], kind="stable")][:g["max_members"]])
    return (matched.iloc[inside].reset_index(drop=True),
            matched[iso_mask & (sep >= inner * 60) & (sep <= outer * 60)].reset_index(drop=True))
