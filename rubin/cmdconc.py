"""Template-free CMD-concentration statistic. A real stellar system adds stars in a compact region of (g-r, g) space (one distance,
one population, whatever its age/metallicity); depth patches add objects spread along the faint end; galaxy groups add red extended objects.
stat(window) = max over CMD boxes (0.3 mag colour x 1.0 mag g, half-overlapping, g 18-25.8, g-r -0.5..1.7) of Poisson z (window vs scaled background).
Null: the same statistic for off-windows of equal area placed in the background annulus, each against the rest of the annulus. z_cmd = (stat - mean_null)/sd_null."""
import numpy as np
from scipy.stats import poisson, norm
CB = [(c, c + 0.3, g, g + 1.0) for c in np.arange(-0.5, 1.45, 0.15) for g in np.arange(18.0, 25.3, 0.5)]
def _pz(n, m):
    if m <= 0: return 0.0
    if n > m: return float(norm.isf(max(poisson.sf(n - 1, m), 1e-300)))
    return 0.0
def boxstat(gw, cw, gb, cb, f):
    best = 0.0
    for c0, c1, g0, g1 in CB:
        n = int(((cw >= c0) & (cw < c1) & (gw >= g0) & (gw < g1)).sum()); m = ((cb >= c0) & (cb < c1) & (gb >= g0) & (gb < g1)).sum() * f
        best = max(best, _pz(n, m))
    return best
def zcmd(x, y, g, col, rw, r_in, r_out, nnull=8):
    R = np.hypot(x, y); W = R < rw; B = (R > r_in) & (R < r_out)
    f = rw ** 2 / (r_out ** 2 - r_in ** 2)
    s = boxstat(g[W], col[W], g[B], col[B], f)
    rc = 0.5 * (r_in + r_out); null = []
    for t in np.linspace(0, 2 * np.pi, nnull, endpoint=False):
        cx, cy = rc * np.cos(t), rc * np.sin(t); w = np.hypot(x - cx, y - cy) < rw; b = B & ~(np.hypot(x - cx, y - cy) < 2 * rw)
        fb = rw ** 2 / max(r_out ** 2 - r_in ** 2 - 4 * rw ** 2, rw ** 2)
        null.append(boxstat(g[w], col[w], g[b], col[b], fb))
    null = np.array(null); return s, float((s - null.mean()) / max(null.std(), 0.3)), float(null.mean())
