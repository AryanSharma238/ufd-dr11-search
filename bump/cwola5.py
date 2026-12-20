"""Bump hunt v5: CWoLa with a BDT ensemble (Finke et al. 2023), extended features, several working points.
Ensemble: 4 seeds x 3-fold cross-validation; every star scored only by models that never saw it.
Statistic: for working points q in {0.90, 0.95, 0.98}, count window stars above the ring's q-quantile of the
ensemble score; Poisson z versus (1-q)*n_window; take the max (calibrated empirically like every method)."""
import numpy as np
from scipy.stats import poisson, norm
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
def window_z5(X, win, side, seeds=(0, 1, 2, 3), qs=(0.90, 0.95, 0.98)):
    n1, n0 = len(win), len(side)
    if n1 < 10 or n0 < 100: return 0.0
    if n0 > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False); n0 = 4000
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]
    y = np.r_[np.ones(n1), np.zeros(n0)]; w = np.where(y == 1, n0 / n1, 1.0); p = np.zeros(len(y))
    for s in seeds:
        for tr, te in StratifiedKFold(3, shuffle=True, random_state=s).split(Xa, y):
            clf = HistGradientBoostingClassifier(max_iter=40, max_depth=3, learning_rate=0.1, l2_regularization=1.0, random_state=s)
            clf.fit(Xa[tr], y[tr], sample_weight=w[tr]); p[te] += clf.predict_proba(Xa[te])[:, 1]
    pw, pr = p[y == 1], p[y == 0]; best = 0.0
    for q in qs:
        k = int((pw > np.quantile(pr, q)).sum()); mu = (1 - q) * n1
        if k > mu: best = max(best, float(norm.isf(np.clip(poisson.sf(k - 1, mu), 1e-300, 1))))
    return best

def _cv_scores(Xa, y, seeds):
    w = np.where(y == 1, (y == 0).sum() / max((y == 1).sum(), 1), 1.0); p = np.zeros(len(y))
    for s in seeds:
        for tr, te in StratifiedKFold(3, shuffle=True, random_state=s).split(Xa, y):
            clf = HistGradientBoostingClassifier(max_iter=30, max_depth=3, learning_rate=0.1, l2_regularization=1.0, random_state=s)
            clf.fit(Xa[tr], y[tr], sample_weight=w[tr]); p[te] += clf.predict_proba(Xa[te])[:, 1]
    return p
def _z95(p, y):
    pw, pr = p[y == 1], p[y == 0]; k = int((pw > np.quantile(pr, 0.95)).sum()); mu = 0.05 * len(pw)
    return float(norm.isf(np.clip(poisson.sf(k - 1, mu), 1e-300, 1))) if k > mu else 0.0

import os as _os
MARGIN = float(_os.environ.get('CWOLA_MARGIN', '0.3'))   # v2 pipeline uses 0.0 (keeps stars down to the 10-sigma depth)
def window_z6(X, g, eg, win, side, margin=None):
    margin = MARGIN if margin is None else margin
    try: return _window_z6(X, g, eg, win, side, margin)
    except ValueError: return 0.0

def _window_z6(X, g, eg, win, side, margin=0.3):
    """v6 depth-matched: keep only stars brighter than the shallower of the window/ring 10-sigma depths minus 0.3 mag,
    so a depth difference between window and ring cannot masquerade as a population difference."""
    def depth(ix):
        e = eg[ix]; m = g[ix]; ok = (e > 0.08) & (e < 0.12)
        return np.median(m[ok]) if ok.sum() >= 5 else np.nan
    dw, dr = depth(win), depth(side)
    lim = np.nanmin([dw, dr]) - margin if np.isfinite([dw, dr]).any() else 99
    win = win[g[win] < lim]; side = side[g[side] < lim]
    n1, n0 = len(win), len(side)
    if n1 < 10 or n0 < 100: return 0.0
    if n0 > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False)
    if n1 > 2000:                                   # very rich window (e.g. a bright dwarf): subsample, keeps cost bounded
        win = np.random.default_rng(1).choice(win, 2000, replace=False); n1 = 2000
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]; y = np.r_[np.ones(len(win)), np.zeros(len(side))]
    return _z95(_cv_scores(Xa, y, (0,)), y)

def window_z7(X, win, side):
    """v7 ensemble only: same features and statistic as v4, classifier probabilities averaged over 4 seeds."""
    n1, n0 = len(win), len(side)
    if n1 < 10 or n0 < 100: return 0.0
    if n0 > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False)
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]; y = np.r_[np.ones(len(win)), np.zeros(len(side))]
    return _z95(_cv_scores(Xa, y, (0, 1, 2, 3)), y)

def _depth_cut(g, eg, win, side, margin=0.3):
    def depth(ix):
        e = eg[ix]; m = g[ix]; ok = (e > 0.08) & (e < 0.12)
        return np.median(m[ok]) if ok.sum() >= 5 else np.nan
    dw, dr = depth(win), depth(side)
    lim = np.nanmin([dw, dr]) - margin if np.isfinite([dw, dr]).any() else 99
    return win[g[win] < lim], side[g[side] < lim]

def window_z9(X, g, eg, win, side):
    """v9: depth-matched; returns (z_ranksum, z_tail) using every window star's out-of-fold rank among ring scores."""
    from scipy.stats import gamma
    win, side = _depth_cut(g, eg, win, side)
    if len(win) < 10 or len(side) < 100: return 0.0, 0.0
    if len(side) > 4000: side = np.random.default_rng(0).choice(side, 4000, replace=False)
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, [len(np.unique(Xa[np.isfinite(Xa[:, k]), k])) >= 2 for k in range(Xa.shape[1])]]; y = np.r_[np.ones(len(win)), np.zeros(len(side))]
    p = _cv_scores(Xa, y, (0,)); pr = np.sort(p[y == 0]); pw = p[y == 1]; n = len(pw)
    u = (np.searchsorted(pr, pw, side="left") + np.searchsorted(pr, pw, side="right")) / (2 * len(pr))
    zr = (u.mean() - 0.5) / np.sqrt(1 / (12 * n))
    T = -np.log(np.clip(1 - u, 1 / (2 * len(pr)), 1)).sum()
    zt = float(norm.isf(np.clip(gamma.sf(T, n), 1e-300, 1)))
    return float(max(zr, 0)), float(max(zt, 0))
