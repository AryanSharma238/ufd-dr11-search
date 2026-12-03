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
    Xa = np.r_[X[win], X[side]]; Xa = Xa[:, np.isfinite(Xa).any(0)]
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
