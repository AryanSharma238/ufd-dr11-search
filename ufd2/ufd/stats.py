"""Interval estimates used by the gates. UNTESTED."""
import numpy as np
from scipy.stats import chi2

def wilson(k, n, z=1.959964):
    if n <= 0:
        raise ValueError("n must be positive")
    p = k / n; den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den; half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return float(mid - half), float(mid + half)

def poisson_upper(k, cl=0.95):
    """one-sided upper limit on a Poisson mean"""
    return float(0.5 * chi2.ppf(cl, 2 * (k + 1)))

def block_bootstrap_upper(events, areas, n_boot, seed, cl=0.95):
    """upper quantile of the event rate per unit area, resampling whole blocks"""
    events = np.asarray(events, float); areas = np.asarray(areas, float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(events), (n_boot, len(events)))
    return float(np.quantile(events[idx].sum(1) / areas[idx].sum(1), cl))

def expected_false_upper(block_events, block_areas, search_area, n_boot=20000, seed=1):
    """larger of the Poisson and block-bootstrap upper limits, scaled to the searched area"""
    area = float(np.sum(block_areas)); k = int(np.sum(block_events))
    poisson = poisson_upper(k) / area
    boot = block_bootstrap_upper(block_events, block_areas, n_boot, seed)
    return dict(k=k, area=area, expected=k / area * search_area,
                upper95=max(poisson, boot) * search_area, poisson_upper95=poisson * search_area,
                bootstrap_upper95=boot * search_area)

def paired_gain(base, new, cluster, n_boot, seed):
    """difference in recovered fraction, with a bootstrap over clusters (host blocks)"""
    base = np.asarray(base, float); new = np.asarray(new, float); cluster = np.asarray(cluster)
    if not (len(base) == len(new) == len(cluster)):
        raise ValueError("paired arrays differ in length")
    ids = np.unique(cluster)
    sums = np.array([(new[cluster == c] - base[cluster == c]).sum() for c in ids])
    ns = np.array([(cluster == c).sum() for c in ids], float)
    rng = np.random.default_rng(seed); idx = rng.integers(0, len(ids), (n_boot, len(ids)))
    boot = sums[idx].sum(1) / ns[idx].sum(1)
    return dict(gain=float(sums.sum() / ns.sum()), low=float(np.quantile(boot, 0.025)),
                high=float(np.quantile(boot, 0.975)), n_clusters=int(len(ids)),
                only_new=int(((new == 1) & (base == 0)).sum()), only_base=int(((new == 0) & (base == 1)).sum()))
