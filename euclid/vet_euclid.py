"""Euclid-native vetting of CWoLa candidates: (1) point-source excess and profile in VIS<25.3 stellar locus,
(2) extended-source (galaxy) excess in the same window (galaxy clusters / GC systems), (3) big PGC galaxies within 25'."""
import sys, io, requests, numpy as np, pandas as pd
from scipy.stats import poisson, norm
sys.path.insert(0, "surveys"); import euclid_dr1 as E
def z(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else -float(norm.isf(np.clip(poisson.cdf(n, mu), 1e-300, 1)))
C = pd.read_csv(sys.argv[1]); out = sys.argv[2]; rows = []
for _, c in C.iterrows():
    rw = max(float(c.scale), 2.0); R1 = 4 * rw; cd = np.cos(np.radians(c.dec))
    try:
        d = E._q(f"""SELECT right_ascension AS ra, declination AS dec, flux_vis_psf AS fv, mumax_minus_mag AS mm FROM dr1.mer_catalogue_wide_survey
          WHERE CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {c.ra:.5f}, {c.dec:.5f}, {R1/60:.4f})) = 1 AND spurious_flag = 0 AND flux_vis_psf > 0.0912""")
    except Exception as e: print("fail", c.ra, c.dec, e); continue
    v = 23.9 - 2.5 * np.log10(d.fv); r = np.hypot((d.ra - c.ra) * cd, d.dec - c.dec) * 60
    star = (v < 25.3) & ((d.mm < -2.85) & ((v < 24.5) | (d.mm < -2.95))); gal = (v < 24.5) & (d.mm > -2.5)
    A = rw ** 2 / (R1 ** 2 - (2 * rw) ** 2); w = r < rw; ring = (r > 2 * rw) & (r < R1)
    res = dict(ra=c.ra, dec=c.dec, z_scan=c.z, scale=c.scale)
    for nm, m in (("star", star), ("gal", gal), ("star_bright", star & (v < 23.5)), ("star_faint", star & (v > 23.5))):
        n, mu = int((m & w).sum()), (m & ring).sum() * A; res[f"n_{nm}"] = n; res[f"exp_{nm}"] = round(mu, 1); res[f"z_{nm}"] = round(z(n, mu), 2)
    inner = (star & (r < rw / 2)).sum() / (np.pi * (rw / 2) ** 2); outer = (star & (r > rw / 2) & w).sum() / (np.pi * (rw ** 2 - (rw / 2) ** 2))
    res["peak"] = round(inner / max(outer, 1e-3), 2)
    try:
        t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": "VII/237/pgc", "-c": f"{c.ra} {c.dec}", "-c.rm": 25, "-out": "PGC,logD25,_r", "-out.max": 50}, timeout=60).text
        L = [l.split("\t") for l in t.splitlines() if l and not l.startswith("#") and l[0].isdigit()]
        big = [(x[0], float(x[1]), float(x[2])) for x in L if len(x) >= 3 and x[1].strip() and float(x[1]) > 1.3]   # D25 > 2'
        res["bigpgc"] = ";".join(f"PGC{a}:{10**b/10:.1f}'@{cc:.0f}'" for a, b, cc in big[:3])
    except Exception: res["bigpgc"] = "?"
    rows.append(res); print(res, flush=True); pd.DataFrame(rows).to_csv(out, index=False)
