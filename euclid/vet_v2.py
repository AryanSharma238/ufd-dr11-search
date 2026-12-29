"""Euclid candidate vetting, one query per candidate; nothing is dropped, every metric is written.
usage: vet_v2.py CANDS OUT [SHARD NSHARDS]
star / blue / bright / faint excess, galaxy excess, peak, depth ratio (window/ring median VIS error, 23<VIS<24.5), big PGC galaxies.
flag = star-like excess (all or blue) >=3, galaxy excess below it, depth ratio < 1.15."""
import sys, numpy as np, pandas as pd, requests
from scipy.stats import poisson, norm
sys.path.insert(0, "surveys"); import euclid_dr1 as E
def z(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else -float(norm.isf(np.clip(poisson.cdf(n, mu), 1e-300, 1 - 1e-12)))
C = pd.read_csv(sys.argv[1]); out = sys.argv[2]
if len(sys.argv) > 4: C = C.iloc[int(sys.argv[3])::int(sys.argv[4])]
rows = []
for _, c in C.iterrows():
    rw = max(abs(float(c.scale)), 1.0); R1 = max(4 * rw, 8.0); cd = np.cos(np.radians(c.dec))
    res = dict(name=c["name"], ra=c.ra, dec=c.dec, z_scan=c.z, scale=c.scale)
    try:
        d = E._rows(f"CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {c.ra:.5f}, {c.dec:.5f}, {R1/60:.4f})) = 1 AND spurious_flag = 0 AND flux_vis_psf > 0.0912",
                    max(c.dec - R1 / 60 - 0.01, -90), min(c.dec + R1 / 60 + 0.01, 90.001)).apply(pd.to_numeric, errors="coerce")
        v = 23.9 - 2.5 * np.log10(d.fv); vy = v - (23.9 - 2.5 * np.log10(d.fy.where(d.fy > 0))); err = 1.0857 * d.ev / d.fv
        r = np.hypot((((d.ra - c.ra + 180) % 360) - 180) * cd, d.dec - c.dec) * 60
        star = (v < 25.3) & (d.mm < -2.85) & ((v < 24.5) | (d.mm < -2.95)) & (err < 0.2); gal = (v < 24.5) & (d.mm > -2.5)
        w = r < rw; ring = (r > 2 * rw) & (r < R1); A = rw ** 2 / (R1 ** 2 - (2 * rw) ** 2)
        for nm, m in (("star", star), ("blue", star & (vy < 0.5)), ("bright", star & (v < 23.5)), ("faint", star & (v >= 23.5)), ("gal", gal)):
            n, mu = int((m & w).sum()), (m & ring).sum() * A; res[f"n_{nm}"] = n; res[f"exp_{nm}"] = round(mu, 1); res[f"z_{nm}"] = round(z(n, mu), 2)
        inner = (star & (r < rw / 2)).sum() / (rw / 2) ** 2; outer = (star & (r >= rw / 2) & w).sum() / (rw ** 2 - (rw / 2) ** 2)
        res["peak"] = round(inner / max(outer, 1e-3), 2)
        m = (v > 23) & (v < 24.5); res["depth_ratio"] = round(float(np.median(err[m & w]) / np.median(err[m & ring])), 2)
    except Exception as e: res["error"] = str(e)[:100]
    try:
        t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": "VII/237/pgc", "-c": f"{c.ra} {c.dec}", "-c.rm": 25, "-out": "PGC,logD25,_r", "-out.max": 50}, timeout=60).text
        L = [l.split("\t") for l in t.splitlines() if l and not l.startswith("#") and l.strip()[:1].isdigit()]
        res["bigpgc"] = ";".join(f"PGC{a.strip()}:{10**float(b)/10:.1f}'@{float(cc):.0f}'" for a, b, cc in [x[:3] for x in L if len(x) >= 3 and x[1].strip()] if float(b) > 1.3)[:120]
    except Exception: res["bigpgc"] = "?"
    best = max(res.get("z_star", -9), res.get("z_blue", -9))
    res["flag"] = int(best >= 3 and res.get("z_gal", 99) < best and res.get("depth_ratio", 99) < 1.15)
    rows.append(res); print(res, flush=True); pd.DataFrame(rows).to_csv(out, index=False)
