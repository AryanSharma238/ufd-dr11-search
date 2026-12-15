"""Comparison set: off-template fakes (3 Gyr, Z=0.002) + isochrone template table for the matched-filter baseline."""
import os, numpy as np, pandas as pd
os.environ.setdefault("UGALIDIR", "/home/claude/untrusted/parsec_data")
from ugali.isochrone import factory
def mk(age, Z):
    a = factory(name="Bressan2012", survey="des", age=age, metallicity=Z, distance_modulus=20, band_1="g", band_2="r")
    b = factory(name="Bressan2012", survey="des", age=age, metallicity=Z, distance_modulus=20, band_1="g", band_2="i")
    return a, b
# template the isochrone search assumes (old, metal-poor) — same as standard searches
a, _ = mk(12, 0.0001); m = np.linspace(a.mass_init.min(), a.mass_init.max(), 3000)
g = np.interp(m, a.mass_init, a.mag_1); r = np.interp(m, a.mass_init, a.mag_2)
pd.DataFrame(dict(G=g, GR=g - r)).to_csv("rubin/inj/iso_template.csv", index=False)
# off-template population
a, b = mk(3, 0.002); lo, hi = a.mass_init.min(), a.mass_init.max()
ab = lambda mm: (np.interp(mm, a.mass_init, a.mag_1), np.interp(mm, a.mass_init, a.mag_2), np.interp(mm, b.mass_init, b.mag_2))
np.random.seed(0); m0 = a.imf.sample(200000, lo, hi); g0, r0, _ = ab(m0); MV0 = -2.5 * np.log10(np.sum(10 ** (-0.4 * (g0 - 0.59 * (g0 - r0) - 0.01))))
F = pd.read_csv("rubin/inj/fields.csv"); rows, stars = [], []; k = 1000
for M in [-2.0, -3.0, -4.0]:
    n = int(round(200000 * 10 ** (-0.4 * (M - MV0))))
    for D in [50, 100, 200]:
        dm = 5 * np.log10(D * 1e3) - 5
        for rep in range(4):
            rng = np.random.default_rng(k); np.random.seed(k)
            mm = a.imf.sample(n, lo, hi); gg, rr, ii = (x + dm for x in ab(mm)); keep = gg < 27; gg, rr, ii = gg[keep], rr[keep], ii[keep]
            ext = np.degrees(40 / (D * 1e3)); u = rng.random(len(gg)) * .999; R = ext * np.sqrt(u / (1 - u)); th = rng.random(len(gg)) * 2 * np.pi
            stars.append(pd.DataFrame(dict(fid=k, dx=R * np.cos(th), dy=R * np.sin(th), g=gg, r=rr, i=ii)))
            rows.append(dict(fid=k, MV=M, dist=D, rh=40, rep=rep, pop="off", rh_arcmin=round(ext * 60, 3), n_g258=int((gg < 25.8).sum()))); k += 1
pd.DataFrame(rows).to_csv("rubin/inj/off_meta.csv", index=False); pd.concat(stars).round(5).to_csv("rubin/inj/off_stars.csv.gz", index=False)
# fields for off fakes: reuse fields of the matching on-template fakes (same MV,dist,rh=40,rep) so the comparison is paired
on = pd.read_csv("rubin/inj/fakes_meta.csv").merge(F, on="fid"); off = pd.DataFrame(rows)
pf = off.merge(on[["MV", "dist", "rh", "rep", "ra", "dec"]], on=["MV", "dist", "rh", "rep"])[["fid", "ra", "dec"]]
pf.to_csv("rubin/inj/off_fields.csv", index=False); print(len(pf), "off fakes; MV0", round(MV0, 2))
