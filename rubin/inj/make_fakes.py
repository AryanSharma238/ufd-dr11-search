"""Make synthetic old metal-poor dwarfs (Bressan2012, 12 Gyr, Z=0.0001) for Rubin injection-recovery.
The model is used ONLY to create injections; the search stays template-free.
Grid: M_V x distance x r_h (Plummer), NREP sky fields each. Output: star offsets (deg) + apparent g,r,i (dereddened, noiseless)."""
import os, numpy as np, pandas as pd
os.environ.setdefault("UGALIDIR", "/home/claude/untrusted/parsec_data")
from ugali.isochrone import factory
MV = [-1.0, -2.0, -3.0, -4.0, -5.0]; DIST = [25, 50, 100, 200, 400]; RH = [15, 40, 100]; NREP = 4
a = factory(name="Bressan2012", survey="des", age=12, metallicity=0.0001, distance_modulus=20, band_1="g", band_2="r")
b = factory(name="Bressan2012", survey="des", age=12, metallicity=0.0001, distance_modulus=20, band_1="g", band_2="i")
lo, hi = np.min(a.mass_init), np.max(a.mass_init)
def absmags(m):  # absolute mags (ugali mag_1/mag_2 exclude DM)
    return np.interp(m, a.mass_init, a.mag_1), np.interp(m, a.mass_init, a.mag_2), np.interp(m, b.mass_init, b.mag_2)
np.random.seed(0); m0 = a.imf.sample(200000, lo, hi); g0, r0, _ = absmags(m0)
V0 = g0 - 0.59 * (g0 - r0) - 0.01; MV0 = -2.5 * np.log10(np.sum(10 ** (-0.4 * V0)))   # M_V of 200k stars
rows, stars, k = [], [], 0
for M in MV:
    n = int(round(200000 * 10 ** (-0.4 * (M - MV0))))
    for D in DIST:
        dm = 5 * np.log10(D * 1e3) - 5
        for rh in RH:
            for rep in range(NREP):
                rng = np.random.default_rng(1000 + k); np.random.seed(1000 + k)
                m = a.imf.sample(n, lo, hi); g, r, i = (x + dm for x in absmags(m))
                keep = g < 27.0; g, r, i = g[keep], r[keep], i[keep]
                ext = np.degrees(rh / (D * 1e3)); u = rng.random(len(g)) * .999; R = ext * np.sqrt(u / (1 - u)); th = rng.random(len(g)) * 2 * np.pi
                stars.append(pd.DataFrame(dict(fid=k, dx=R * np.cos(th), dy=R * np.sin(th), g=g, r=r, i=i)))
                rows.append(dict(fid=k, MV=M, dist=D, rh=rh, rep=rep, rh_arcmin=round(ext * 60, 3), n_g258=int((g < 25.8).sum()))); k += 1
pd.DataFrame(rows).to_csv("rubin/inj/fakes_meta.csv", index=False)
pd.concat(stars).round(5).to_csv("rubin/inj/fakes_stars.csv.gz", index=False)
print("MV0 of 200k", round(MV0, 2)); print(pd.DataFrame(rows).groupby(["MV", "dist"]).n_g258.mean().unstack().round(0))
