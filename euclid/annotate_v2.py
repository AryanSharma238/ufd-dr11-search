"""Label (never drop) vetted candidates that sit by a large PGC galaxy or in a crowded flag region. usage: annotate_v2.py VET.csv OUT.csv"""
import sys, io, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
g = pd.read_csv(io.StringIO("".join(l for l in open("euclid/pgc_large.tsv") if not l.startswith("#") and l.strip())), sep="\t", skiprows=[1, 2]).apply(pd.to_numeric, errors="coerce").dropna()
D = pd.read_csv(sys.argv[1]); G = SkyCoord(g._RAJ2000.values*u.deg, g._DEJ2000.values*u.deg); r25 = 10 ** g.logD25.values / 20
c = SkyCoord(D.ra.values*u.deg, D.dec.values*u.deg); gal = []
for p in c:
    s = p.separation(G).arcmin; x = s / np.maximum(3 * r25, 10); i = int(np.argmin(x))
    gal.append(f"PGC{int(g.PGC.iloc[i])} (D25 {2*r25[i]:.0f}') at {s[i]:.0f}'" if x[i] < 1 else "")
D["near_galaxy"] = gal
F = c[D.flag.values == 1]
D["flag_neighbours_1deg"] = [int((p.separation(F).deg < 1).sum()) - int(f) for p, f in zip(c, D.flag)]
D["b"] = c.galactic.b.deg.round(1); D.to_csv(sys.argv[2], index=False)
F = D[D.flag == 1].copy(); F["best"] = F[["z_star", "z_blue"]].max(axis=1)
iso = F[(F.near_galaxy == "") & (F.flag_neighbours_1deg <= 1)]
print("flag", len(F), "| by a large galaxy", int((F.near_galaxy != "").sum()), "| in crowded regions", int(((F.near_galaxy == "") & (F.flag_neighbours_1deg > 1)).sum()), "| isolated", len(iso), "| isolated, peaked, >=4", int(((iso.peak >= 1.3) & (iso.best >= 4)).sum()))
print(iso[(iso.peak >= 1.3) & (iso.best >= 3.5)].sort_values("best", ascending=False)[["name", "ra", "dec", "scale", "z_star", "z_blue", "z_bright", "z_gal", "peak", "depth_ratio", "b"]].to_string(index=False))
