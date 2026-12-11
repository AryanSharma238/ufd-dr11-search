"""Re-score every Rubin vet output with the corrected dwarf criterion (Aqr II has galaxy excess +7.8/+8.4 from unresolved members):
blue-dominated (z_blue>4, z_blue>=z_red+3), mid-magnitude excess z_mid>3, total excess z_all>3, peaked profile, z_gal < z_blue; drop known objects."""
import glob, ast, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
P = lambda s: ast.literal_eval(str(s).replace("np.float64", ""))
fs = sorted(glob.glob("rubin/vet_out_b*.csv")) + ["rubin/vetlow_scored.csv"]
D = pd.concat([pd.read_csv(f).assign(src=f.split("/")[-1]) for f in fs], ignore_index=True).drop_duplicates(["name"])
for c in ["all", "gal", "star_blue_0.0_0.6", "star_red_0.6_1.6", "prof", "star_g22-23.5", "star_g23.5-24.5"]:
    D[c] = D[c].apply(lambda v: P(v) if isinstance(v, str) else v)
D["z_blue"] = D["star_blue_0.0_0.6"].str[2]; D["z_red"] = D["star_red_0.6_1.6"].str[2]; D["z_gal"] = D.gal.str[2]; D["z_all"] = D["all"].str[2]
D["peak"] = D.prof.str[0] / D.bg
n = D["star_g22-23.5"].str[0] + D["star_g23.5-24.5"].str[0]; m = D["star_g22-23.5"].str[1] + D["star_g23.5-24.5"].str[1]; D["z_mid"] = (n - m) / m.clip(lower=1) ** 0.5
D["pass"] = (D.z_blue > 4) & (D.z_blue >= D.z_red + 3) & (D.z_mid > 3) & (D.z_all > 3) & (D.peak > 1.2) & (D.z_gal < D.z_blue)
K = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "ra" in pd.read_csv(f, nrows=1).columns]).dropna(subset=["ra", "dec"])
s = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg); _, sep, _ = s.match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
D["known_sep"] = sep.arcmin; D["known"] = D.known_sep < np.maximum(10, 2 * D.rw)
print("rubin candidates rescored:", len(D), "| pass:", int(D["pass"].sum()), "| pass & known:", int((D["pass"] & D.known).sum()), "| pass & UNKNOWN:", int((D["pass"] & ~D.known).sum()))
print(D[D["pass"]].sort_values("z_blue", ascending=False)[["name", "ra", "dec", "rw", "z_blue", "z_red", "z_gal", "z_all", "z_mid", "peak", "known", "known_sep", "src"]].round(2).to_string())
D[D["pass"] & ~D.known][["name", "ra", "dec", "rw", "z_blue", "z_red", "z_gal", "z_all", "z_mid", "peak", "src"]].to_csv("rubin/rescore_unknown_pass.csv", index=False)
