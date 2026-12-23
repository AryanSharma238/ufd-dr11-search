"""Drop candidates near Abell/ACO clusters (15') or inside big PGC galaxies (within max(2', D25)), or on a catalogued Magellanic cluster/association (Bica+2020, within max(2', major axis)). usage: v2filter.py IN OUT"""
import sys, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
C = pd.read_csv(sys.argv[1]); cc = SkyCoord(C.ra.values * u.deg, C.dec.values * u.deg)
A = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/abell.psv", "vet/abell_s.psv")])
_, s, _ = cc.match_to_catalog_sky(SkyCoord(A._RAJ2000.values * u.deg, A._DEJ2000.values * u.deg)); C["abell_arcmin"] = s.arcmin.round(1)
P = pd.read_csv("vet/pgc_big.psv", sep="|"); P = P[P.logD25 > 1.1]; pc = SkyCoord(P._RAJ2000.values * u.deg, P._DEJ2000.values * u.deg)
i, s2, _ = cc.match_to_catalog_sky(pc); C["pgc"] = P.PGC.values[i]; C["pgc_arcmin"] = s2.arcmin.round(1); C["pgc_d25"] = (0.1 * 10 ** P.logD25.values[i]).round(1)
W = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/whl.psv", "vet/rm.psv")]).apply(pd.to_numeric, errors="coerce").dropna()
_, s3, _ = cc.match_to_catalog_sky(SkyCoord(W.RAJ2000.values * u.deg, W.DEJ2000.values * u.deg)); C["gcl_arcmin"] = s3.arcmin.round(1)
B = pd.read_csv("vet/bica2020.psv", sep="|"); bc = SkyCoord(B.ra.values * u.deg, B.dec.values * u.deg)
j, s4, _ = cc.match_to_catalog_sky(bc); C["bica"] = B.name.values[j]; C["bica_arcmin"] = s4.arcmin.round(1); bica_hit = s4.arcmin < np.maximum(2, B.amaj.values[j])
keep = (~bica_hit) & (C.gcl_arcmin > 4) & (C.abell_arcmin > 15) & (C.pgc_arcmin > np.maximum(2, C.pgc_d25))
C[keep].to_csv(sys.argv[2], index=False); print(len(C), "->", keep.sum()); print(C[keep][["name", "ra", "dec", "z", "scale", "ratio", "abell_arcmin", "pgc_arcmin"]].head(30).to_string())
