"""Every saved scan window above threshold, with the first filter that removed it. usage: ledger.py  -> dr11v2/ledger.csv.gz"""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord; import astropy.units as u
TH = {1.5: 5.2, 3: 5.21, 6: 5.18, 12: 7.26, -1.5: 5.45, -3: 5.45}
def xyz(ra, dec):
    r, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)]
def chord(am): return 2*np.sin(np.radians(am/60)/2)
def sep(df, ra, dec):   # nearest catalogue object, index and arcmin
    dist, i = cKDTree(xyz(ra, dec)).query(xyz(df.ra, df.dec)); return i, np.degrees(2*np.arcsin(dist/2))*60
rows, near = [], {}
for side, dirs in (("south", ["out_south", "out_southA"]), ("north", ["out_north"])):
    P = []
    for d in dirs:
        for f in glob.glob(f"dr11v2/{d}/*.csv"):
            if not f.split("/")[-1][:-4].isdigit(): continue
            t = pd.read_csv(f)
            if len(t):
                t = t[t.z > 0.9*t.scale.map(TH)]
                if len(t): P.append(t)
    D = pd.concat(P, ignore_index=True).drop_duplicates(["ra", "dec", "scale"])
    D["side"] = side; D["ratio"] = D.z/D.scale.map(TH); near[side] = int((D.ratio <= 1).sum()); rows.append(D[D.ratio > 1])
D = pd.concat(rows, ignore_index=True); D["fate"] = ""
def cut(mask, why): D.loc[mask & (D.fate == ""), "fate"] = why
c = SkyCoord(D.ra.values*u.deg, D.dec.values*u.deg)
cut(~((D.cov_win.fillna(1) > 0.75) & (D.cov_ring.fillna(1) > 0.75)), "incomplete coverage")
cut(np.abs(c.galactic.b.deg) <= 20, "within 20 deg of Milky Way plane")
cut((c.separation(SkyCoord(80.9*u.deg, -69.75*u.deg)).deg <= 12) | (c.separation(SkyCoord(13.2*u.deg, -72.8*u.deg)).deg <= 6), "Magellanic Cloud zone")
K = pd.concat([pd.read_csv(f)[["key", "ra", "dec"]] for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "ra" in pd.read_csv(f, nrows=1)]).dropna()
_, s = sep(D, K.ra, K.dec); cut(s <= 10, "within 10 arcmin of known object")
# greedy 15' de-duplication among survivors, strongest first
idx = D.index[D.fate == ""]; idx = D.loc[idx].sort_values("ratio", ascending=False).index.values
for side in ("south", "north"):
    ii = idx[D.side.values[idx] == side]; X = xyz(D.ra.values[ii], D.dec.values[ii]); T = cKDTree(X); gone = np.zeros(len(ii), bool); dup = []
    for k in range(len(ii)):
        if gone[k]: continue
        for j in T.query_ball_point(X[k], chord(15)):
            if j != k and not gone[j] and j > k: gone[j] = True; dup.append(ii[j])
    D.loc[dup, "fate"] = "merged into a stronger window within 15 arcmin"
A = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/abell.psv", "vet/abell_s.psv")]); _, s = sep(D, A._RAJ2000, A._DEJ2000); cut(s <= 15, "within 15 arcmin of galaxy cluster (Abell)")
W = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/whl.psv", "vet/rm.psv")]).apply(pd.to_numeric, errors="coerce").dropna(); _, s = sep(D, W.RAJ2000, W.DEJ2000); cut(s <= 4, "within 4 arcmin of galaxy cluster (WHL/redMaPPer)")
G = pd.read_csv("vet/pgc_big.psv", sep="|"); G = G[G.logD25 > 1.1]; i, s = sep(D, G._RAJ2000, G._DEJ2000); cut(s <= np.maximum(2, 0.1*10**G.logD25.values[i]), "on a large galaxy")
B = pd.read_csv("vet/bica2020.psv", sep="|"); i, s = sep(D, B.ra, B.dec); cut(s < np.maximum(2, B.amaj.values[i]), "on a Magellanic cluster")
cut(D.fate == "", "kept as candidate")
D.to_csv("dr11v2/ledger.csv.gz", index=False)
print("just under cutoff (90-100%):", near); print(D.groupby(["side", "fate"]).size().to_string())
