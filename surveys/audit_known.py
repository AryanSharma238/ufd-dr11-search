"""Which pipeline rule rejects real satellites? Known 45 (tuning set) vs newly published (held out). -> dr11v2/audit_known.csv"""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord; import astropy.units as u
exec(open("surveys/ledger.py").read().split("rows, near")[0].split('import astropy.units as u')[1])
new = {'Virgo IV':(221.558,-5.399),'PsA I':(329.513,-32.717),'Legacy 1':(160.625,-42.43),'Indus C':(309.836,-52.220),'SCOUT 1':(45.394,-71.404),'SCOUT 2':(309.809,-38.836),'SCOUT 3':(356.636,27.960),'SCOUT 4':(109.479,-64.623),'SCOUT 5':(222.540,-30.188),'Aquarius E':(345.432,-20.263),'Cha IV':(181.625,-80.99),'Draco III':(280.375,75.67)}
K = pd.read_csv("bench/known45.csv"); K.columns = [c.lower() for c in K.columns]; key = [c for c in ("key", "name") if c in K.columns][0]
if "ra" not in K:
    L = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/dwarf_*.csv")]).drop_duplicates("key").set_index("key"); K["ra"] = K[key].map(L.ra); K["dec"] = K[key].map(L.dec)
T = [(r[key], r["ra"], r["dec"], "tuning") for _, r in K.iterrows()] + [(n, a, b, "heldout") for n, (a, b) in new.items()]
files = [f for d in ("out_south", "out_southA", "out_north") for f in glob.glob(f"dr11v2/{d}/*.csv") if f.split("/")[-1][:-4].isdigit()]
pos = SkyCoord([t[1] for t in T]*u.deg, [t[2] for t in T]*u.deg); hit = [[] for _ in T]
for f in files:
    d = pd.read_csv(f)
    if not len(d): continue
    X = xyz(d.ra, d.dec); tr = cKDTree(X)
    for i, l in enumerate(tr.query_ball_point(xyz([t[1] for t in T], [t[2] for t in T]), chord(3))):
        if l: hit[i].append(d.iloc[l])
rows = []
for (n, ra, de, grp), h in zip(T, hit):
    o = dict(name=n, ra=ra, dec=de, set=grp)
    if h:
        d = pd.concat(h); d["ratio"] = d.z/d.scale.map(TH); b = d.loc[d.ratio.idxmax()]
        o.update(z=b.z, scale=b.scale, ratio=b.ratio, n_window=b.n_window, tile=b.tile, coverage_ok=bool(b.cov_win > 0.75 and b.cov_ring > 0.75), wra=b.ra, wdec=b.dec)
        c = SkyCoord(b.ra*u.deg, b.dec*u.deg)
        o["plane_cut"] = bool(abs(c.galactic.b.deg) <= 20); o["magellanic_cut"] = bool(c.separation(SkyCoord(80.9*u.deg,-69.75*u.deg)).deg <= 12 or c.separation(SkyCoord(13.2*u.deg,-72.8*u.deg)).deg <= 6)
    rows.append(o)
R = pd.DataFrame(rows); m = R.z.notna(); q = R[m].rename(columns={"ra": "r0", "dec": "d0"}).rename(columns={"wra": "ra", "wdec": "dec"})
A = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/abell.psv", "vet/abell_s.psv")]); _, s = sep(q, A._RAJ2000, A._DEJ2000); R.loc[m, "abell_cut"] = s <= 15
W = pd.concat([pd.read_csv(f, sep="|") for f in ("vet/whl.psv", "vet/rm.psv")]).apply(pd.to_numeric, errors="coerce").dropna(); _, s = sep(q, W.RAJ2000, W.DEJ2000); R.loc[m, "cluster_cut"] = s <= 4
G = pd.read_csv("vet/pgc_big.psv", sep="|"); G = G[G.logD25 > 1.1]; i, s = sep(q, G._RAJ2000, G._DEJ2000); R.loc[m, "galaxy_cut"] = s <= np.maximum(2, 0.1*10**G.logD25.values[i])
R.to_csv("dr11v2/audit_known.csv", index=False)
for g, x in R.groupby("set"):
    y = x[x.z.notna()]; print(g, "total", len(x), "scanned", len(y), "over scan cutoff", int((y.ratio > 1).sum()))
    z = y[y.ratio > 1]
    for k in ("coverage_ok", "plane_cut", "magellanic_cut", "abell_cut", "cluster_cut", "galaxy_cut"):
        bad = z[k] != True if k == "coverage_ok" else z[k] == True
        print("   removed by", k, int(bad.sum()), list(z.name[bad])[:12])
v = R[R.z.notna()]; v[["name","ra","dec","z","scale","ratio","n_window","tile"]].assign(name=[f"k{i}_{n}".replace(" ","") for i,n in enumerate(v.name)]).to_csv("dr11v2/cands_bench.csv", index=False)
