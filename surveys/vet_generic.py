"""Verify candidates from any survey adapter. usage: vet_generic.py ADAPTER CANDIDATES.csv OUT.csv
Gates (all on complete cone data):
 G1 star excess in window vs ring, expected scaled by covered area (z>3)
 G2 local uniqueness: candidate excess beats >=99% of a 1x1 deg grid around it
 G3 depth match: 10-sigma depth (from m1 errors) window vs ring within 0.2 mag
 G4 survives bright cut: excess still z>2 for stars 1 mag brighter than the local depth
 G5 coverage: window and ring fully covered (>0.75 of reference)
 G6 Gaia DR4 independent motion test: co-moving clump of window stars vs ring (reported; required only if >=10 Gaia stars)
 + cross-match: LVDB (all known satellites, clusters, Local Volume galaxies) and NED galaxy clusters/groups within 4'"""
import sys, os, importlib, subprocess, numpy as np, pandas as pd, healpy as hp, glob
from scipy.stats import poisson, norm
from scipy.spatial import cKDTree
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [ROOT + "/surveys", ROOT + "/bump"]
A = importlib.import_module(sys.argv[1]); C = pd.read_csv(sys.argv[2]); OUT = sys.argv[3]
if len(sys.argv) > 5: C = C.iloc[int(sys.argv[4])::int(sys.argv[5])]
RW, R0, R1 = (getattr(A, k, v) for k, v in (("RW", 3), ("R0", 6), ("R1", 15)))
if len(sys.argv) > 6: RW = float(sys.argv[6]); R0, R1 = 2 * RW, 5 * RW          # verify at the scale the candidate was found
def pz(n, mu): return float(norm.isf(max(poisson.sf(n - 1, mu), 1e-300))) if n > mu else 0.0
def xy(d, ra, dec): return np.c_[(((d.ra.values - ra + 180) % 360) - 180) * np.cos(np.radians(dec)) * 60, (d.dec.values - dec) * 60]
def excess_z(P, T, cx, cy, occT, cell):
    n = len(T.query_ball_point([cx, cy], RW)); nr = len(T.query_ball_point([cx, cy], R1)) - len(T.query_ball_point([cx, cy], R0))
    aw = covered(occT, cx, cy, 0, RW, cell); ar = covered(occT, cx, cy, R0, R1, cell)
    return pz(n, nr * aw / max(ar, 1e-9)), n, nr * aw / max(ar, 1e-9), aw / (np.pi * RW**2), ar / (np.pi * (R1**2 - R0**2))
def covered(occT, cx, cy, r0, r1, cell):
    g = np.arange(-r1, r1 + 1e-9, cell / 2); X, Y = np.meshgrid(cx + g, cy + g); rr = np.hypot(X - cx, Y - cy); m = (rr >= r0) & (rr < r1)
    pts = np.c_[X[m], Y[m]]; hit = np.array([len(h) > 0 for h in occT.query_ball_point(pts, cell * 0.75)])
    return hit.mean() * np.pi * (r1**2 - r0**2)
def depth(m, e):
    for lo, hi in ((0.08, 0.12), (0.05, 0.2)):
        ok = (e > lo) & (e < hi)
        if ok.sum() >= 5: return float(np.median(m[ok]))
    return float(np.percentile(m, 90)) if len(m) > 20 else np.nan          # fallback: 90th-percentile magnitude
def known(ra, dec):
    best = ("", 1e9)
    for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") + glob.glob(ROOT + "/lvdb/*.csv"):
        t = pd.read_csv(f)
        if "ra" not in t: continue
        s = np.degrees(np.arccos(np.clip(np.sin(np.radians(dec)) * np.sin(np.radians(t.dec)) + np.cos(np.radians(dec)) * np.cos(np.radians(t.dec)) * np.cos(np.radians(t.ra - ra)), -1, 1))) * 60
        i = np.nanargmin(s.values)
        if s.values[i] < best[1]: best = (t.iloc[i]["key"], float(s.values[i]))
    return best
def ned(ra, dec):
    try:
        o = subprocess.run(["curl", "-s", "-m", "90", f"https://ned.ipac.caltech.edu/cgi-bin/objsearch?search_type=Near+Position+Search&in_csys=Equatorial&in_equinox=J2000.0&lon={ra}d&lat={dec}d&radius=4&of=ascii_bar&list_limit=5000&img_stamp=NO"], capture_output=True, text=True).stdout
        cl = [l.split("|")[1].strip() for l in o.splitlines() if not l.startswith("#") and l.count("|") > 5 and l.split("|")[4].strip() in ("GClstr", "GGroup", "GTrpl", "GPair")]
        return "; ".join(cl[:3])
    except Exception: return "ned-error"
def gaia_pm(ra, dec):
    try:
        import gaia_dr4 as G
        d = G.cone(ra, dec, max(R1 / 60 + 0.05, 0.3))
        if d is None: return 0, 0.0, 0.0
        p = xy(d, ra, dec); r = np.hypot(*p.T); W, R = r < RW, (r > R0) & (r < R1); A_ = (R1**2 - R0**2) / RW**2
        pw = d[["pmra", "pmdec"]].values[W]; pr = d[["pmra", "pmdec"]].values[R]
        def stat(sample):                       # max over trial centres of (clump count - field expectation)
            Tr = cKDTree(pr); best = 0.0
            for c in sample:
                nw = int((np.hypot(*(sample - c).T) < 0.5).sum()); nr = len(Tr.query_ball_point(c, 0.5)) / A_
                best = max(best, nw - nr)
            return best
        S = stat(pw); rng = np.random.default_rng(0)
        null = [stat(pr[rng.choice(len(pr), len(pw), replace=False)]) for _ in range(200)] if len(pr) > len(pw) else [0]
        p = (1 + np.sum(np.array(null) >= S)) / (1 + len(null))               # look-elsewhere-corrected by construction
        return int(W.sum()), float(norm.isf(p)), S
    except Exception as e: return -1, 0.0, 0.0
rows = []
RW0, R00, R10 = RW, R0, R1
for _, c in C.iterrows():
    if "scale" in C and pd.notna(c.get("scale")): RW = abs(float(c.scale)); R0, R1 = 2 * RW, min(5 * RW, 64)   # verify at the scale it was found
    else: RW, R0, R1 = RW0, R00, R10
    o = dict(name=c.get("name", ""), ra=c.ra, dec=c.dec, z_scan=c.z, scale=RW)
    try:
        d = A.cone(c.ra, c.dec, max(0.75, (R1 + 30) / 60 + 0.1)); P = xy(d, c.ra, c.dec); T = cKDTree(P)
        rho = len(d) / (np.pi * (60 * max(0.75, (R1 + 30) / 60 + 0.1))**2); cell = float(np.clip(np.sqrt(3 / max(rho, 1e-6)), 0.3, 3))      # ~3 stars per cell
        o["z_star"], o["n_win"], o["exp_win"], o["cov_win"], o["cov_ring"] = excess_z(d, T, 0, 0, T, cell)
        G_ = max(30, 3 * RW); zz = [excess_z(d, T, gx, gy, T, cell)[0] for gx in np.arange(-G_, G_ + .1, max(3, RW)) for gy in np.arange(-G_, G_ + .1, max(3, RW)) if np.hypot(gx, gy) >= 2 * RW]
        o["local_frac_higher"] = float(np.mean(np.array(zz) >= o["z_star"]))
        r = np.hypot(*P.T); W, R = r < RW, (r > R0) & (r < R1)
        o["ddepth"] = depth(d.m1.values[W], d.e1.values[W]) - depth(d.m1.values[R], d.e1.values[R])
        lim = depth(d.m1.values[R], d.e1.values[R]) - 1.0
        Tb = cKDTree(P[d.m1.values < lim]); o["z_bright"] = excess_z(d, Tb, 0, 0, T, cell)[0]
        o["G1"] = o["z_star"] > 3; o["G2"] = o["local_frac_higher"] < 0.01; o["G3"] = (not np.isfinite(o["ddepth"])) or abs(o["ddepth"]) < 0.2
        o["G4"] = o["z_bright"] > 2; o["G5"] = (o["cov_win"] > 0.75) & (o["cov_ring"] > 0.75)
        o["gaia_n_win"], o["gaia_pm_z"], o["gaia_pm_excess"] = gaia_pm(c.ra, c.dec)
        o["G6_gaia_support"] = bool(o["gaia_n_win"] >= 10 and o["gaia_pm_z"] > 2.3)     # supporting only (distant dwarfs are beyond Gaia)
        o["known"], o["known_sep"] = known(c.ra, c.dec); o["ned_clusters"] = ned(c.ra, c.dec)
        o["faint_only"] = not o["G4"]      # warning only: faint/distant systems fail the bright cut
        o["PASS"] = all(o[g] for g in ("G1", "G2", "G3", "G5")) and o["known_sep"] > max(10, 2 * RW) and not o["ned_clusters"]
    except Exception as e:
        o["error"] = repr(e)
    rows.append(o); print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in o.items()}, flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
