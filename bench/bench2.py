"""Benchmark: star counts vs isochrone search vs CWoLa bump hunt, on identical patches.

Part A (real):     every known dwarf in a cached DR11 tile + random control patches = 100 patches.
Part B (injected): 21 simulated dwarfs (7 off-template, 7 normal, 7 extreme) + 79 control patches = 100.
Fairness: each method's threshold = 95th percentile of its score on a SEPARATE set of calibration
control patches (equal 5% false-alarm rate). Test sets are scored once. Same window (3') and ring (6-15')
for every method. Bright-star zones (MASKBITS 1, 11) removed for every method.
"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import poisson, norm
from sklearn.neighbors import BallTree, NearestNeighbors
os.environ["UGALIDIR"] = "/home/claude/untrusted/parsec_data"
sys.path.insert(0, "/home/claude/ufd-dr11-search/bump")
from cwola import window_z
RW, R0, R1 = 3/60, 6/60, 15/60
rng = np.random.default_rng(2027)
OUT = "/home/claude/ufd-dr11-search/bench/v2"; os.makedirs(OUT, exist_ok=True)
CACHE = "/home/claude/run2/dr11/cache/LS_DR11"

def load(f):
    z = np.load(f); mb = z["maskbits"].astype(int) if "maskbits" in z.files else np.full(len(z["g"]), -1)
    m = (z["g"] < 24.5) & (z["r"] < 24.5) & (mb >= 0) & ((mb & (2 | 2048)) == 0)
    d = pd.DataFrame({k: z[k][m] for k in ("ra", "dec", "g", "r", "i", "eg", "er", "ei") if k in z.files})
    for k in ("eg", "er", "ei"):
        if k not in d: d[k] = 0.05
    d.loc[~((d.i > 10) & (d.i < 30)), "i"] = np.nan
    return d

# ---------- isochrone template (old, metal-poor: what standard searches assume) ----------
from ugali.isochrone import factory
def iso_curve(age, Z):
    a = factory(name="Bressan2012", survey="des", age=age, metallicity=Z, distance_modulus=20, band_1="g", band_2="r")
    m = np.linspace(a.mass_init.min(), a.mass_init.max(), 3000)
    g = np.interp(m, a.mass_init, a.mag_1); r = np.interp(m, a.mass_init, a.mag_2)   # absolute mags (ugali mag_1 excludes DM)
    return g, g - r
TG, TC = iso_curve(12.0, 0.0001)
DMS = np.arange(16.0, 23.01, 0.5)

def poisz(n, mu):
    return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu and n > 0 else 0.0

SCALES = [2/60, 4/60, 8/60]          # patch radii; ring = 2r..4r (same for every method)
def scores(d, ra0, dec0):
    T = BallTree(np.radians(np.c_[d.dec, d.ra]), metric="haversine"); c = np.radians([[dec0, ra0]])
    gr = (d.g - d.r).values; g = d.g.values; err = np.hypot(d.eg.values, d.er.values)
    okd = {}
    for dm in DMS:
        nn = NearestNeighbors(n_neighbors=1).fit(np.c_[TG + dm, TC * 5])
        dist, _ = nn.kneighbors(np.c_[g, gr * 5]); okd[dm] = dist[:, 0] < 5 * np.maximum(0.1, err)
    X = np.c_[d.g, d.g - d.r, d.r - d.i]; sc = [0.0, 0.0, 0.0]
    for rw in SCALES:
        win = T.query_radius(c, np.radians(rw))[0]
        ring = np.setdiff1d(T.query_radius(c, np.radians(4 * rw))[0], T.query_radius(c, np.radians(2 * rw))[0])
        area = 12.0                       # (4r)^2-(2r)^2 over r^2
        sc[0] = max(sc[0], poisz(len(win), len(ring) / area))
        sc[1] = max(sc[1], max(poisz(okd[dm][win].sum(), okd[dm][ring].sum() / area) for dm in DMS))
        sc[2] = max(sc[2], window_z(X, win, ring)[0])
    return tuple(sc)

# ---------- patch positions ----------
K = pd.read_csv("/home/claude/ufd-dr11-search/bump/known_tiles.csv")
kn = pd.read_csv("/home/claude/ufd-dr11-search/run2/known_objects.csv", encoding="utf-8-sig"); kn = kn.rename(columns={kn.columns[0]: "Name"})
KT = BallTree(np.radians(np.c_[kn.dec, kn.ra]), metric="haversine")
files = sorted(f for f in os.listdir(CACHE) if f.endswith(".npz"))
_cache = {}
def get(f):
    if f not in _cache:
        if len(_cache) > 6: _cache.pop(next(iter(_cache)))
        _cache[f] = load(f if f.startswith("/") else f"{CACHE}/{f}")
    return _cache[f]
def random_control(exclude_deg=0.5):
    while True:
        f = files[rng.integers(len(files))]; d = get(f)
        if len(d) < 3000: continue
        a0, a1 = np.quantile(d.ra, [.05, .95]); d0, d1 = np.quantile(d.dec, [.05, .95])
        if a1 - a0 > 10 or (a1 - a0) < 1.4 or (d1 - d0) < 1.4: continue
        ra, dec = rng.uniform(a0 + .6, a1 - .6), rng.uniform(d0 + .6, d1 - .6)
        if ((np.abs(d.ra - ra) < .3) & (np.abs(d.dec - dec) < .3)).sum() < 200: continue
        if np.degrees(KT.query(np.radians([[dec, ra]]), k=1)[0][0, 0]) < exclude_deg: continue
        return f, ra, dec

# ---------- fake dwarfs ----------
ERRPAR = {"g": [-0.9133, -2.0625, 0.0003], "r": [-0.9127, -2.1588, 0.0005], "i": [-0.9044, -2.2738, 0.0005]}
def depth(d, b):
    m, e = d[b].values, d["e" + b].values; ok = np.isfinite(m) & (e > 0.08) & (e < 0.12)
    return float(np.median(m[ok])) + 0.0 if ok.sum() > 20 else 23.5
def make_fake(d, ra0, dec0, age, Z, mass, dist_kpc, rh_pc, seed):
    r_ = np.random.default_rng(seed); dm = 5 * np.log10(dist_kpc * 1e3) - 5
    out = {}
    a = factory(name="Bressan2012", survey="des", age=age, metallicity=Z, distance_modulus=dm, band_1="g", band_2="r")
    b = factory(name="Bressan2012", survey="des", age=age, metallicity=Z, distance_modulus=dm, band_1="g", band_2="i")
    n = int(round(mass / a.stellar_mass())); np.random.seed(seed)
    m = a.imf.sample(n, np.min(a.mass_init), np.max(a.mass_init))
    mags = {"g": np.interp(m, a.mass_init, a.mag_1) + dm, "r": np.interp(m, a.mass_init, a.mag_2) + dm,
            "i": np.interp(m, b.mass_init, b.mag_2) + dm}
    lim = {k: depth(d, k) for k in "gr"}; lim["i"] = depth(d, "i") if np.isfinite(d.i).mean() > .5 else lim["r"] - .5
    for k, mk in mags.items():
        p = ERRPAR[k]; e = np.minimum(0.01 + np.exp(p[0] * (lim[k] - mk) + p[1]) + p[2], 0.5)
        out[k] = mk + r_.normal(0, e); out["e" + k] = e
    vis = (mags["r"] < lim["r"] + 1.0) & (mags["g"] < lim["g"] + 1.0)        # cannot detect stars far below the limit
    keep = vis & (out["g"] < 24.5) & (out["r"] < 24.5) & (r_.random(n) < 1 / (1 + np.exp((out["r"] - lim["r"]) / 0.2)))
    ext_deg = np.degrees(rh_pc / (dist_kpc * 1e3)) / 1.0
    u = r_.random(n) * .999; R = ext_deg * np.sqrt(u / (1 - u)); th = r_.random(n) * 2 * np.pi
    out["ra"] = ra0 + R * np.cos(th) / np.cos(np.radians(dec0)); out["dec"] = dec0 + R * np.sin(th)
    f = pd.DataFrame(out)[keep]
    if np.isfinite(d.i).mean() < .5: f["i"] = np.nan
    return f[["ra", "dec", "g", "r", "i", "eg", "er", "ei"]]

CLASSES = {  # age Gyr, Z, stellar mass Msun, distance kpc, half-light pc
 "off_template": dict(age=(2, 5), Z=(0.001, 0.004), mass=(1e3, 5e3), dist=(30, 70), rh=(30, 60)),
 "normal":       dict(age=(11, 13), Z=(0.0001, 0.0003), mass=(1e3, 5e3), dist=(30, 70), rh=(30, 60)),
 "extreme":      dict(age=(11, 13), Z=(0.0001, 0.0003), mass=(3e2, 1.5e3), dist=(80, 150), rh=(80, 150)),
}

def run_part(label, positives, n_ctrl):
    rows = []
    for p in positives:
        d = get(p["file"]); d = pd.concat([d, p["fake"]], ignore_index=True) if p.get("fake") is not None else d
        s = scores(d, p["ra"], p["dec"]); rows.append(dict(label, kind=p["kind"], name=p["name"], ra=p["ra"], dec=p["dec"], truth=1,
                                                         count=s[0], isochrone=s[1], bump=s[2])); print(rows[-1], flush=True)
    for j in range(n_ctrl):
        f, ra, dec = random_control(); s = scores(get(f), ra, dec)
        rows.append(dict(label, kind="control", name=f"ctrl{j}", ra=ra, dec=dec, truth=0, count=s[0], isochrone=s[1], bump=s[2]))
    return rows

if __name__ == "__main__":
    part = sys.argv[1]
    if part == "calib":
        R = run_part({"part": "calib"}, [], int(sys.argv[2]) if len(sys.argv) > 2 else 150)
    elif part == "real":
        P = [dict(kind="real", name=r["name"], file=r["file"], ra=r.ra, dec=r.dec) for _, r in K.iterrows()
             if ((np.abs(get(r.file).ra - r.ra) < .05) & (np.abs(get(r.file).dec - r.dec) < .05)).sum() >= 3]
        R = run_part({"part": "real"}, P, 100 - len(P))
    elif part.startswith("grid"):
        sh, nsh, N = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rows = []
        for k in range(sh, N, nsh):
            r_ = np.random.default_rng(10000 + k)
            MV = r_.uniform(-5.5, -2.5); D = r_.uniform(40, 150); rh = 10 ** r_.uniform(np.log10(20), np.log10(200))
            off = k % 2 == 1
            age, Z = (r_.uniform(1.0, 3.0), r_.uniform(0.002, 0.004)) if off else (12.5, 0.0001)
            mass = 2.0 * 10 ** ((4.83 - MV) / 2.5)           # M/L ~ 2 for an old population
            if off: mass *= 0.5                               # younger populations are brighter per unit mass
            f, ra, dec = random_control()
            fk = make_fake(get(f), ra, dec, age, Z, mass, D, rh, 10000 + k)
            s_ = scores(pd.concat([get(f), fk], ignore_index=True), ra, dec)
            rows.append(dict(k=k, kind="off_template" if off else "canonical", MV=MV, D=D, rh=rh, age=age, Z=Z, n=len(fk),
                             count=s_[0], isochrone=s_[1], bump=s_[2])); print(rows[-1], flush=True)
            pd.DataFrame(rows).to_csv(f"{OUT}/grid_{sh}.csv", index=False)
        sys.exit(0)
    elif part == "inject":
        P = []; seed = 100
        # extreme class goes into the densest/dustiest control fields: pick the 3 most crowded of 15 random spots
        for cls, c in CLASSES.items():
            for k in range(7):
                if cls == "extreme":
                    cand = [random_control() for _ in range(5)]; f, ra, dec = max(cand, key=lambda t: len(get(t[0])))
                else:
                    f, ra, dec = random_control()
                seed += 1; r_ = np.random.default_rng(seed)
                pr = {q: r_.uniform(*c[q]) for q in c}
                fk = make_fake(get(f), ra, dec, pr["age"], pr["Z"], pr["mass"], pr["dist"], pr["rh"], seed)
                P.append(dict(kind=cls, name=f"{cls}{k}:" + json.dumps({q: round(v, 5) for q, v in pr.items()}) + f",n={len(fk)}",
                              file=f, ra=ra, dec=dec, fake=fk))
        R = run_part({"part": "inject"}, P, 79)
    pd.DataFrame(R).to_csv(f"{OUT}/{part}.csv", index=False); print("done", part, len(R))
