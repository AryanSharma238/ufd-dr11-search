"""One cycle: gather every finished Rubin tile from all search branches, build new candidates (not yet vetted), write rubin/vet_in.csv."""
import glob, subprocess, os, json, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
os.makedirs("/tmp/rf", exist_ok=True)
_runs = subprocess.run(["gh", "api", "repos/AryanSharma238/ufd-dr11-search/actions/workflows/rubin.yml/runs?per_page=2", "--jq", ".workflow_runs[].id"], capture_output=True, text=True).stdout.split()
br = [l.split()[1].replace("refs/heads/", "") for l in subprocess.run(["git", "ls-remote", "--heads", "origin"], capture_output=True, text=True).stdout.splitlines()
      if "sv/rubin_dp2/" in l and any(f"sv/rubin_dp2/{r}-" in l for r in _runs)]   # older runs' tiles are already committed in rubin/out_full
print("fetching", len(br), "branches from runs", _runs)
for b in br:
    subprocess.run(["git", "fetch", "-q", "origin", b]); a = subprocess.run(["git", "archive", "FETCH_HEAD", "rubin"], capture_output=True).stdout
    subprocess.run(["tar", "-x", "-C", "/tmp/rf", "--wildcards", "*.csv"], input=a)
fs = [f for f in glob.glob("/tmp/rf/rubin/out_full/*.csv") + glob.glob("rubin/out_full/*.csv") if os.path.basename(f)[:-4].isdigit()]
def _rd(f):
    x = pd.read_csv(f)
    if len(x) == 0 or "z" not in x: return x
    return x[(x.z > 5) & (x.cov_win.fillna(1) > 0.75) & (x.cov_ring.fillna(1) > 0.75)]
D = pd.concat([_rd(f) for f in fs], ignore_index=True).drop_duplicates(["ra", "dec", "scale"])   # filter per file: full concat OOMs
os.makedirs("rubin/out_full", exist_ok=True); tiles = sorted(set(int(os.path.basename(f)[:-4]) for f in fs))
import healpy as hp
_P = pd.read_csv("rubin/coadd_patches.csv"); _u, _c = np.unique(hp.ang2pix(32, _P.s_ra.values, _P.s_dec.values, lonlat=True), return_counts=True); _cnt = dict(zip(_u, _c))
def _real(f): return sum(1 for _ in open(f)) > 1 or _cnt.get(int(os.path.basename(f)[:-4]), 0) < 30   # empty file for a well-covered tile = failed query, not empty sky
fs = [f for f in fs if _real(f)]
for f in glob.glob("rubin/out_full/[0-9]*.csv"):
    if not _real(f): os.remove(f)
for f in fs:
    if not f.startswith("rubin/"): subprocess.run(["cp", f, "rubin/out_full/"])
tiles = sorted(set(int(os.path.basename(f)[:-4]) for f in fs))
print("tiles done:", len(tiles), "of", len(json.load(open("rubin/rubin_tiles.json"))))
D = D[(D.z > 5) & (D.cov_win.fillna(1) > 0.75) & (D.cov_ring.fillna(1) > 0.75)].sort_values("z", ascending=False)
from scipy.spatial import cKDTree
def _xyz(r, d): r, d = np.radians(np.asarray(r, float)), np.radians(np.asarray(d, float)); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
_P = _xyz(D.ra.values, D.dec.values); _tr = cKDTree(_P); _used = np.zeros(len(D), bool); _keep = []
for i in range(len(D)):
    if _used[i]: continue
    _keep.append(i); _used[_tr.query_ball_point(_P[i], np.radians(15 / 60))] = True
o = [D.iloc[i] for i in _keep]
C = pd.DataFrame(o)
if len(C) == 0: print("no candidates yet"); raise SystemExit
K = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "rhalf" in pd.read_csv(f, nrows=1)]).dropna(subset=["ra", "dec"])
_, sep, _ = SkyCoord(C.ra.values * u.deg, C.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
C["known_sep"] = sep.arcmin; C = C[C.known_sep > np.maximum(10, 2 * C.scale)]
done = pd.read_csv("rubin/vetted.csv") if os.path.exists("rubin/vetted.csv") else pd.DataFrame(columns=["ra", "dec"])
_vt = cKDTree(_xyz(done.ra.values.astype(float), done.dec.values.astype(float))) if len(done) else None
_dd = _vt.query(_xyz(C.ra.values, C.dec.values))[0] if _vt is not None else np.full(len(C), 9.0)
new = C[_dd > np.radians(5 / 60)].copy()
new["name"] = [f"R{int(t)}_{i}" for i, t in enumerate(new.tile)]; new["rw"] = new.scale
new[["name", "ra", "dec", "rw", "z", "tile"]].to_csv("rubin/vet_in.csv", index=False); print("new candidates to vet:", len(new))
