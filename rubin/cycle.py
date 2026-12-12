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
D = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True).drop_duplicates(["ra", "dec", "scale"])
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
o = []
for _, r in D.iterrows():
    if any(np.hypot((r.ra - q.ra) * np.cos(np.radians(r.dec)), r.dec - q.dec) < 15 / 60 for q in o): continue
    o.append(r)
C = pd.DataFrame(o)
if len(C) == 0: print("no candidates yet"); raise SystemExit
K = pd.concat([pd.read_csv(f) for f in glob.glob("/home/claude/apace7/local_volume_database/data/*.csv") if "rhalf" in pd.read_csv(f, nrows=1)]).dropna(subset=["ra", "dec"])
_, sep, _ = SkyCoord(C.ra.values * u.deg, C.dec.values * u.deg).match_to_catalog_sky(SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg))
C["known_sep"] = sep.arcmin; C = C[C.known_sep > np.maximum(10, 2 * C.scale)]
done = pd.read_csv("rubin/vetted.csv") if os.path.exists("rubin/vetted.csv") else pd.DataFrame(columns=["ra", "dec"])
new = C[[not any(np.hypot((r.ra - q.ra) * np.cos(np.radians(r.dec)), r.dec - q.dec) < 5 / 60 for _, q in done.iterrows()) for _, r in C.iterrows()]].copy()
new["name"] = [f"R{int(t)}_{i}" for i, t in enumerate(new.tile)]; new["rw"] = new.scale
new[["name", "ra", "dec", "rw", "z", "tile"]].to_csv("rubin/vet_in.csv", index=False); print("new candidates to vet:", len(new))
