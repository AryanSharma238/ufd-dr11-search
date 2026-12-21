"""New (not yet verified) candidates from a survey output dir, with the scale each was found at. usage: newcands.py OUTDIR DST prev_glob..."""
import sys, glob, subprocess, numpy as np, pandas as pd
path, dst = sys.argv[1], sys.argv[2]; prev = [f for g in sys.argv[3:] for f in glob.glob(g)]
subprocess.run(["python3", "surveys/candidates.py", path, "5", "/tmp/_c.csv"], check=True)
a = pd.read_csv("/tmp/_c.csv"); done = pd.concat([pd.read_csv(f)[["ra", "dec"]] for f in prev if open(f).read().strip()])
new = a[[not any(np.hypot((r.ra - d.ra) * np.cos(np.radians(r.dec)), r.dec - d.dec) < 5 / 60 for _, d in done.iterrows()) for _, r in a.iterrows()]].copy()
D = pd.concat([pd.read_csv(f) for f in glob.glob(path + "/*.csv") if f.split("/")[-1][:-4].isdigit()])
ra, de, z = (pd.to_numeric(D[c], errors="coerce").values.astype(float) for c in ("ra", "dec", "z"))
sc = pd.to_numeric(D.scale, errors="coerce").values if "scale" in D else np.full(len(D), np.nan); out = []
for _, r in new.iterrows():
    i = np.where(np.hypot((ra - r.ra) * np.cos(np.radians(r.dec)), de - r.dec) * 60 < 1)[0]; out.append(sc[i[np.nanargmax(z[i])]] if len(i) else np.nan)
new["scale"] = out; new.to_csv(dst, index=False); print(dst, len(new), "new")
