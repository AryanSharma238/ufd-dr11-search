import numpy as np, pandas as pd, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "bump"); from cwola import load, scan
K = pd.read_csv("bump/known_tiles.csv"); K = K[K.rh < 12]
def run(row):
    n, fn, a, b, rh = row.name, row.file, row.ra, row.dec, row.rh
    ra, dec, X = load(fn)
    if ((np.abs(ra-a) < 0.05) & (np.abs(dec-b) < 0.05)).sum() < 5: return None
    rw = np.clip(rh, 1.5, 6.0)/60; r0, r1 = 2*rw, max(15/60, 5*rw)
    rng = np.random.default_rng(1); cd = np.cos(np.radians(b)); ctl = []
    while len(ctl) < 30:
        c = (a + rng.uniform(-1.2, 1.2)/cd, b + rng.uniform(-1.2, 1.2))
        if np.hypot((c[0]-a)*cd, c[1]-b) > 0.5 and ((np.abs(ra-c[0]) < 0.3) & (np.abs(dec-c[1]) < 0.3)).sum() > 500: ctl.append(c)
    zt = scan(ra, dec, X, rw=rw, r0=r0, r1=r1, centres=[(a, b)])[0, 2]
    zc = scan(ra, dec, X, rw=rw, r0=r0, r1=r1, centres=ctl)[:, 2]
    r = dict(name=n, rh=rh, z=zt, ctl_max=zc.max(), ctl_95=np.quantile(zc, .95), beats=(zc < zt).mean())
    print(r, flush=True); return r
with ProcessPoolExecutor(8) as ex:
    R = [r for r in ex.map(run, [r for _, r in K.iterrows()]) if r]
R = pd.DataFrame(R).sort_values("beats", ascending=False); R.to_csv("bump/validate.csv", index=False)
print(R.round(2).to_string()); print("median percentile:", R.beats.median().round(3), " >=95%:", (R.beats >= .95).sum(), "of", len(R))
