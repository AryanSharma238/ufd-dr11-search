"""screen.py with two fixes: reads every sweep file the background ring touches, and corrects for uncovered ring area. screen/ is left as frozen."""
import sys, os, json, time, numpy as np, pandas as pd, fitsio
sys.path.insert(0, 'run2/dr11'); import sweep
from scipy.stats import poisson, norm
J, NJ, CF, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
C = pd.read_csv(CF)
COLS = ['RA', 'DEC', 'TYPE', 'FLUX_G', 'FLUX_R', 'FLUX_IVAR_G', 'FLUX_IVAR_R', 'MW_TRANSMISSION_G', 'MW_TRANSMISSION_R', 'MASKBITS']
C = C.drop_duplicates(['name', 'ra', 'dec']).sort_values(['ra', 'dec']).reset_index(drop=True)
def pz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else 0.0
done = set()
if os.path.exists(OUT): done = {(j['name'], round(j['ra'], 4)) for j in map(json.loads, open(OUT))}
def load(c, R):
    """every sweep file that the 6*rw cone touches (screen.py read only one, which cut the background ring at file edges)"""
    cd = max(np.cos(np.radians(c.dec)), 0.05); r = R / 60; names = set()
    for x in np.linspace(c.ra - r / cd, c.ra + r / cd, 5 + int(2 * r / cd / 2)):
        for d in np.linspace(c.dec - r, c.dec + r, 5 + int(2 * r / 2)):
            names.add(sweep.fname(int(5 * np.floor((x % 360) / 5)), int(5 * np.floor(d / 5))))
    out = []
    for nm in sorted(names):
        p = sweep._ensure(nm)
        if p is None: continue
        f = fitsio.FITS(p); x = (((f[1]['RA'][:] - c.ra + 180) % 360) - 180) * cd; y = f[1]['DEC'][:] - c.dec
        idx = np.where(np.hypot(x, y) < r)[0]
        if len(idx): out.append(f[1].read(columns=COLS, rows=idx))
        f.close()
    return np.concatenate(out) if out else None
for c in C.itertuples():
    if (c.name, round(c.ra, 4)) in done: continue
    rw = max(abs(c.scale), 1.5)
    for att in range(5):
        try: a = load(c, 6 * rw); break
        except Exception as e:
            a = None; print('retry', c.name, e, flush=True); time.sleep(30 * (att + 1))
    if a is None: print('FAIL', c.name, flush=True); continue
    t = np.char.strip(a['TYPE'].astype(str))
    sn = lambda b: a['FLUX_' + b] * np.sqrt(a['FLUX_IVAR_' + b])
    g = 22.5 - 2.5 * np.log10(np.clip(a['FLUX_G'] / a['MW_TRANSMISSION_G'], 1e-9, None))
    r = 22.5 - 2.5 * np.log10(np.clip(a['FLUX_R'] / a['MW_TRANSMISSION_R'], 1e-9, None))
    ok = (t == 'PSF') & (sn('G') > 5) & (sn('R') > 5) & ((a['MASKBITS'] & 2050) == 0) & (g < 24.5)
    ext = (t != 'PSF') & (t != 'DUP') & (sn('G') > 5) & (g < 23.6)
    x = (((a['RA'] - c.ra + 180) % 360) - 180) * np.cos(np.radians(c.dec)) * 60; y = (a['DEC'] - c.dec) * 60; rr = np.hypot(x, y)
    W = rr < rw; R = (rr > 2.5 * rw) & (rr < 6 * rw)
    cell = max(1.0, rw / 6); gx = np.arange(-6 * rw, 6 * rw, cell) + cell / 2
    occ = np.histogram2d(x, y, bins=[np.append(gx - cell / 2, gx[-1] + cell / 2)] * 2)[0] > 0
    X, Y = np.meshgrid(gx, gx, indexing='ij'); G = np.hypot(X, Y)
    cov_w = occ[G < rw].mean(); cov_r = occ[(G > 2.5 * rw) & (G < 6 * rw)].mean()
    f = (cov_w / max(cov_r, 1e-3)) / (36 - 6.25)
    col = g - r
    bins = [np.array([-0.4, 0, 0.2, 0.4, 0.6, 0.9, 1.3]), np.array([17, 20, 21.5, 22.5, 23.5, 24.5])]
    H = lambda m: np.histogram2d(col[m & ok], g[m & ok], bins=bins)[0]
    hw, hr = H(W), H(R) * f
    zc = (hw - hr) / np.sqrt(hr + 1)
    # coherent CMD excess: best 2-cell-wide block
    best = 0
    for i in range(hw.shape[0] - 1):
        for k in range(hw.shape[1] - 1):
            n = hw[i:i + 2, k:k + 2].sum(); mu = hr[i:i + 2, k:k + 2].sum(); best = max(best, pz(int(n), mu))
    inner = ok & (rr < rw / 2); dens_in = inner.sum() / (np.pi * (rw / 2) ** 2); dens_bg = (ok & R).sum() / (np.pi * rw * rw * (36 - 6.25) * max(cov_r, 1e-3))
    bright = ok & (g < 23.0)
    rec = dict(cov_w=round(float(cov_w), 3), cov_r=round(float(cov_r), 3), name=c.name, ra=c.ra, dec=c.dec, scale=c.scale, z_scan=c.z,
               n_win=int((ok & W).sum()), exp=round(float((ok & R).sum() * f), 2),
               z_all=round(pz(int((ok & W).sum()), (ok & R).sum() * f), 2),
               z_bright=round(pz(int((bright & W).sum()), (bright & R).sum() * f), 2),
               z_cmdblock=round(best, 2), conc=round(dens_in / max(dens_bg, 1e-3), 2),
               z_ext=round(pz(int((ext & W).sum()), (ext & R).sum() * f), 2),
               dcol=round(float(np.nanmedian(col[ok & W & (g < 22.5)]) - np.nanmedian(col[ok & R & (g < 22.5)])), 3) if (ok & W & (g < 22.5)).sum() > 2 else None)
    with open(OUT, 'a') as fh: fh.write(json.dumps(rec) + '\n')
