"""Cheap CMD+concentration screen for unchecked candidates (what caught SCOUT 3 and Aquarius E).
usage: screen.py JOB NJ CANDS OUT.  Candidates grouped by sweep cell so each file downloads once."""
import sys, os, json, time, numpy as np, pandas as pd, fitsio
sys.path.insert(0, 'run2/dr11'); import sweep
from scipy.stats import poisson, norm
J, NJ, CF, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
C = pd.read_csv(CF); C['cell'] = [sweep.fname(int(5 * np.floor(r.ra / 5)), int(5 * np.floor(r.dec / 5))) for r in C.itertuples()]
cells = sorted(C.cell.unique()); mine = cells[J::NJ]
COLS = ['RA', 'DEC', 'TYPE', 'FLUX_G', 'FLUX_R', 'FLUX_IVAR_G', 'FLUX_IVAR_R', 'MW_TRANSMISSION_G', 'MW_TRANSMISSION_R', 'MASKBITS']
def pz(n, mu): return float(norm.isf(np.clip(poisson.sf(n - 1, mu), 1e-300, 1))) if n > mu else 0.0
done = set()
if os.path.exists(OUT): done = {json.loads(l)['name'] for l in open(OUT) if l.strip()}
for cell in mine:
    sub = C[(C.cell == cell) & ~C.name.isin(done)]
    if not len(sub): continue
    for att in range(6):
        try: p = sweep._ensure(cell); a = fitsio.read(p, columns=COLS); break
        except Exception as e:
            if att == 5: a = None; print('FAIL', cell, e, flush=True)
            else: time.sleep(30 * (att + 1))
    if a is None: continue
    t = np.char.strip(a['TYPE'].astype(str))
    sn = lambda b: a['FLUX_' + b] * np.sqrt(a['FLUX_IVAR_' + b])
    g = 22.5 - 2.5 * np.log10(np.clip(a['FLUX_G'] / a['MW_TRANSMISSION_G'], 1e-9, None))
    r = 22.5 - 2.5 * np.log10(np.clip(a['FLUX_R'] / a['MW_TRANSMISSION_R'], 1e-9, None))
    ok = (t == 'PSF') & (sn('G') > 5) & (sn('R') > 5) & ((a['MASKBITS'] & 2050) == 0) & (g < 24.5)
    ext = (t != 'PSF') & (t != 'DUP') & (sn('G') > 5) & (g < 23.6)
    for c in sub.itertuples():
        rw = max(abs(c.scale), 1.5)
        x = (((a['RA'] - c.ra + 180) % 360) - 180) * np.cos(np.radians(c.dec)) * 60; y = (a['DEC'] - c.dec) * 60; rr = np.hypot(x, y)
        W = rr < rw; R = (rr > 2.5 * rw) & (rr < 6 * rw); f = rw ** 2 / (36 - 6.25) / rw ** 2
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
        inner = ok & (rr < rw / 2); dens_in = inner.sum() / (np.pi * (rw / 2) ** 2); dens_bg = (ok & R).sum() / (np.pi * rw * rw * (36 - 6.25))
        bright = ok & (g < 23.0)
        rec = dict(name=c.name, ra=c.ra, dec=c.dec, scale=c.scale, z_scan=c.z,
                   n_win=int((ok & W).sum()), exp=round(float((ok & R).sum() * f), 2),
                   z_all=round(pz(int((ok & W).sum()), (ok & R).sum() * f), 2),
                   z_bright=round(pz(int((bright & W).sum()), (bright & R).sum() * f), 2),
                   z_cmdblock=round(best, 2), conc=round(dens_in / max(dens_bg, 1e-3), 2),
                   z_ext=round(pz(int((ext & W).sum()), (ext & R).sum() * f), 2),
                   dcol=round(float(np.nanmedian(col[ok & W & (g < 22.5)]) - np.nanmedian(col[ok & R & (g < 22.5)])), 3) if (ok & W & (g < 22.5)).sum() > 2 else None)
        with open(OUT, 'a') as fh: fh.write(json.dumps(rec) + '\n')
    print('cell', cell, 'done', len(sub), flush=True)
    try: os.remove(p)
    except Exception: pass
