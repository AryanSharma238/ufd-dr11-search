"""Blind CWoLa bump-hunt over DR11 tiles (v6b: neighbour-padded, complete rings). Usage: scan_job.py JOB NJOBS TODO.json OUTDIR
Each tile: stars (PSF, g<24.5) from NERSC sweeps (main + no-i), window grid step 4', window r=3', ring 6-15'.
Writes OUTDIR/<tile>.csv (ra,dec,z,n_window) as it goes; skips tiles already done."""
import sys, os, json, time, numpy as np, pandas as pd
sys.path[:0] = ["ufd2", "run2/dr11", "bump"]
from ufd import tiles
import sweep
from cwola import scan
job, nj, todo, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
os.makedirs(out, exist_ok=True)
T = json.load(open(todo))
# group tiles that share sweep cells so each worker downloads few files
key = {t: sweep.cells(t)[0] for t in T}; blocks = {}
for t in T: blocks.setdefault(key[t], []).append(t)
mine = [t for i, k in enumerate(sorted(blocks)) if i % nj == job for t in blocks[k]]
print(f"job {job}: {len(mine)} tiles", flush=True)
for t in mine:
    f = f"{out}/{t}.csv"
    if os.path.exists(f): continue
    t0 = time.time()
    try:
        import healpy as hp
        nb = [int(x) for x in hp.get_all_neighbours(32, int(t)) if x >= 0]          # v6b: pad with the 8 neighbour tiles so every ring is complete
        parts = []
        for tt in [t] + nb:
            for n in (False, True):
                try: parts.append(sweep.tile_stars(tt, noi=n, gmax=24.5, tile_of=tiles.tile_of))
                except Exception as e: print(f"  tile {t}: neighbour {tt} noi={n} skipped: {e!r}", flush=True)
        d = pd.concat([p for p in parts if p is not None], ignore_index=True)
        d = d[(d.g < 24.5) & (d.r < 24.5)]
        d = d[(d.maskbits.astype(int) & (2 | 2048)) == 0]   # v2: drop BRIGHT (bit 1) and MEDIUM (bit 11) bright-star zones
        ii = np.where((d.i > 10) & (d.i < 30), d.i, np.nan)
        X = np.c_[d.g, d.g - d.r, d.r - ii]
        rc = float(np.degrees(np.angle(np.exp(1j*np.radians(d.ra.values)).mean())))   # circular mean RA
        ra_u = ((d.ra.values - rc + 180) % 360) - 180 + rc                              # unwrap around tile centre
        d = d.reset_index(drop=True)
        cc = tiles.center(int(t)); cd = np.cos(np.radians(cc[1])); grid = []
        for dd in np.arange(cc[1] - 1.5, cc[1] + 1.5, 4/60):
            for aa in np.arange(cc[0] - 1.5/cd, cc[0] + 1.5/cd, 4/60/np.cos(np.radians(dd))):
                if tiles.tile_of(aa % 360, dd) == int(t): grid.append((((aa - rc + 180) % 360) - 180 + rc, dd))   # score only centres inside this tile
        R = scan(ra_u, d.dec.values, X, step=4/60, rw=3/60, r0=6/60, r1=15/60, centres=grid, g=d.g.values, eg=d.eg.values)  # v6 depth-matched
        pd.DataFrame(R, columns=["ra", "dec", "z", "n_window"]).assign(tile=t, ra=lambda x: x.ra % 360).to_csv(f, index=False)
        print(f"tile {t}: {len(d)} stars, {len(R)} windows, max z {R[:,2].max() if len(R) else 0:.2f}, {time.time()-t0:.0f}s", flush=True)
    except Exception as e:
        import traceback; print(f"tile {t} ERROR {e}", flush=True); traceback.print_exc(); sys.stdout.flush()
