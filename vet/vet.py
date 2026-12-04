"""Vet blind-search hotspots: where does the window excess come from?"""
import sys, os, numpy as np, pandas as pd
sys.path[:0] = ["ufd2", "run2/dr11"]; import sweep; from ufd import tiles
C = pd.read_csv("vet/candidates.csv"); rows = []; cache = {}
def stars(t):
    if t not in cache:
        cache.clear(); ps = [sweep.tile_stars(int(t), noi=n, gmax=24.5, tile_of=tiles.tile_of) for n in (False, True)]
        d = pd.concat([p for p in ps if p is not None], ignore_index=True)
        cache[t] = d[(d.g < 24.5) & (d.r < 24.5) & ((d.maskbits.astype(int) & (2 | 2048)) == 0)]
    return cache[t]
def depth(s):
    ok = (s.eg > .08) & (s.eg < .12); return float(np.median(s.g[ok])) if ok.sum() >= 5 else np.nan
for _, c in C.sort_values("tile").iterrows():
    d = stars(c.tile); ra = ((d.ra - c.ra + 180) % 360) - 180
    r = np.hypot(ra * np.cos(np.radians(c.dec)), d.dec - c.dec) * 60
    w, g = d[r < 3], d[(r > 6) & (r < 15)]; A = (15**2 - 6**2) / 3**2
    row = dict(ra=c.ra, dec=c.dec, b=c.b, z=c.z, near=c.near, sep_arcmin=round(c.sep, 1), n_win=len(w), exp_win=round(len(g) / A, 1),
               depth_win=round(depth(w), 2), depth_ring=round(depth(g), 2))
    for lo, hi in ((15, 22), (22, 23), (23, 24.5)):
        row[f"excess_g{lo}-{hi}"] = round(((w.g >= lo) & (w.g < hi)).sum() - ((g.g >= lo) & (g.g < hi)).sum() / A, 1)
    ex = w.g < 23; row["gr_win_g<23"] = round(float(np.median((w.g - w.r)[ex])), 2) if ex.sum() else np.nan
    row["gr_ring_g<23"] = round(float(np.median((g.g - g.r)[g.g < 23])), 2)
    row["viewer"] = f"https://www.legacysurvey.org/viewer?ra={c.ra:.4f}&dec={c.dec:.4f}&layer=ls-dr10&zoom=14"
    rows.append(row); print(row, flush=True)
pd.DataFrame(rows).sort_values("z", ascending=False).to_csv("vet/vet_results.csv", index=False)
