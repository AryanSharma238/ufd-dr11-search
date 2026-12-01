"""Held-out fake-case selection from the authors' tables. UNTESTED."""
import numpy as np

def outside_tiles(table, forbidden_tiles):
    """True where the row's sky position is NOT in a reserved tile (search, calibration, verification, hosts)"""
    from .. import tiles
    t = tiles.tile_of(np.asarray(table["RA"], float), np.asarray(table["DEC"], float))
    return ~np.isin(t, np.asarray(sorted(forbidden_tiles), dtype=int))

def eligible_rows(table, used_rows, allowed=None):
    n = np.arange(len(table))
    ok = ((n % 2 == 1) & (table["DIFFICULTY"] == 0) & np.isfinite(table["SIMPLE_SIG"]) & (table["EXTENSION"] < 0.3)
          & (table["N_CATALOG"] >= 20) & (table["N_CATALOG"] <= 1500)
          & (table["DISTANCE_MODULUS"] >= 16) & (table["DISTANCE_MODULUS"] <= 23))
    ok &= ~np.isin(n, np.asarray(sorted(used_rows), dtype=int))
    if allowed is not None:
        ok &= np.asarray(allowed, bool)
    return n[ok]

SCORE_BINS = [(0, 3), (3, 6), (6, 9), (9, 15), (15, 40)]

def gate_b_rows(table, used_rows, n_total, seed, allowed=None):
    """equal numbers per published-score bin; within a bin cycle over 3 size x 3 distance cells"""
    rows = eligible_rows(table, used_rows, allowed); rng = np.random.default_rng(seed)
    size_cut = np.quantile(table["EXTENSION"][rows], [1 / 3, 2 / 3])
    dm_cut = np.quantile(table["DISTANCE_MODULUS"][rows], [1 / 3, 2 / 3])
    per_bin = n_total // len(SCORE_BINS); chosen = []
    for lo, hi in SCORE_BINS:
        inbin = rows[(table["UGALI_GR_SIG"][rows] >= lo) & (table["UGALI_GR_SIG"][rows] < hi)]
        cells = []
        for a in range(3):
            for b in range(3):
                c = inbin[(np.digitize(table["EXTENSION"][inbin], size_cut) == a)
                          & (np.digitize(table["DISTANCE_MODULUS"][inbin], dm_cut) == b)]
                cells.append(list(rng.permutation(c)))
        got = []
        while len(got) < per_bin and any(cells):
            for c in cells:
                if c and len(got) < per_bin:
                    got.append(int(c.pop()))
        if len(got) < per_bin:
            raise ValueError(f"bin {lo}-{hi}: only {len(got)} eligible rows")
        chosen += got
    return chosen

def gate_d_rows(table, used_rows, n, tsgr_range, seed):
    rows = eligible_rows(table, used_rows)
    s = table["UGALI_GR_SIG"][rows]
    rows = rows[(s >= tsgr_range[0]) & (s < tsgr_range[1])]
    if len(rows) < n:
        raise ValueError("not enough held-out rows")
    return [int(x) for x in np.random.default_rng(seed).choice(rows, n, replace=False)]
