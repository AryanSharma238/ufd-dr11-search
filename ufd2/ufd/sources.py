"""Data sources. UNTESTED. RealSource reads cached complete tiles (fetching if permitted)."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from .errors import FetchError
from .state import sha256_file, atomic_write_text
from . import tiles, fetch, gaia

class GaiaStore(fetch.TileStore):
    def get(self, tile):
        f, side = self._paths(tile)
        if f.exists() and side.exists():
            meta = json.loads(side.read_text())
            if sha256_file(f) != meta["sha256"]:
                raise FetchError(f"cache checksum mismatch for Gaia tile {tile}")
            with np.load(f, allow_pickle=False) as z:
                return pd.DataFrame({c: z[c] for c in meta["columns"]})
        g = self.cfg["gaia"]; sel = ",".join(gaia.COLS); where = f"phot_g_mean_mag<{g['gmax']}"
        ra, dec, rad = fetch.enclosing_circle(tile)
        d = fetch.fetch_region(self.transport, sel, g["table"], ra, dec, rad, where, self.cfg["network"]["strips"])
        if d is None:
            d = pd.DataFrame({c: np.array([], float) for c in gaia.COLS})
        d = d.apply(pd.to_numeric, errors="coerce")
        d = d[tiles.tile_of(d.ra.values.astype(float), d.dec.values.astype(float)) == tile] if len(d) else d
        d = d.sort_values(["ra", "dec"], kind="mergesort").reset_index(drop=True)
        self._save(f, side, d, dict(query=f"{sel} FROM {g['table']} WHERE {where}", circle=[ra, dec, rad]))
        return d

    def get_many(self, tile_list):
        parts = [p for p in (self.get(t) for t in sorted(set(tile_list))) if len(p)]
        return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({c: np.array([], float) for c in gaia.COLS})

class RealSource:
    def __init__(self, star_store, gaia_store):
        self._s, self._g = star_store, gaia_store
    def stars(self, tile_list):
        return self._s.get_many(tile_list)
    def real_rows(self, tile_list):
        return self._s.get_many(tile_list)
    def gaia(self, tile_list):
        return self._g.get_many(tile_list)
