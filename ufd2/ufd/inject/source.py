"""A source that adds fake rows to real data. Rows are re-sorted so they cannot be told apart by order."""
import pandas as pd
from .. import tiles

class InjectedSource:
    def __init__(self, real, fake_stars, fake_gaia):
        self._real, self._stars, self._gaia = real, fake_stars, fake_gaia
    @staticmethod
    def _add(base, extra, tile_list, keys):
        if len(extra):
            extra = extra[pd.Series(tiles.tile_of(extra.ra.values, extra.dec.values), index=extra.index).isin(tile_list)]
        if not len(extra):
            return base
        return pd.concat([base, extra[list(base.columns)]], ignore_index=True).sort_values(
            keys, kind="mergesort").reset_index(drop=True)
    def stars(self, tile_list):
        return self._add(self._real.stars(tile_list), self._stars, tile_list, ["ra", "dec", "g"])
    def real_rows(self, tile_list):
        return self._real.real_rows(tile_list)
    def gaia(self, tile_list):
        return self._add(self._real.gaia(tile_list), self._gaia, tile_list, ["ra", "dec"])
