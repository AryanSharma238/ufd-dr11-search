"""NOIRLab Data Lab TAP download, one complete HEALPix tile per cache file. UNTESTED.
Completeness rule: every strip's row count must equal the server COUNT(*) for the same WHERE clause,
so a silently truncated reply is an error, never a smaller sky."""
import io, json, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from .errors import FetchError, IncompleteDownload, ConfigError, AccessRefused
from .state import sha256_file, atomic_write_text
from . import tiles

COLS = ["ra", "dec", "g", "r", "i", "eg", "er", "ei", "ext"]

class TapTransport:
    def __init__(self, url, timeout_s, retries, wait_s, allowed, sleep=time.sleep):
        self.url, self.timeout_s, self.retries, self.wait_s = url, timeout_s, retries, wait_s
        self.allowed, self.sleep = allowed, sleep
    def __call__(self, adql):
        if not self.allowed:
            raise ConfigError("downloads are disabled (need network.allow_download AND --allow-download)")
        data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql)).encode()
        last = None
        for _ in range(self.retries):
            try:
                with urllib.request.urlopen(self.url, data=data, timeout=self.timeout_s) as resp:
                    return resp.read().decode()
            except Exception as e:      # HTTP 401/403 are refusals: report, do not work around
                if getattr(e, "code", None) in (401, 403):
                    raise AccessRefused(f"access refused by server ({e.code}); not retrying") from e
                last = e; self.sleep(self.wait_s)
        raise FetchError(f"server failure after {self.retries} tries: {last}")

def _csv(text, first):
    if not text.startswith(first):
        raise FetchError("unexpected reply: " + text[:200])
    return pd.read_csv(io.StringIO(text))

def enclosing_circle(tile, nside=tiles.NSIDE, margin_deg=0.05):
    ra, dec = tiles.center(tile, nside)
    v = hp.boundaries(nside, int(tile), step=32)
    c = hp.ang2vec(ra, dec, lonlat=True)
    rad = np.degrees(np.arccos(np.clip(c @ v, -1, 1))).max() + margin_deg
    return ra, dec, float(rad)

def star_query(scfg, gmax):
    """returns (select list, table, non-geometric WHERE clause)"""
    m = lambda b: f"psf_mag_aper_8_{b}_corrected AS {b}, psf_mag_err_aper_8_{b} AS e{b}"
    lo, hi = scfg["ugali_ext"]; ext = scfg["ext_column"]
    where = f"flags_gold=0 AND {ext} BETWEEN {lo} AND {hi} AND psf_mag_aper_8_g_corrected<{gmax}"
    return f"ra,dec,{m('g')},{m('r')},{m('i')},{ext} AS ext", scfg["table"], where


def fetch_region(transport, select, table, ra, dec, radius_deg, extra_where, strips):
    geom = f"q3c_radial_query(ra,dec,{ra:.6f},{dec:.6f},{radius_deg:.6f})='t'"
    lo, hi = max(dec - radius_deg - 1e-3, -90.0), min(dec + radius_deg + 1e-3, 90.0)
    edges = np.linspace(lo, hi, strips + 1)
    parts = []
    for k, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        upper = "<=" if k == strips - 1 else "<"
        where = " AND ".join(x for x in (geom, extra_where, f"dec>={a:.8f}", f"dec{upper}{b:.8f}") if x)
        n = int(_csv(transport(f"SELECT COUNT(*) AS n FROM {table} WHERE {where}"), "n")["n"].iloc[0])
        if n == 0:
            continue
        d = _csv(transport(f"SELECT {select} FROM {table} WHERE {where}"), select.split(",")[0].strip())
        if len(d) != n:
            raise IncompleteDownload(f"strip {k}: got {len(d)} rows, server counts {n}")
        parts.append(d)
    return pd.concat(parts, ignore_index=True) if parts else None

class TileStore:
    """cache: <root>/<survey>/<tile>.npz + .json sidecar (rows, sha256, query)"""
    def __init__(self, root, survey, cfg, transport):
        self.root = Path(root) / survey; self.survey = survey; self.cfg = cfg; self.transport = transport
    def _paths(self, tile):
        return self.root / f"{tile}.npz", self.root / f"{tile}.json"
    def get(self, tile):
        f, side = self._paths(tile)
        if f.exists() and side.exists():
            meta = json.loads(side.read_text())
            if sha256_file(f) != meta["sha256"]:
                raise FetchError(f"cache checksum mismatch for tile {tile}")
            with np.load(f, allow_pickle=False) as z:
                return pd.DataFrame({c: z[c] for c in meta["columns"]})
        scfg = self.cfg["surveys"][self.survey]
        sel, table, extra = star_query(scfg, self.cfg["query"]["gmax"])
        ra, dec, rad = enclosing_circle(tile)
        d = fetch_region(self.transport, sel, table, ra, dec, rad, extra, self.cfg["network"]["strips"])
        if d is None:
            d = pd.DataFrame({c: np.array([], dtype=float) for c in COLS})
        d = d[tiles.tile_of(d.ra.values.astype(float), d.dec.values.astype(float)) == tile] if len(d) else d
        d = d.apply(pd.to_numeric, errors="coerce").dropna(subset=["ra", "dec", "g", "r", "i"])
        d = d.sort_values(["ra", "dec", "g"], kind="mergesort").reset_index(drop=True)
        self._save(f, side, d, dict(query=f"{sel} FROM {table} WHERE {extra}", circle=[ra, dec, rad]))
        return d
    def _save(self, f, side, d, extra_meta):
        f.parent.mkdir(parents=True, exist_ok=True)
        tmp = f.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, **{c: d[c].to_numpy() for c in d.columns})
        tmp.replace(f)
        atomic_write_text(side, json.dumps(dict(rows=len(d), columns=list(d.columns), sha256=sha256_file(f), **extra_meta)))
    def get_many(self, tile_list):
        parts = [self.get(t) for t in sorted(set(tile_list))]
        parts = [p for p in parts if len(p)]
        if not parts:
            return pd.DataFrame({c: np.array([], dtype=float) for c in COLS})
        return pd.concat(parts, ignore_index=True)

def cone(d, ra, dec, radius_deg):
    return d[tiles.sep_arcmin(ra, dec, d.ra.values, d.dec.values) <= radius_deg * 60].reset_index(drop=True)
