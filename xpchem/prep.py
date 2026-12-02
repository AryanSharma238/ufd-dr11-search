"""Stream Andrae+2023 vetted RGB table (Zenodo 7945154 table_2) and keep metal-poor giants."""
import pandas as pd, sys, numpy as np
src = sys.argv[1]; out = sys.argv[2]; cut = float(sys.argv[3]) if len(sys.argv) > 3 else -1.5
parts = []; n = 0
for i, ch in enumerate(pd.read_csv(src, chunksize=2_000_000)):
    if i == 0: print("COLUMNS:", list(ch.columns), flush=True)
    mh = [c for c in ch.columns if c.startswith("mh")][0]
    n += len(ch); m = ch[mh] < cut
    if 'logg_xgboost' in ch: m &= ch.logg_xgboost < 3.5   # giants only
    keep = [c for c in ('source_id','ra','dec','l','b','parallax','parallax_error','pmra','pmdec','phot_g_mean_mag',mh,'logg_xgboost') if c in ch]
    parts.append(ch.loc[m, keep])
df = pd.concat(parts)
if 'ra' not in df:   # Gaia source_id encodes HEALPix level-12 (nested) position, ~0.9 arcmin
    import healpy as hp
    df['ra'], df['dec'] = hp.pix2ang(4096, (df.source_id.values // 34359738368).astype(np.int64), nest=True, lonlat=True)
df.to_parquet(out)
print(f"rows scanned {n}, kept {len(df)} with {mh}<{cut}")
