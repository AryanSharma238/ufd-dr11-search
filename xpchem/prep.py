"""Stream Andrae+2023 vetted RGB table (Zenodo 7945154 table_2) and keep metal-poor giants."""
import pandas as pd, sys, numpy as np
src = sys.argv[1]; out = sys.argv[2]; cut = float(sys.argv[3]) if len(sys.argv) > 3 else -1.5
parts = []; n = 0
for i, ch in enumerate(pd.read_csv(src, chunksize=2_000_000)):
    if i == 0: print("COLUMNS:", list(ch.columns), flush=True)
    mh = [c for c in ch.columns if c.startswith("mh")][0]
    n += len(ch); parts.append(ch[ch[mh] < cut])
df = pd.concat(parts); df.to_parquet(out)
print(f"rows scanned {n}, kept {len(df)} with {mh}<{cut}")
