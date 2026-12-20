import sys, numpy as np, pandas as pd; sys.path.insert(0, "surveys"); import dr11_cone as D
K = pd.read_csv("bench/known45.csv").set_index("name")
for nm in sys.argv[1:]:
    k = K.loc[nm]; d = D.cone(k.ra, k.dec, 1.0)
    np.savez(f"bench/cache/{nm}.npz", **{c: d[c].values for c in d.columns}); print(nm, len(d), flush=True)
