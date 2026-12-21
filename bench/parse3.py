import glob, json, sys, pandas as pd
rows = []
for f in glob.glob(sys.argv[1]):
    for l in open(f):
        if l.strip(): rows.append(json.loads(l))
D = pd.DataFrame(rows); K = pd.read_csv("bench/known45.csv")
zc = [c for c in D.columns if c.startswith("z") and not c.startswith("zd") and c != "zmax"]; zd = [c for c in D.columns if c.startswith("zd")]
D["zc"] = D[zc].max(1); D["zden"] = D[zd].max(1) if zd else 0
G = D.groupby("name").agg(z=("zmax", "max"), zc=("zc", "max"), zden=("zden", "max"))
K = K.join(G, on="name")
for n in ("lmc", "smc", "sagittarius_1"): K.loc[K.name == n, "z"] = 99
print(K[["name", "MV", "dist_kpc", "rhalf", "z", "zc", "zden"]].sort_values("z").round(2).to_string())
print("measured", K.z.notna().sum(), "/45; z>5:", (K.z > 5).sum())
