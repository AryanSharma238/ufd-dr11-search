import glob, json, pandas as pd
def L(p): return pd.DataFrame([json.loads(l) for f in glob.glob(p) for l in open(f) if l.strip()])
v3, v4 = L("/tmp/b3/*.jsonl"), L("/tmp/b4/*.jsonl")
dr = v3.survey.str.startswith("dr11")
key4 = set(zip(v4.name, v4.survey)) if len(v4) else set()
D = pd.concat([v3[~(dr & v3.apply(lambda r: (r["name"], r.survey) in key4, axis=1))], v4], ignore_index=True)
zc = [c for c in D.columns if c.startswith("z") and c != "zmax"]
def best(g):
    i = g.zmax.idxmax(); r = g.loc[i]; sc = max(((c, r[c]) for c in zc if pd.notna(r[c])), key=lambda t: t[1])[0]
    return pd.Series(dict(z=r.zmax, survey=r.survey, scale=sc))
B = D.groupby("name").apply(best); K = pd.read_csv("bench/known45.csv").join(B, on="name")
for n in ("lmc", "smc", "sagittarius_1"): K.loc[K.name == n, ["z", "survey"]] = [99, "trivial"]
print(K[["name", "MV", "dist_kpc", "rhalf", "z", "survey", "scale"]].sort_values("z").to_string())
print("z>5:", (K.z > 5).sum(), "/45   measured", K.z.notna().sum())
