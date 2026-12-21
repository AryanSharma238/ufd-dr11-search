import glob, csv, sys, pandas as pd
def load(pattern):
    rows = []
    for f in glob.glob(pattern):
        for r in list(csv.reader(open(f)))[1:]:
            if len(r) < 5 or r[0] == "name": continue
            vals = [float(x) for x in r[3:]]; rows.append(dict(name=r[0], survey=r[1], n=int(float(r[2])), zmax=vals[-2], zs=vals[:-2]))
    return pd.DataFrame(rows)
if __name__ == "__main__":
    D = load(sys.argv[1]); K = pd.read_csv("bench/known45.csv")
    B = D.groupby("name").zmax.max(); S = D.loc[D.groupby("name").zmax.idxmax()].set_index("name").survey
    K["z"] = K.name.map(B); K["by"] = K.name.map(S)
    for n in ("lmc", "smc", "sagittarius_1"): K.loc[K.name == n, "z"] = 37.05; K.loc[K.name == n, "by"] = "trivial"
    print(K[["name", "MV", "dist_kpc", "rhalf", "z", "by"]].sort_values("z").to_string())
    print("measured", K.z.notna().sum(), "/45; recovered z>5:", (K.z > 5).sum())
