import os, json, pyvo, requests, healpy as hp, numpy as np
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
rem = json.load(open("rubin/remaining_tiles.json")); rng = np.random.default_rng(1)
for t in list(rng.choice(rem, 20, replace=False)):
    ra, de = hp.pix2ang(32, int(t), lonlat=True)
    q = "SELECT COUNT(*) AS n, " + ", ".join(f"SUM(CASE WHEN {b}_psfFlux>0 THEN 1 ELSE 0 END) AS {b}" for b in "ugrizy") + f" FROM dp2.Object WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{ra},{de},0.5))=1"
    try: r = tap.search(q).to_table()[0]; print(t, round(ra,2), round(de,2), dict(zip(r.colnames, [int(x) for x in r])), flush=True)
    except Exception as e: print(t, "err", repr(e)[:200], flush=True)
