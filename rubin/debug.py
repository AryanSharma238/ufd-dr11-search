import os, sys, pyvo, requests, healpy as hp
sys.path.insert(0, "surveys"); sys.path.insert(0, ".")
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
for t in [10053, 6472, 5573, 4423, 10796, 9878]:
    ra, de = hp.pix2ang(32, t, lonlat=True)
    n = tap.search(f"SELECT COUNT(*) AS n FROM dp2.Object WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{ra},{de},1.0))=1").to_table()[0][0]
    n2 = tap.search(f"SELECT COUNT(*) AS n FROM dp2.Object WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{ra},{de},1.0))=1 AND g_psfFlux>0").to_table()[0][0]
    print(t, round(ra,2), round(de,2), "objects 1deg:", n, "with g>0:", n2, flush=True)
    try:
        import importlib; A = importlib.import_module("rubin_dp2"); d = A.cone(ra, de, 1.95); print("   adapter cone:", None if d is None else len(d), flush=True)
    except Exception as e: print("   adapter error:", repr(e)[:300], flush=True)
