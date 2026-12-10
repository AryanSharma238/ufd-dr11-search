import os, pyvo, requests, numpy as np, pandas as pd
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
for name, ra, de in [("PscII", 344.636458, 5.955544), ("AqrII", 338.4813, -9.3274)]:
    q = f"SELECT coord_ra, coord_dec, g_psfFlux, r_psfFlux, i_psfFlux, refExtendedness, g_extendedness, r_extendedness, ebv FROM dp2.Object WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{ra},{de},0.1))=1"
    d = tap.search(q, maxrec=1000000).to_table().to_pandas()
    g = 31.4 - 2.5 * np.log10(d.g_psfFlux.where(d.g_psfFlux > 0))
    print(name, "all objects within 6':", len(d), "| refExt NaN:", d.refExtendedness.isna().mean().round(3), "| refExt<0.5:", (d.refExtendedness < 0.5).mean().round(3),
          "| r_ext<0.5:", (d.r_extendedness < 0.5).mean().round(3), "| g finite:", g.notna().mean().round(3))
    print("  g mag percentiles 10/50/90/99:", np.nanpercentile(g, [10, 50, 90, 99]).round(2), " ebv", d.ebv.median())
    pt = (d.refExtendedness < 0.5) | (d.refExtendedness.isna() & (d.r_extendedness < 0.5))
    for lim in (24, 25, 26, 27): print(f"  point-like g<{lim}: {(pt & (g < lim)).sum()}   all g<{lim}: {(g < lim).sum()}")
    x = (d.coord_ra - ra) * np.cos(np.radians(de)) * 60; y = (d.coord_dec - de) * 60; R = np.hypot(x, y)
    for r0 in (0, 1, 2, 3, 4, 5): m = (R >= r0) & (R < r0 + 1); print(f"   r {r0}-{r0+1}': all {m.sum()/(np.pi*((r0+1)**2-r0**2)):.1f}/arcmin2  point g<26 {(m&pt&(g<26)).sum()/(np.pi*((r0+1)**2-r0**2)):.2f}")
