"""Satellites of Local Group dwarfs (NGC 6822 0.5 Mpc, IC 1613 0.76 Mpc, Sextans B 1.4 Mpc) in Rubin EDP2.
At these distances a satellite's RGB is i ~ 22-25.6 (TRGB M_I ~ -4: i_TRGB ~ 19.5/20.4/21.7) - fainter than the main search's g<25.8 cut.
Template-free: density maps of faint point sources split into colour slices (r-i), smoothed at 1' and 2'; background = 12' median.
The host itself must light up (positive control). usage: lg_hosts.py HOST J NJ"""
import os, sys, time, json, numpy as np, pandas as pd, pyvo, requests
from scipy.ndimage import gaussian_filter, median_filter
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]; tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
HOSTS = {"NGC6822": (296.236, -14.789, 2.5), "IC1613": (16.199, 2.118, 2.5), "SextansB": (150.0, 5.333, 1.5)}
host, J, NJ = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); ra0, de0, R = HOSTS[host]
cones = [(ra0 + dx / np.cos(np.radians(de0)), de0 + dy) for dx in np.arange(-R, R + 0.01, 0.55) for dy in np.arange(-R, R + 0.01, 0.55) if np.hypot(dx, dy) <= R + 0.2]
os.makedirs(f"rubin/lg_{host}", exist_ok=True); FI = 10 ** ((31.4 - 25.6) / 2.5)
for k, (ra, de) in enumerate(cones):
    if k % NJ != J: continue
    out = f"rubin/lg_{host}/cone_{k}.parquet"
    if os.path.exists(out): continue
    q = (f"SELECT coord_ra, coord_dec, g_psfFlux, r_psfFlux, i_psfFlux, refExtendedness, r_extendedness, ebv FROM dp2.Object "
         f"WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{ra:.5f},{de:.5f},0.40))=1 AND i_psfFlux > {FI:.2f} "
         f"AND (refExtendedness < 0.5 OR (refExtendedness IS NULL AND r_extendedness < 0.5))")
    for t in range(30):
        try:
            job = tap.submit_job(q, maxrec=5000000); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=2400)
            d = job.fetch_result().to_table().to_pandas(); job.delete(); break
        except Exception as e: print("retry", t, str(e)[:100], flush=True); time.sleep(min(60 * (t + 1), 600))
    else: continue
    m = lambda f: 31.4 - 2.5 * np.log10(f.where(f > 0))
    pd.DataFrame(dict(ra=d.coord_ra, dec=d.coord_dec, g=m(d.g_psfFlux) - 3.237 * d.ebv, r=m(d.r_psfFlux) - 2.176 * d.ebv, i=m(d.i_psfFlux) - 1.595 * d.ebv)).astype("float32").to_parquet(out)
    print(host, k, len(d), flush=True)
