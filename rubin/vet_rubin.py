"""Rubin candidate vetting on full dp2.Object (no star/galaxy pre-cut): star vs galaxy excess, radial profile, colour of excess,
magnitude distribution, extendedness distribution. Positive control: Aquarius II."""
import os, sys, pyvo
sys.path.insert(0, 'rubin'); from cmdconc import zcmd
import os, requests, numpy as np, pandas as pd
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
C = pd.read_csv(sys.argv[1]); OUT = None; J, NJ = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1); C = C.iloc[J::NJ]; rows = []; OUT = sys.argv[4] if len(sys.argv) > 4 else f"rubin/vet_out_{J}.csv"
def mag(f): return 31.4 - 2.5 * np.log10(f.where(f > 0))
for _, c in C.iterrows():
    rw = float(c.rw); R1 = max(5 * rw, 15) / 60
    q = (f"SELECT coord_ra, coord_dec, g_psfFlux, r_psfFlux, i_psfFlux, refExtendedness, r_extendedness, ebv, g_pixelFlags_edge, r_pixelFlags_saturatedCenter "
         f"FROM dp2.Object WHERE CONTAINS(POINT('ICRS',coord_ra,coord_dec),CIRCLE('ICRS',{c.ra},{c.dec},{R1}))=1")
    import time
    for k in range(40):
        try:
            job = tap.submit_job(q, maxrec=3000000); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=1800)
            d = job.fetch_result().to_table().to_pandas(); job.delete(); break
        except Exception as e: print("retry", k, str(e)[:100], flush=True); time.sleep(min(60 * (k + 1), 600))
    else: continue
    g = mag(d.g_psfFlux) - 3.237 * d.ebv; r = mag(d.r_psfFlux) - 2.176 * d.ebv; i = mag(d.i_psfFlux) - 1.595 * d.ebv
    pt = (d.refExtendedness < 0.5) | (d.refExtendedness.isna() & (d.r_extendedness < 0.5)); ext = ~pt & d.refExtendedness.notna()
    x = (d.coord_ra - c.ra) * np.cos(np.radians(c.dec)) * 60; y = (d.coord_dec - c.dec) * 60; Rr = np.hypot(x, y)
    W = Rr < rw; B = Rr > 3 * rw; f = rw ** 2 / ((R1 * 60) ** 2 - (3 * rw) ** 2)
    def ex(sel): n = int((W & sel).sum()); m = (B & sel).sum() * f; return n, round(m, 1), round((n - m) / np.sqrt(max(m, 1)), 2)
    o = dict(name=c["name"], ra=c.ra, dec=c.dec, rw=rw, N=len(d))
    ok = g.notna() & (g < 25.8)
    o["star"] = ex(pt & ok); o["gal"] = ex(ext & ok); o["all"] = ex(ok)
    o["star_blue_0.0_0.6"] = ex(pt & ok & (g - r).between(0.0, 0.6)); o["star_red_0.6_1.6"] = ex(pt & ok & (g - r).between(0.6, 1.6))
    for a, b in ((18, 22), (22, 23.5), (23.5, 24.5), (24.5, 25.8)): o[f"star_g{a}-{b}"] = ex(pt & g.between(a, b))
    o["prof"] = [round(((Rr >= a) & (Rr < a + rw / 2) & pt & ok).sum() / (np.pi * ((a + rw / 2) ** 2 - a ** 2)), 2) for a in np.arange(0, 3 * rw, rw / 2)]
    o["debv"] = round(float(d.ebv[W].median() - d.ebv[B].median()), 4); o["ebv"] = round(float(d.ebv[W].median()), 3)
    o["bg"] = round((B & pt & ok).sum() / (np.pi * ((R1 * 60) ** 2 - (3 * rw) ** 2)), 2)
    o["refExt_med_window_pt"] = round(float(d.refExtendedness[W & pt & ok].median()), 3) if (W & pt & ok).any() else None
    o["edge_frac_win_ring"] = (round(float(d.g_pixelFlags_edge[W].mean()), 3), round(float(d.g_pixelFlags_edge[B].mean()), 3))
    w = d[W & pt & ok]; o["excess_gr_med"] = round(float((g - r)[W & pt & ok].median() - (g - r)[B & pt & ok].median()), 3)
    sel = pt & ok & (g - r).between(-0.5, 1.75)
    try:
        st, zc, nm = zcmd(x[sel].values, y[sel].values, g[sel].values, (g - r)[sel].values, rw, 3 * rw, R1 * 60)
        o["cmd_stat"], o["z_cmd"], o["cmd_null"] = round(st, 2), round(zc, 2), round(nm, 2)
    except Exception as e: o["z_cmd"] = None
    print(o, flush=True); rows.append(o); pd.DataFrame(rows).to_csv(OUT, index=False)
pd.DataFrame(rows).to_csv(f"rubin/vet_out_{J}.csv", index=False)
