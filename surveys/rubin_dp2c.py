"""Rubin DP2 colour-adaptive adapter for tiles lacking g and/or r: uses the two (or three) best-populated bands present.
m1 = bluest chosen band, m2 = next, m3 = third (or NaN). Point sources by refExtendedness (or any band extendedness)."""
import os, time, numpy as np, pandas as pd, pyvo, requests
_s = requests.Session(); _s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
_tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=_s)
B = "ugrizy"
RCOEF = {"u": 4.145, "g": 3.237, "r": 2.176, "i": 1.595, "z": 1.217, "y": 1.058}
LIM = {"u": 25.0, "g": 25.8, "r": 25.6, "i": 25.0, "z": 24.3, "y": 23.3}
SCALES = [(2, 1, 2, 5), (2, 2, 4, 8), (4, 4, 8, 16), (8, 8, 16, 32)]
def cone(ra, dec, r):
    cols = ", ".join(f"{b}_psfFlux, {b}_psfFluxErr, {b}_extendedness" for b in B)
    q = (f"SELECT coord_ra, coord_dec, {cols}, refExtendedness, ebv FROM dp2.Object "
         f"WHERE CONTAINS(POINT('ICRS', coord_ra, coord_dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {r:.4f})) = 1")
    for k in range(40):
        try:
            job = _tap.submit_job(q); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3000)
            if job.phase != "COMPLETED": raise RuntimeError(job.phase)
            d = job.fetch_result().to_table().to_pandas(); job.delete(); break
        except Exception as e:
            print("tap retry", k, str(e)[:120], flush=True); time.sleep(min(60 * (k + 1), 600))
    else: raise RuntimeError("Rubin TAP unavailable: tile left unscanned")
    if len(d) == 0: return None
    ext = d.refExtendedness.copy()
    for b in B: ext = ext.fillna(d[f"{b}_extendedness"])
    d = d[ext < 0.5]
    mag = {b: 31.4 - 2.5 * np.log10(d[f"{b}_psfFlux"].where(d[f"{b}_psfFlux"] > 0)) - RCOEF[b] * d.ebv for b in B}
    good = {b: (mag[b] < LIM[b]) & (1.0857 * d[f"{b}_psfFluxErr"] / d[f"{b}_psfFlux"] < 0.2) for b in B}
    cnt = {b: int(good[b].sum()) for b in B}
    use = sorted([b for b in B if cnt[b] > 0.3 * max(cnt.values()) and cnt[b] > 300], key=B.index)[:3]
    print("bands", cnt, "use", use, flush=True)
    if len(use) < 2: return None
    m3 = mag[use[2]] if len(use) > 2 else pd.Series(np.nan, index=d.index)
    out = pd.DataFrame(dict(ra=d.coord_ra, dec=d.coord_dec, m1=mag[use[0]], m2=mag[use[1]], m3=m3, e1=1.0857 * d[f"{use[0]}_psfFluxErr"] / d[f"{use[0]}_psfFlux"]))
    return out[good[use[0]] & good[use[1]]]
