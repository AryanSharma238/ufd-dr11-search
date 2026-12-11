"""Rubin EDP2 (dp2.Object) adapter. Extinction-corrected PSF mags in g,r,i; point sources by refExtendedness.
Needs RSP_TOKEN (GitHub secret). Fluxes are nJy: m = 31.4 - 2.5 log10(f)."""
import os, time, numpy as np, pandas as pd, pyvo, requests
_s = requests.Session(); _s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
_tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=_s)
RCOEF = {"g": 3.237, "r": 2.176, "i": 1.595}      # A_band / E(B-V) for LSST filters (Schlafly & Finkbeiner 2011 scaling)
FMIN = 10 ** ((31.4 - 25.8) / 2.5)                # g < 25.8
SCALES = [(2, 1, 2, 5), (2, 2, 4, 8), (4, 4, 8, 16), (8, 8, 16, 32)]   # Rubin depth: add a 1' window for compact, distant dwarfs
def cone(ra, dec, r):
    q = (f"SELECT coord_ra, coord_dec, g_psfFlux, g_psfFluxErr, r_psfFlux, i_psfFlux, refExtendedness, r_extendedness, ebv FROM dp2.Object "
         f"WHERE CONTAINS(POINT('ICRS', coord_ra, coord_dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {r:.4f})) = 1 "
         f"AND (refExtendedness < 0.5 OR (refExtendedness IS NULL AND r_extendedness < 0.5)) AND g_psfFlux > {FMIN:.2f} AND r_psfFlux > 0")
    for k in range(40):
        try:
            job = _tap.submit_job(q); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3000)
            if job.phase != "COMPLETED": raise RuntimeError(job.phase)
            d = job.fetch_result().to_table().to_pandas(); job.delete(); break
        except Exception as e:
            print("tap retry", k, str(e)[:120], flush=True); time.sleep(min(60 * (k + 1), 600))
    else: raise RuntimeError("Rubin TAP unavailable: tile left unscanned")   # never record a failed tile as empty
    if len(d) == 0: return None
    m = {b: 31.4 - 2.5 * np.log10(d[f"{b}_psfFlux"].where(d[f"{b}_psfFlux"] > 0)) - RCOEF[b] * d.ebv for b in "gri"}   # i may be missing: NaN is handled by the classifier
    out = pd.DataFrame(dict(ra=d.coord_ra, dec=d.coord_dec, m1=m["g"], m2=m["r"], m3=m["i"], e1=1.0857 * d.g_psfFluxErr / d.g_psfFlux))
    return out[np.isfinite(out.m1 + out.m2) & (out.e1 < 0.2)]
