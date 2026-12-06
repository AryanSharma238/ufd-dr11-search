"""Euclid DR1 wide adapter (IRSA TAP). m1=VIS (PSF fit), m2=Y, m3=H (template fit), AB, approx. de-reddened."""
import subprocess, io, numpy as np, pandas as pd
URL = "https://irsa.ipac.caltech.edu/TAP/sync"; T = "euclid_dr1_mer_catalogue_wide_survey"
K = {"vis": 2.4, "y": 1.06, "h": 0.52}   # approx A_band / E(B-V)
def cone(ra, dec, r):
    q = (f"SELECT ra, dec, flux_vis_psf, fluxerr_vis_psf, flux_y_templfit, flux_h_templfit, gal_ebv, det_quality_flag "
         f"FROM {T} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.5f},{dec:.5f},{r}))=1 "
         f"AND point_like_prob > 0.5 AND spurious_flag = 0 AND flux_vis_psf > 0 AND flux_y_templfit > 0 AND flux_h_templfit > 0")
    for _ in range(4):
        o = subprocess.run(["curl", "-s", "-m", "900", URL, "--data-urlencode", f"QUERY={q}", "--data-urlencode", "FORMAT=csv",
                            "--data-urlencode", "MAXREC=5000000"], capture_output=True, text=True).stdout
        if o.startswith("ra"): break
    else: raise RuntimeError("TAP failed: " + o[:200])
    d = pd.read_csv(io.StringIO(o))
    if len(d) == 0: return None
    e = d.gal_ebv.fillna(0)
    d["m1"] = -2.5 * np.log10(d.flux_vis_psf) + 23.9 - K["vis"] * e
    d["m2"] = -2.5 * np.log10(d.flux_y_templfit) + 23.9 - K["y"] * e
    d["m3"] = -2.5 * np.log10(d.flux_h_templfit) + 23.9 - K["h"] * e
    d["e1"] = 1.0857 * d.fluxerr_vis_psf / d.flux_vis_psf
    d = d[(d.det_quality_flag == 0) & (d.e1 < 0.2) & np.isfinite(d.m1 + d.m2 + d.m3)]
    return d[["ra", "dec", "m1", "m2", "m3", "e1"]]
