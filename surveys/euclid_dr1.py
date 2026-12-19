"""Euclid DR1 (wide) adapter for the template-free CWoLa scan.
Point sources by the VIS mumax-minus-mag stellar locus (separable to VIS~25.3); features VIS, VIS-Y, Y-J (NaN where NIR undetected; HistGradientBoosting handles NaN)."""
import io, time, numpy as np, pandas as pd, requests
URL = "https://eas.esac.esa.int/tap-server/tap"
SCALES = [(1, 0.5, 1, 2.5), (2, 1, 2, 5), (2, 2, 4, 8), (4, 4, 8, 16)]
def _q(adql):
    for k in range(30):
        try:
            r = requests.post(URL + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=adql), timeout=120, allow_redirects=False)
            loc = r.headers["Location"]
            for _ in range(600):
                ph = requests.get(loc + "/phase", timeout=60).text.strip()
                if ph in ("COMPLETED", "ERROR", "ABORTED"): break
                time.sleep(3)
            if ph != "COMPLETED": raise RuntimeError(ph)
            return pd.read_csv(io.StringIO(requests.get(loc + "/results/result", timeout=600).text))
        except Exception as e:
            print("euclid retry", k, str(e)[:120], flush=True); time.sleep(min(30 * (k + 1), 300))
    raise RuntimeError("Euclid TAP unavailable: tile left unscanned")
def cone(ra, dec, r):
    d = _q(f"""SELECT right_ascension AS ra, declination AS dec, flux_vis_psf AS fv, fluxerr_vis_psf AS ev,
      flux_y_templfit AS fy, flux_j_templfit AS fj, mumax_minus_mag AS mm FROM dr1.mer_catalogue_wide_survey
      WHERE CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {r:.4f})) = 1
      AND mumax_minus_mag < -2.85 AND spurious_flag = 0 AND flux_vis_psf > 0.0912""")      # VIS < 26.5
    if len(d) == 0: return None
    mag = lambda f: 23.9 - 2.5 * np.log10(np.where(f > 0, f, np.nan))
    v, y, j = mag(d.fv), mag(d.fy), mag(d.fj)
    out = pd.DataFrame(dict(ra=d.ra, dec=d.dec, m1=v, m2=y, m3=j, e1=1.0857 * d.ev / d.fv))
    # stellar locus in mumax-mag (sharp VIS PSF): tighten toward the faint end, stop at VIS 25.3
    keep = (out.m1 < 25.3) & (out.e1 < 0.2) & ((out.m1 < 24.5) | (d.mm.values < -2.95))
    return out[keep]
