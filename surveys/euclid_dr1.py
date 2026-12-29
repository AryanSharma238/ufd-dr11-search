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
CAP = 50000   # anonymous TAP silently truncates results at this many rows
def _rows(where, lo, hi):
    """All rows with lo <= dec < hi; a result that hits the cap is split in two and re-queried."""
    d = _q(f"""SELECT right_ascension AS ra, declination AS dec, flux_vis_psf AS fv, fluxerr_vis_psf AS ev,
      flux_y_templfit AS fy, flux_j_templfit AS fj, mumax_minus_mag AS mm FROM dr1.mer_catalogue_wide_survey
      WHERE {where} AND declination >= {lo:.7f} AND declination < {hi:.7f}""")
    if len(d) < CAP: return d
    if hi - lo < 1e-3: raise RuntimeError("TAP row cap hit in a strip too thin to split: tile left unscanned")
    mid = (lo + hi) / 2
    return pd.concat([_rows(where, lo, mid), _rows(where, mid, hi)], ignore_index=True)
def cone(ra, dec, r):
    # the magnitude, S/N and locus cuts below are repeated in SQL so that fewer rows are fetched
    where = (f"CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {r:.4f})) = 1 "
             "AND mumax_minus_mag < -2.85 AND spurious_flag = 0 AND flux_vis_psf > 0.275 AND fluxerr_vis_psf < 0.19 * flux_vis_psf")
    d = _rows(where, max(dec - r - 0.01, -90), min(dec + r + 0.01, 90.001))
    if len(d) == 0: return None
    d = d.apply(pd.to_numeric, errors="coerce")   # an empty half of a split query turns columns into objects
    mag = lambda f: 23.9 - 2.5 * np.log10(np.where(f > 0, f, np.nan))
    v, y, j = mag(d.fv), mag(d.fy), mag(d.fj)
    out = pd.DataFrame(dict(ra=d.ra, dec=d.dec, m1=v, m2=y, m3=j, e1=1.0857 * d.ev / d.fv))
    # stellar locus in mumax-mag (sharp VIS PSF): tighten toward the faint end, stop at VIS 25.3
    keep = (out.m1 < 25.3) & (out.e1 < 0.2) & ((out.m1 < 24.5) | (d.mm.values < -2.95))
    return out[keep]
