"""Gaia DR4 adapter for the template-free CWoLa scan, with proper motions as extra classifier features.
X = [G, BP-RP, 0, pmra, pmdec]. Foreground removed by parallax (keep stars consistent with distance > ~10 kpc).
Aimed at nearby / diffuse satellites (Antlia-2-like) that photometric-only searches miss."""
import time, io, numpy as np, pandas as pd, requests
URL = "https://gea.esac.esa.int/tap-server/tap"
SCALES = [(4, 4, 8, 16), (8, 8, 16, 32), (15, 15, 30, 60), (30, 30, 60, 120)]   # step, window, ring in, ring out (arcmin)
EXTRA = ["pmra_c", "pmdec_c"]
def _q(adql):
    for k in range(30):
        try:
            r = requests.post(URL + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=adql), timeout=120, allow_redirects=False)
            loc = r.headers["Location"]
            for _ in range(400):
                ph = requests.get(loc + "/phase", timeout=60).text.strip()
                if ph in ("COMPLETED", "ERROR", "ABORTED"): break
                time.sleep(3)
            if ph != "COMPLETED": raise RuntimeError(ph)
            return pd.read_csv(io.StringIO(requests.get(loc + "/results/result", timeout=300).text))
        except Exception as e:
            print("gaia retry", k, str(e)[:120], flush=True); time.sleep(min(30 * (k + 1), 300))
    raise RuntimeError("Gaia TAP unavailable: tile left unscanned")
def cone(ra, dec, r):
    d = _q(f"""SELECT ra, dec, phot_g_mean_mag AS g, phot_bp_mean_mag - phot_rp_mean_mag AS bprp, phot_g_mean_flux_over_error AS snr,
      parallax, parallax_error, pmra, pmdec, ruwe FROM gaiadr4.gaia_source
      WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {r:.4f})) = 1
      AND phot_g_mean_mag < 21 AND pmra IS NOT NULL AND ruwe < 1.4""")
    if len(d) == 0: return None
    d = d[(d.parallax - 3 * d.parallax_error < 0.1) & d.bprp.between(-0.5, 2.5)]          # drop clear foreground
    pm = np.c_[d.pmra, d.pmdec].clip(-15, 15)
    return pd.DataFrame(dict(ra=d.ra, dec=d.dec, m1=d.g, m2=d.g - d.bprp, m3=d.g - d.bprp, e1=1.0857 / d.snr.clip(1),
                             pmra_c=pm[:, 0], pmdec_c=pm[:, 1]))
