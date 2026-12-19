"""Depth-artifact test: median VIS PSF S/N-based error at fixed mag (23-24.5) inside the window vs the ring.
Low-exposure mosaic edges inflate errors and spawn noise 'stars'."""
import sys; sys.path.insert(0, "surveys"); import euclid_dr1 as E, numpy as np, pandas as pd
V = pd.read_csv(sys.argv[1]); rows = []
for _, c in V.iterrows():
    rw = max(float(c.scale), 2.0); cd = np.cos(np.radians(c.dec))
    d = E._q(f"""SELECT right_ascension AS ra, declination AS dec, flux_vis_psf AS fv, fluxerr_vis_psf AS ev FROM dr1.mer_catalogue_wide_survey
      WHERE CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {c.ra:.5f}, {c.dec:.5f}, {4*rw/60:.4f})) = 1 AND spurious_flag = 0 AND flux_vis_psf > 0.0912""")
    v = 23.9 - 2.5 * np.log10(d.fv); e = 1.0857 * d.ev / d.fv; r = np.hypot((d.ra - c.ra) * cd, d.dec - c.dec) * 60
    m = (v > 23) & (v < 24.5); ew = np.median(e[m & (r < rw)]); er = np.median(e[m & (r > 2 * rw)])
    rows.append(dict(ra=c.ra, dec=c.dec, err_ratio=round(ew / er, 2))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
