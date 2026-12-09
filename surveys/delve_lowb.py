"""DELVE DR3 low-Galactic-latitude adapter (10 < |b| < 20). Extinction-corrected PSF mags; star/galaxy by spread_model."""
import datalab as D
cone = D.make("delve_dr3.coadd_objects",
              "ra,dec,psf_mag_aper_8_g_corrected AS g,psf_mag_aper_8_r_corrected AS r,psf_mag_aper_8_i_corrected AS i,psf_mag_err_aper_8_g AS ge,spread_model_r AS sm,spreaderr_model_r AS sme",
              lambda d: (d.sm + 3 * d.sme < 0.005) & (d.g < 24.5) & (d.g > 16) & (d.r < 50) & (d.i < 50),
              ("g", "r", "i"), "ge")
SCALES = [(2, 2, 4, 8), (4, 4, 8, 16), (8, 8, 16, 32)]
