"""Fetch Gaia DR3 RR Lyrae (vari_rrlyrae joined to gaia_source) from the ESA archive (async TAP) -> rrl/gaia_rrl.csv.gz"""
from astroquery.gaia import Gaia
q = """SELECT r.source_id, g.ra, g.dec, g.l, g.b, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr,
g.parallax, g.parallax_error, g.ruwe, g.phot_g_mean_mag, g.bp_rp, r.pf, r.p1_o, r.best_classification,
r.int_average_g, r.metallicity, r.g_absorption, r.num_clean_epochs_g
FROM gaiadr3.vari_rrlyrae AS r JOIN gaiadr3.gaia_source AS g ON r.source_id = g.source_id"""
job = Gaia.launch_job_async(q); t = job.get_results().to_pandas()
t.to_csv("rrl/gaia_rrl.csv.gz", index=False, compression="gzip"); print("rows", len(t))
