"""Fetch Gaia DR3 RR Lyrae with positions and proper motions.
Order: CDS VizieR TAP (I/358/vrrlyr joined to I/355/gaiadr3), then NOIRLab (gaia_dr3.vari_rrlyrae x gaia_source). -> rrl/gaia_rrl.csv.gz"""
import pyvo, pandas as pd, sys
tries = [
 ("https://tapvizier.cds.unistra.fr/TAPVizieR/tap", '''SELECT r."Source" AS source_id, g."RA_ICRS" AS ra, g."DE_ICRS" AS dec, g."pmRA" AS pmra, g."pmDE" AS pmdec,
   g."e_pmRA" AS pmra_error, g."e_pmDE" AS pmdec_error, g."Plx" AS parallax, g."e_Plx" AS parallax_error, g."RUWE" AS ruwe,
   g."Gmag" AS phot_g_mean_mag, g."BP-RP" AS bp_rp, r."PF" AS pf, r."P1O" AS p1_o, r."Cl" AS best_classification,
   r."Gmag" AS int_average_g, r."[M/H]" AS metallicity, r."AG" AS g_absorption
   FROM "I/358/vrrlyr" AS r JOIN "I/355/gaiadr3" AS g ON r."Source" = g."Source"'''),
 ("https://datalab.noirlab.edu/tap", '''SELECT r.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.ruwe,
   g.phot_g_mean_mag, g.bp_rp, r.pf, r.p1_o, r.best_classification, r.int_average_g, r.metallicity, r.g_absorption
   FROM gaia_dr3.vari_rrlyrae AS r JOIN gaia_dr3.gaia_source AS g ON r.source_id = g.source_id''')]
for url, q in tries:
    try:
        print("trying", url, flush=True)
        job = pyvo.dal.TAPService(url).submit_job(q, maxrec=400000); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=2400)
        print("phase", job.phase, flush=True); job.raise_if_error()
        t = job.fetch_result().to_table().to_pandas(); print("rows", len(t), "from", url)
        if len(t) > 100000:
            t.to_csv("rrl/gaia_rrl.csv.gz", index=False, compression="gzip"); sys.exit(0)
    except Exception as e: print("failed", url, type(e).__name__, str(e)[:300], flush=True)
sys.exit(1)
