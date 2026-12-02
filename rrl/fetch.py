"""Fetch Gaia DR3 RR Lyrae with positions and proper motions.
Order: CDS VizieR TAP (I/358/vrrlyr joined to I/355/gaiadr3), then NOIRLab (gaia_dr3.vari_rrlyrae x gaia_source). -> rrl/gaia_rrl.csv.gz"""
import pyvo, pandas as pd, sys
tries = [
 ("https://gaia.ari.uni-heidelberg.de/tap", """SELECT r.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.ruwe,
   g.phot_g_mean_mag, g.bp_rp, r.pf, r.p1_o, r.best_classification, r.int_average_g, r.metallicity, r.g_absorption
   FROM gaiadr3.vari_rrlyrae AS r JOIN gaiadr3.gaia_source AS g ON r.source_id = g.source_id"""),
 ("https://dc.g-vo.org/tap", """SELECT r.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.ruwe,
   g.phot_g_mean_mag, g.bp_rp, r.pf, r.p1_o, r.best_classification, r.int_average_g, r.metallicity, r.g_absorption
   FROM gaia.dr3_vari_rrlyrae AS r JOIN gaia.dr3lite AS g ON r.source_id = g.source_id"""),
 ("https://tapvizier.cds.unistra.fr/TAPVizieR/tap", '''SELECT r."Source" AS source_id, g."RA_ICRS" AS ra, g."DE_ICRS" AS dec, g."pmRA" AS pmra, g."pmDE" AS pmdec,
   g."e_pmRA" AS pmra_error, g."e_pmDE" AS pmdec_error, g."Plx" AS parallax, g."e_Plx" AS parallax_error, g."RUWE" AS ruwe,
   g."Gmag" AS phot_g_mean_mag, g."BP-RP" AS bp_rp, r."PF" AS pf, r."P1O" AS p1_o, r."Cl" AS best_classification,
   r."Gmag" AS int_average_g, r."[M/H]" AS metallicity, r."AG" AS g_absorption
   FROM "I/358/vrrlyr" AS r JOIN "I/355/gaiadr3" AS g ON r."Source" = g."Source"'''),
 ("https://datalab.noirlab.edu/tap", '''SELECT r.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.ruwe,
   g.phot_g_mean_mag, g.bp_rp, r.pf, r.p1_o, r.best_classification, r.int_average_g, r.metallicity, r.g_absorption
   FROM gaia_dr3.vari_rrlyrae AS r JOIN gaia_dr3.gaia_source AS g ON r.source_id = g.source_id''')]
import os
ROUTE=os.environ.get('ROUTE','all')
for url, q in tries:
    if ROUTE!='all' and ROUTE not in url: continue
    try:
        print("trying", url, flush=True)
        job = pyvo.dal.TAPService(url).submit_job(q, maxrec=400000); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=900)
        print("phase", job.phase, flush=True); job.raise_if_error()
        t = job.fetch_result().to_table().to_pandas(); print("rows", len(t), "from", url)
        if len(t) > 100000:
            t.to_csv(f"rrl/gaia_rrl_{ROUTE}.csv.gz", index=False, compression="gzip"); sys.exit(0)
    except Exception as e: print("failed", url, type(e).__name__, str(e)[:300], flush=True)
if ROUTE not in ('all','cdn'): sys.exit(1)
# last resort: ESA CDN bulk files (positions from source_id HEALPix level 12; proper motions added later)
import urllib.request, re, io, gzip, healpy as hp, numpy as np
base = "https://cdn.gea.esac.esa.int/Gaia/gdr3/Variability/vari_rrlyrae/csv/"
try:
    idx = urllib.request.urlopen(base, timeout=120).read().decode(); files = sorted(set(re.findall(r'VariRrLyrae_[0-9-]+\.csv\.gz', idx)))
    print("CDN files", len(files), flush=True); parts = []
    for i, f in enumerate(files):
        b = urllib.request.urlopen(base + f, timeout=300).read()
        parts.append(pd.read_csv(io.BytesIO(gzip.decompress(b)), comment="#"))
        if i % 200 == 0: print(i, flush=True)
    t = pd.concat(parts, ignore_index=True)
    pix = (t.source_id.values // 34359738368).astype(np.int64)
    t["ra"], t["dec"] = hp.pix2ang(4096, pix, nest=True, lonlat=True); t["pos_from_source_id"] = True
    print("rows", len(t), "from CDN"); t.to_csv(f"rrl/gaia_rrl_{ROUTE}.csv.gz", index=False, compression="gzip"); sys.exit(0)
except Exception as e: print("failed CDN", type(e).__name__, str(e)[:300], flush=True)
sys.exit(1)
