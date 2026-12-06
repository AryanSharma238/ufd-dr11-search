"""Stage-2 independent checks for survivors. usage: indep.py SURVIVORS.csv OUT.csv  (columns name, ra, dec)
 I1 DELVE DR3 morphology: a star excess (spread_model) must exist (validated: Centaurus I z=4.6 passes; c520 z=0 fails)
 I2 SkyMapper DR (public): bright-star counts consistent (no contradiction where both complete)
 I3 catalogs within 6': Bica+2020 Magellanic clusters, Hunt & Reffert 2023/2024 clusters, Harris GCs, SIMBAD non-stellar, NED clusters/groups"""
import sys, subprocess, io, numpy as np, pandas as pd
from scipy.stats import poisson, norm
sys.path.insert(0, "surveys"); import datalab as D
def pz(n, m): return float(norm.isf(max(poisson.sf(n - 1, m), 1e-300))) if n > m else 0.0
def curl(u, t=120): return subprocess.run(["curl", "-s", "-m", str(t), u], capture_output=True, text=True).stdout
def counts(x, y, sel):
    r = np.hypot(x, y); W, R = r < 3, (r > 6) & (r < 15); A = (15**2 - 6**2) / 9; n = int((sel & W).sum()); m = (sel & R).sum() / A
    return n, round(m, 1), round(pz(n, m), 2)
rows = []
for _, c in pd.read_csv(sys.argv[1]).iterrows():
    o = dict(name=c["name"], ra=c.ra, dec=c.dec)
    try:
        d = D.query(f"SELECT ra,dec,psf_mag_aper_8_g_corrected AS g,spread_model_r AS sm,spreaderr_model_r AS sme FROM delve_dr3.coadd_objects WHERE q3c_radial_query(ra,dec,{c.ra},{c.dec},0.3)")
        d = d[(d.g > 10) & (d.g < 30)]; x = (((d.ra - c.ra + 180) % 360) - 180) * np.cos(np.radians(c.dec)) * 60; y = (d.dec - c.dec) * 60
        e = d.sm + 3 * d.sme
        o["delve_n"] = len(d); o["delve_star"] = counts(x, y, e < 0.005); o["delve_gal"] = counts(x, y, e > 0.005)
        o["I1"] = (len(d) > 0) and o["delve_star"][2] > 3          # real dwarfs show a DELVE star excess (faint members may also read as galaxies)
    except Exception as ex: o["delve_err"] = repr(ex)[:80]; o["I1"] = None
    s = curl(f"https://skymapper.anu.edu.au/sm-cone/public/query?RA={c.ra}&DEC={c.dec}&SR=0.25&RESPONSEFORMAT=CSV")
    try:
        t = pd.read_csv(io.StringIO(s)); fl = pd.to_numeric(t["flags"], errors="coerce").fillna(0)
        t = t[(fl < 4) & (t["class_star"] > 0.7) & t["g_psf"].notna()]
        x = (t.raj2000 - c.ra) * np.cos(np.radians(c.dec)) * 60; y = (t.dej2000 - c.dec) * 60
        o["skymapper_g<20"] = counts(x, y, t.g_psf < 20)
    except Exception: o["skymapper_g<20"] = None
    hits = []
    for cat in ["J/AJ/159/82", "J/A+A/673/A114/clusters", "J/A+A/686/A42/clusters", "VII/202/catalog"]:
        v = [l for l in curl(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={cat}&-c={c.ra}%20{c.dec}&-c.rm=6&-out.max=3&-out.add=_r&-sort=_r").splitlines() if l and not l.startswith("#")][3:4]
        if v: hits.append(cat.split("/")[1] + ":" + " ".join(v[0].split()[:2]))
    sb = [l for l in curl(f"https://simbad.cfa.harvard.edu/simbad/sim-coo?Coord={c.ra}+{c.dec}&Radius=4&Radius.unit=arcmin&output.format=ASCII&list.idsel=off&obj.bibsel=off").splitlines() if "|" in l and l.split("|")[0].strip().isdigit()]
    hits += ["SIMBAD:" + l.split("|")[1].strip() + "(" + l.split("|")[2].strip() + ")" for l in sb if l.split("|")[2].strip() in ("Cl*", "GlC", "OpC", "ClG", "GrG", "CGG", "dS*", "LSB", "G", "GiG", "BiC")][:4]
    nd = curl(f"https://ned.ipac.caltech.edu/cgi-bin/objsearch?search_type=Near+Position+Search&in_csys=Equatorial&in_equinox=J2000.0&lon={c.ra}d&lat={c.dec}d&radius=4&of=ascii_bar&list_limit=5000&img_stamp=NO", 90)
    hits += ["NED:" + l.split("|")[1].strip() for l in nd.splitlines() if not l.startswith("#") and l.count("|") > 5 and l.split("|")[4].strip() in ("GClstr", "GGroup", "GTrpl")][:3]
    o["catalog_hits"] = "; ".join(hits); o["I3"] = not hits
    o["SURVIVES"] = bool(o.get("I1")) and o["I3"]
    rows.append(o); print(o, flush=True); pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
