"""Automatic vetting of leads (vet/leads.csv -> vet/report.md, vet/report.csv).
Checks: (1) star excess and (2) galaxy (non-PSF) excess in the detection aperture vs a ring, from the NERSC sweeps;
(3) member brightness: isochrone members inside the aperture brighter than (g depth - 1) [tiny rule: >=2 required];
(4) Gaia DR3 (ESA archive, fallback NOIRLab): distant-looking stars (parallax < 2 sigma) in a proper-motion clump,
compared with 200 random spots in the surrounding ring (fraction of spots doing as well)."""
import os, sys, io, json, urllib.request, urllib.parse
sys.path.insert(0, "/home/claude/run2/dr11"); sys.path.insert(0, "/home/claude/ufd2")
import numpy as np, pandas as pd, healpy as hp, fitsio
import sweep
from ufd import tiles, coverage, simple_adapter, config
L = pd.read_csv("vet/leads.csv"); out = []
if "EBV" not in sweep.COLS: sweep.COLS.append("EBV")
def sweep_all(ra, dec, rad):
    cs = set()
    for t in tiles.cone_tiles(ra, dec, rad): cs |= set(sweep.cells(int(t)))
    parts = []
    for c in cs:
        d = sweep._read(sweep.fname(*c))
        if d is None: continue
        s = tiles.sep_arcmin(ra, dec, d["RA"].astype(float), d["DEC"].astype(float)); parts.append(d[s <= rad*60])
    return np.concatenate(parts) if parts else None
def gaia(ra, dec, rad):
    q = (f"SELECT ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,ruwe FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{rad})) AND phot_g_mean_mag<20.8")
    for url, qq in [("https://gea.esac.esa.int/tap-server/tap/sync", q),
                    ("https://datalab.noirlab.edu/tap/sync", q.replace("gaiadr3.gaia_source", "gaia_dr3.gaia_source").replace(
                        f"1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{rad}))", f"q3c_radial_query(ra,dec,{ra},{dec},{rad})='t'"))]:
        try:
            data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=qq)).encode()
            txt = urllib.request.urlopen(url, data=data, timeout=200).read().decode()
            if txt.startswith("ra,"): return pd.read_csv(io.StringIO(txt)), url.split("/")[2]
        except Exception as e: print("gaia fail", url, e, flush=True)
    return None, None
cfg = config.load("/home/claude/ufd2/config/pipeline.yaml"); cfg["paths"]["ugali_dir"] = os.environ["UGALIDIR"]
cfg["paths"]["simple_utils"] = "/home/claude/darkenergysurvey/simple/simple/simple_utils.py"; config.use_isochrones(cfg)
import ugali.isochrone
ns = simple_adapter.load_namespace(cfg["paths"]["simple_utils"], 24.5)
iso = ugali.isochrone.factory(name="Bressan2012", survey="des", band_1="g", band_2="r"); iso.age = 12.0; iso.metallicity = 1e-4
for r in L.itertuples():
    os.environ["DATASET"] = r.dataset; sweep._mem.clear()
    tiny = r.kind == "tiny"; ap = 0.25 if tiny else 3.0; r1, r2 = (1.0, 3.0) if tiny else (10.0, 30.0)
    rec = dict(id=r.id, kind=r.kind, ra=r.ra, dec=r.dec, dm=r.dm)
    d = sweep_all(r.ra, r.dec, r2/60 + 0.01)
    if d is None: rec["error"] = "no sweep data"; out.append(rec); continue
    typ = np.char.strip(d["TYPE"].astype(str)); s = tiles.sep_arcmin(r.ra, r.dec, d["RA"].astype(float), d["DEC"].astype(float))
    with np.errstate(all="ignore"):
        snr = lambda b: d["FLUX_"+b]*np.sqrt(d["FLUX_IVAR_"+b]); mag = lambda b: 22.5-2.5*np.log10(d["FLUX_"+b]/d["MW_TRANSMISSION_"+b])
        g, rr = mag("G"), mag("R"); ok = (snr("G") > 5) & (snr("R") > 5) & (g < 24.5)
    star = ok & (typ == "PSF"); gal = ok & (typ != "PSF")
    area = lambda a, b: np.pi*(b*b - a*a)
    for lab, m in (("stars", star), ("galaxies", gal)):
        n = int((m & (s < ap)).sum()); e = (m & (s > r1) & (s < r2)).sum()*area(0, ap)/area(r1, r2)
        rec[lab+"_in"] = n; rec[lab+"_expected"] = round(float(e), 2); rec[lab+"_excess_sigma"] = round(float((n-e)/np.sqrt(max(e, 0.1))), 1)
    if "EBV" in d.dtype.names:
        e = d["EBV"].astype(float); rec["ebv_in"] = round(float(np.median(e[s < max(ap, 1.0)])), 3); rec["ebv_ring"] = round(float(np.median(e[(s > r1) & (s < r2)])), 3)
        rec["ebv_p10_p90"] = round(float(np.percentile(e, 90) - np.percentile(e, 10)), 3)
    iso.distance_modulus = r.dm; eg = 1.0857/snr("G"); er = 1.0857/snr("R")
    on = np.zeros(len(d), bool); on[star] = ns["cut_isochrone_path"](g[star], rr[star], eg[star], er[star], iso, radius=0.1)
    try: lim = coverage.depth10(g[star], eg[star])
    except Exception: lim = 24.5
    mem = on & (s < ap); rec["members"] = int(mem.sum()); rec["members_bright"] = int((mem & (g < lim-1)).sum()); rec["g_limit"] = round(float(lim), 2)
    rec["member_g"] = ",".join(f"{x:.2f}" for x in np.sort(g[mem])[:12])
    G, src = gaia(r.ra, r.dec, 0.6)
    if G is None: rec["gaia"] = "unavailable"
    else:
        G = G[(G.ruwe < 1.4) & G.pmra.notna() & (G.parallax/G.parallax_error < 2)]
        sg = tiles.sep_arcmin(r.ra, r.dec, G.ra.values, G.dec.values); P = G[["pmra", "pmdec"]].values; rad = max(ap, 2.0)
        def best(m):
            b = 0
            for k in np.flatnonzero(m): b = max(b, int((np.hypot(*(P[m]-P[k]).T) < 0.6).sum()))
            return b
        b0 = best(sg < rad); rng = np.random.default_rng(1); base = []
        for _ in range(200):
            a = rng.uniform(0, 2*np.pi); rr2 = rng.uniform(15, 30)
            cr = r.ra + rr2/60*np.cos(a)/np.cos(np.radians(r.dec)); cd = r.dec + rr2/60*np.sin(a)
            base.append(best(tiles.sep_arcmin(cr, cd, G.ra.values, G.dec.values) < rad))
        rec.update(gaia=src, gaia_stars_in=int((sg < rad).sum()), gaia_clump=b0, gaia_random_frac_ge=round(float(np.mean(np.array(base) >= b0)), 3))
    v = []
    if rec["galaxies_excess_sigma"] >= 3: v.append("galaxy excess")
    if rec.get("ebv_p10_p90", 0) > 0.05 or rec.get("ebv_in", 0) > 0.2: v.append("patchy/high dust")
    if tiny and rec["members_bright"] < 2: v.append("fails brightness rule")
    if rec["stars_excess_sigma"] < 3: v.append("weak star excess")
    if isinstance(rec.get("gaia_random_frac_ge"), float) and rec["gaia_random_frac_ge"] > 0.05: v.append("no Gaia motion signal")
    rec["auto_flags"] = "; ".join(v) or "SURVIVES automatic checks (needs human review)"
    out.append(rec); print(rec, flush=True)
R = pd.DataFrame(out); R.to_csv("vet/report.csv", index=False)
open("vet/report.md", "w").write("# Automatic lead vetting\n\n" + R.to_markdown(index=False) + "\n")
