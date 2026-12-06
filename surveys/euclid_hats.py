"""Euclid DR1 wide adapter reading IRSA's HATS Parquet on AWS S3 (anonymous). m1=VIS PSF, m2=Y, m3=H, AB, approx de-reddened."""
import io, numpy as np, pandas as pd, healpy as hp, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow.fs as pafs, urllib.request
BUCKET = "nasa-irsa-euclid-dr1"
ROOT = "contributed/dr1/hats/reformatted_catalogs/mer_catalogue_wide_survey/euclid_dr1_reformatted_catalogs_mer_catalogue_wide_survey-hats"
FS = pafs.S3FileSystem(anonymous=True, region="us-east-1")
COLS = ["ra", "dec", "flux_vis_psf", "fluxerr_vis_psf", "flux_y_templfit", "flux_h_templfit", "gal_ebv", "det_quality_flag", "point_like_prob", "spurious_flag"]
K = {"vis": 2.4, "y": 1.06, "h": 0.52}
_P = None
def parts():
    global _P
    if _P is None:
        _P = pd.read_csv(io.BytesIO(urllib.request.urlopen(f"https://{BUCKET}.s3.amazonaws.com/{ROOT}/partition_info.csv", timeout=120).read()))
    return _P
def files_for(ra, dec, r):
    P = parts(); v = hp.ang2vec(ra, dec, lonlat=True); out = []
    for k in sorted(P.Norder.unique()):
        hit = set(hp.query_disc(2**k, v, np.radians(r), inclusive=True, nest=True))
        for _, p in P[(P.Norder == k) & P.Npix.isin(hit)].iterrows():
            out.append(f"{BUCKET}/{ROOT}/dataset/Norder={p.Norder}/Dir={p.Dir}/Npix={p.Npix}")
    return out
def cone(ra, dec, r):
    frames = []
    for path in files_for(ra, dec, r):
        for fi in FS.get_file_info(pafs.FileSelector(path, recursive=True)):
            if not fi.path.endswith(".parquet"): continue
            t = pq.read_table(fi.path, filesystem=FS, columns=COLS,
                              filters=[("point_like_prob", ">", 0.5), ("spurious_flag", "=", 0), ("flux_vis_psf", ">", 0)])
            frames.append(t.to_pandas())
    if not frames: return None
    d = pd.concat(frames, ignore_index=True)
    dra = ((d.ra - ra + 180) % 360) - 180
    d = d[np.hypot(dra * np.cos(np.radians(dec)), d.dec - dec) < r]
    d = d[(d.flux_y_templfit > 0) & (d.flux_h_templfit > 0)]
    if len(d) == 0: return None
    e = d.gal_ebv.fillna(0)
    d = d.assign(m1=-2.5 * np.log10(d.flux_vis_psf) + 23.9 - K["vis"] * e, m2=-2.5 * np.log10(d.flux_y_templfit) + 23.9 - K["y"] * e,
                 m3=-2.5 * np.log10(d.flux_h_templfit) + 23.9 - K["h"] * e, e1=1.0857 * d.fluxerr_vis_psf / d.flux_vis_psf)
    d = d[(d.det_quality_flag == 0) & (d.e1 < 0.2) & np.isfinite(d.m1 + d.m2 + d.m3)]
    return d[["ra", "dec", "m1", "m2", "m3", "e1"]]

SCALES = [(4, 2, 4, 8), (4, 4, 8, 16), (8, 8, 16, 32), (16, 16, 32, 64)]   # (step, window, ring_in, ring_out) arcmin
