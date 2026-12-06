"""Map a TAP catalogue's footprint on HEALPix nside-32 tiles with cheap TOP-1 cone probes (coarse nside 8 first)."""
import sys, json, healpy as hp, numpy as np, subprocess, concurrent.futures as cf
url, table, out = sys.argv[1], sys.argv[2], sys.argv[3]
def probe(ra, dec, r):
    q = f"SELECT TOP 1 ra FROM {table} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.4f},{dec:.4f},{r}))=1"
    for _ in range(3):
        o = subprocess.run(["curl", "-s", "-m", "120", url, "--data-urlencode", f"QUERY={q}", "--data-urlencode", "FORMAT=csv", "--data-urlencode", "LANG=ADQL", "--data-urlencode", "REQUEST=doQuery"], capture_output=True, text=True).stdout
        if o.startswith("ra"): return len(o.strip().split("\n")) > 1
    return None
def scan(nside, pix, r):
    with cf.ThreadPoolExecutor(16) as ex:
        return dict(zip(pix, ex.map(lambda p: probe(*hp.pix2ang(nside, p, lonlat=True), r), pix)))
c8 = scan(8, list(range(hp.nside2npix(8))), 4.5); hit8 = [p for p, v in c8.items() if v]
print("nside8 hits:", len(hit8), "failed probes:", sum(v is None for v in c8.values()), flush=True)
kids = [int(k) for p in hit8 for k in hp.nest2ring(32, np.arange(16) + 16 * hp.ring2nest(8, p))]
c32 = scan(32, kids, 1.0); tiles = sorted(p for p, v in c32.items() if v)
print("nside32 tiles:", len(tiles), "failed:", sum(v is None for v in c32.values()))
json.dump(tiles, open(out, "w"))
