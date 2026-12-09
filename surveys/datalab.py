"""Generic NOIRLab Data Lab adapter (anonymous). Position-only SQL (keeps the q3c index fast); quality cuts applied client-side."""
import io, subprocess, time, numpy as np, pandas as pd
URL = "https://datalab.noirlab.edu/query/query"; TOK = "anonymous.0.0.anon_access"
def query(sql, timeout=900):
    o = ""
    for k in range(12):
        o = subprocess.run(["curl", "-s", "-m", str(timeout), "-G", "-H", f"X-DL-AuthToken: {TOK}", URL, "--data-urlencode", f"sql={sql}",
                            "--data-urlencode", "ofmt=csv", "--data-urlencode", "async=false"], capture_output=True, text=True).stdout
        if o and not o.startswith("Error"): return pd.read_csv(io.StringIO(o))
        time.sleep(min(20 * 2 ** k, 600) if "too many clients" in o or not o else 5)
    raise RuntimeError("Data Lab query failed: " + o[:300])
def make(table, cols, cut, m, e, ebv=None, R=None):
    """cut: function(DataFrame)->bool mask. m: (m1,m2,m3) columns; e: error column for m1; R: extinction coeffs if ebv column given."""
    def cone(ra, dec, r):
        d = query(f"SELECT {cols} FROM {table} WHERE q3c_radial_query(ra,dec,{ra:.5f},{dec:.5f},{r})")
        if len(d) == 0: return None
        d = d[cut(d)]
        x = {k: d[c] - (R[c] * d[ebv] if ebv else 0) for k, c in zip(("m1", "m2", "m3"), m)}
        out = pd.DataFrame(dict(ra=d.ra, dec=d.dec, **x, e1=d[e]))
        return out[np.isfinite(out.m1 + out.m2) & (out.e1 < 0.2)]
    return cone
