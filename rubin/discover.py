"""Rubin EDP2 discovery: which schemas/tables exist, the Object columns we need, and the coadd footprint."""
import os, sys, pyvo, requests, numpy as np, pandas as pd
s = requests.Session(); s.headers["Authorization"] = "Bearer " + os.environ["RSP_TOKEN"]
tap = pyvo.dal.TAPService("https://data.lsst.cloud/api/tap", session=s)
sch = tap.search("SELECT schema_name FROM TAP_SCHEMA.schemas").to_table().to_pandas(); print(sch.to_string())
cand = [x for x in sch.schema_name if "dp2" in x.lower() or "edp" in x.lower()] or [x for x in sch.schema_name if x.lower().startswith("dp")]
S = sorted(cand)[-1]; print("USING SCHEMA", S)
t = tap.search(f"SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name='{S}'").to_table().to_pandas(); print(t.to_string())
c = tap.search(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='{S}.Object'").to_table().to_pandas().column_name
want = [x for x in c if x in ("coord_ra", "coord_dec", "objectId", "refExtendedness", "detect_isPrimary") or (x.endswith(("_psfFlux", "_psfFluxErr", "_extendedness")) and x[0] in "ugrizy")]
print("OBJECT COLUMNS:", want)
# footprint: count primaries on a 1-deg grid would be slow; sample patches instead
job = tap.submit_job(f"SELECT FLOOR(coord_ra) AS ra, FLOOR(coord_dec) AS dec, COUNT(*) AS n FROM {S}.Object GROUP BY FLOOR(coord_ra), FLOOR(coord_dec)")
job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=5 * 3600)
fp = job.fetch_result().to_table().to_pandas(); fp.to_csv("rubin/footprint_1deg.csv", index=False)
print("footprint 1-deg cells:", len(fp), " objects:", int(fp.n.sum()))
open("rubin/schema.txt", "w").write(S + "\n" + ",".join(want))
