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
# footprint from the coadd patch table
pc = tap.search(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='{S}.CoaddPatches'").to_table().to_pandas().column_name.tolist(); print("PATCH COLUMNS:", pc)
oc = [x for x in c if "ebv" in x.lower() or "extinction" in x.lower() or "Primary" in x or "pixelFlags" in x or x.endswith("_psfFlux_flag")]; print("EXTRA OBJECT COLUMNS:", oc)
job = tap.submit_job(f"SELECT * FROM {S}.CoaddPatches"); job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3600)
fp = job.fetch_result().to_table().to_pandas(); fp.to_csv("rubin/coadd_patches.csv", index=False); print("patches:", len(fp)); print(fp.head(3).to_string())
open("rubin/schema.txt", "w").write(S + "\n" + ",".join(want))
