"""results/tiles/*.json -> results/hits.csv + results/SUMMARY.md (known objects, OpenNGC galaxies, galstreams streams)"""
import json,glob,os,sys; RES=os.environ.get("RESULTS","results"); TODO=os.environ.get("TODO","run2/dr11/todo.json"); sys.path.insert(0,"ufd2"); sys.path.insert(0,"run2")
import numpy as np,pandas as pd; from ufd import tiles
os.chdir("run2"); import ngc_match, stream_match; os.chdir("..")
K=pd.read_csv("run2/known_objects.csv"); rows=[]; st={}
for p in glob.glob(RES+"/tiles/*.json"):
    r=json.load(open(p)); s=r.get("status","?"); st[s[:12]]=st.get(s[:12],0)+1
    for f in r.get("fits",[]):
        if not f.get("pass"): continue
        ra,dec=f["pos_r"]; sep=tiles.sep_arcmin(ra,dec,K.ra.values,K.dec.values)
        j=np.flatnonzero(sep<=np.maximum(10,4*K.rhalf_arcmin.fillna(0).values)); ng=[x for x in ngc_match.match(ra,dec,30) if x[2]<=max(10,(x[3] if x[3]==x[3] else 0))]
        dk=10**(f["dm_r"]/5-2); sm=[x for x in stream_match.match(ra,dec,1.0) if x[2]<=1.5 or 0.65<x[2]/dk<1.5]
        cls=("known: "+K.name.values[j[np.argmin(sep[j])]]) if len(j) else ("galaxy: "+ng[0][0]) if ng else ("stream: "+sm[0][1]) if sm else "UNEXPLAINED"
        rows.append(dict(tile=r["tile"],ra=round(ra,4),dec=round(dec,4),sig=round(f["seed"]["sig"],2),gr=round(f["gr"],2),
            gi=round(f.get("gi",float("nan")),2),i_frac=round(f["i_frac"],2),dm=f["dm_r"],dist_kpc=round(10**(f["dm_r"]/5-2)),ext_am=f.get("ext_r"),cls=cls))
t=pd.DataFrame(rows,columns=["tile","ra","dec","sig","gr","gi","i_frac","dm","dist_kpc","ext_am","cls"]).sort_values("gr",ascending=False)
V=pd.read_csv(RES+"/vetted.csv") if os.path.exists(RES+"/vetted.csv") else pd.DataFrame(columns=["tile","verdict"])
vt=dict(zip(V.tile,V.verdict)); t["cls"]=[("vetted: "+vt[r.tile]) if r.cls=="UNEXPLAINED" and r.tile in vt else r.cls for r in t.itertuples()]
t["cls"]=t["cls"].astype(str)
t.to_csv(RES+"/hits.csv",index=False)
todo=json.load(open(TODO)); ok=sum(v for k,v in st.items() if k in ("ok","no data"))
u=t[t.cls=="UNEXPLAINED"]
open(RES+"/SUMMARY.md","w").write(f"""# DR11 search progress (auto-generated)
Tiles finished: {ok} of {len(todo)} ({st})
Passing hits: {len(t)}; known objects: {int(t.cls.str.startswith('known').sum())}; galaxies: {int(t.cls.str.startswith('galaxy').sum())}; streams: {int(t.cls.str.startswith('stream').sum())}; **unexplained: {len(u)}**
Unexplained hits are LEADS for vetting (galaxy excess, image seams, Gaia motions/parallax), not discoveries.

{u.to_markdown(index=False) if len(u) else 'none'}
""")
print(open(RES+"/SUMMARY.md").read()); print("REMAINING",len(todo)-ok)
