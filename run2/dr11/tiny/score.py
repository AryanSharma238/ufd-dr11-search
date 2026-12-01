import json,glob,sys,numpy as np,pandas as pd
sys.path.insert(0,"ufd2"); sys.path.insert(0,"run2"); from ufd import tiles; import ngc_match
D=sys.argv[1]; K=pd.read_csv("run2/known_objects.csv").drop_duplicates("name")
P=[dict(p,tile=r["tile"]) for f in glob.glob(f"{D}/*.json") for r in [json.load(open(f))] for p in r.get("peaks",[])]
t=pd.DataFrame(P,columns=["ra","dec","dm","z","n","exp","tile"]) if not P else pd.DataFrame(P)
if len(sys.argv)>2:
    T=pd.read_csv(sys.argv[2])
    for o in T.itertuples():
        s=tiles.sep_arcmin(o.ra,o.dec,t.ra.values,t.dec.values); m=s<=max(1.0,o.rhalf_arcmin)
        b=t[m].z.max() if m.any() else np.nan
        print(f"{o.name:15s} r_h {o.rhalf_arcmin:5.2f}' m-M {o.dm:5.2f}  best z {b:5.1f}  {'DETECTED' if b>=5 else ('below' if b>=4 else 'missed')}")
def cls(p):
    s=tiles.sep_arcmin(p.ra,p.dec,K.ra.values,K.dec.values)
    j=np.flatnonzero(s<=np.maximum(1.0,3*K.rhalf_arcmin.fillna(0).values))
    if len(j): return "known: "+K.name.values[j[np.argmin(s[j])]]
    ng=ngc_match.match(p.ra,p.dec,3); return ("galaxy: "+ng[0][0]) if ng else "UNEXPLAINED"
d=t[t.z>=5].copy(); d["cls"]=pd.Series([cls(p) for p in d.itertuples()],index=d.index,dtype=object)
print("tiles",len(glob.glob(f"{D}/*.json")),"| detections z>=5:",len(d),"| unexplained:",int((d.cls=="UNEXPLAINED").sum()))
print(d.sort_values("z",ascending=False)[["tile","ra","dec","dm","z","n","exp","cls"]].round(3).head(30).to_string(index=False))
d.to_csv(f"{D}_detections.csv",index=False)
u=d[(d.cls=="UNEXPLAINED")&(d.z>=7)]; low=d[(d.cls=="UNEXPLAINED")&(d.z<7)]
open(D+"/../SUMMARY_"+D.rstrip("/").split("/")[-1]+".md","w").write(f"# Tiny-object mode: {D}\nTiles: {len(glob.glob(D+'/*.json'))}; detections z>=5: {len(d)}; unexplained leads (z>=7): {len(u)}; low-priority unexplained (5<=z<7): {len(low)}\n\n"+(u.round(4).to_markdown(index=False) if len(u) else "none")+"\n")
