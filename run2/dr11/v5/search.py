"""v5 search of new sky: usage search.py shard nshard. Same output format as fa.py, into v5/search/"""
import sys,json,os
sys.path.insert(0,"/home/claude/run2/dr11/v5")
from common import *
sh,nsh=int(sys.argv[1]),int(sys.argv[2]); D="/home/claude/run2/dr11/v5/search"; os.makedirs(D,exist_ok=True)
done={int(os.path.basename(p)[:-5]) for p in __import__("glob").glob("/home/claude/run2/dr11/simple/*.json")}
order=[t for t in json.load(open("/home/claude/run2/dr11/order.json")) if t not in done]
cfg0=load_cfg(); st=store(cfg0); src=sources.RealSource(st,None)
have=(lambda x: True) if os.environ.get("LIVE") else (lambda x: st.main._paths(x)[1].exists() and st.noi._paths(x)[1].exists())
for t in order[sh::nsh]:
    out=f"{D}/{t}.json"
    if os.path.exists(out) or not all(have(x) for x in tiles.input_tiles(t)): continue
    cfg=cfg_for("v5",st,t); rec=dict(tile=t,limit=cfg["surveys"][SURVEY]["simple_mag_max"])
    try:
        if not len(st.get(t)): rec["status"]="no data"
        else:
            _,o=chain.simple_unit(cfg,SURVEY,src,t)(); rec["fits"]=[]; rec["n_seeds"]=len(o["seeds"]); rec["rows"]=len(st.get(t))
            for s in o["seeds"]:
                if s["sig"]<=5.5: continue
                if not all(have(x) for x in tiles.cone_tiles(s["ra"],s["dec"],2.0)): rec["fits"].append(dict(seed=s,missing=True)); continue
                d0=st.get_many(tiles.cone_tiles(s["ra"],s["dec"],0.5)); d0=d0[tiles.sep_arcmin(s["ra"],s["dec"],d0.ra.values,d0.dec.values)<=30]
                ifr=i_fraction(d0); f=dict(seed=s,i_frac=ifr)
                for b in (("r",) if ifr<0.5 else "ri"):
                    _,u=chain.ugali_unit(cfg,SURVEY,src,s,b)(); f["g"+b]=u["sqrt_ts"]; f["pos_"+b]=[u["ra"],u["dec"]]; f["dm_"+b]=u["dm"]; f["ext_"+b]=u["ext"]
                f["pass"]=bool(f["gr"]>=5 and (ifr<0.5 or f["gi"]>=5)); rec["fits"].append(f)
            rec["status"]="ok"
    except Exception as e: rec["status"]=f"error {type(e).__name__}: {e}"[:300]
    json.dump(rec,open(out,"w")); print(t,rec["status"],rec["limit"],sum(f.get("pass",False) for f in rec.get("fits",[])),flush=True)
