"""usage: stream_match.py ra dec dm [maxdeg]  -> nearest galstreams track points"""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0,"/home/claude/ufd2")
from ufd import tiles
D=__import__("os").path.dirname(__import__("os").path.abspath(__file__))+"/untrusted_catalogs/galstreams/repo/galstreams/tracks/"
_T={}
def load():
    for f in glob.glob(D+"track.st.*.ecsv"):
        if f.endswith("summary.ecsv"): continue
        try:
            sep=" " if " " in [l for l in open(f) if not l.startswith("#")][0] else ","
            t=pd.read_csv(f,comment="#",sep=sep)
            if {"ra","dec","distance"}<=set(t.columns): _T[f.split("track.st.")[1][:-5]]=t
        except Exception as e: pass
    return _T
def match(ra,dec,maxdeg=2.0):
    if not _T: load()
    out=[]
    for n,t in _T.items():
        s=tiles.sep_arcmin(ra,dec,t.ra.values.astype(float),t.dec.values.astype(float))/60
        j=int(np.argmin(s))
        if s[j]<=maxdeg: out.append((round(float(s[j]),2),n,round(float(t.distance.values[j]),1)))
    return sorted(out)
if __name__=="__main__":
    load(); print(len(_T),"tracks")
    ra,dec,dm=map(float,sys.argv[1:4]); print("candidate dist kpc",round(10**(dm/5-2),1))
    print(match(ra,dec,float(sys.argv[4]) if len(sys.argv)>4 else 3))
