import pandas as pd, numpy as np, sys
sys.path.insert(0,"/home/claude/ufd2")
from ufd import tiles
D=__import__("os").path.dirname(__import__("os").path.abspath(__file__))+"/untrusted_catalogs/openngc/repo/database_files/"
t=pd.concat([pd.read_csv(D+f,sep=";") for f in ("NGC.csv","addendum.csv")])
t=t.dropna(subset=["RA","Dec"])
t=t[~t.Type.isin(["*","**","NonEx","Dup","*Ass"])].copy()
def deg(s,h):
    sign=-1 if str(s).strip().startswith("-") else 1
    a,b,c=[abs(float(x)) for x in str(s).split(":")]
    return sign*(a+b/60+c/3600)*(15 if h else 1)
t["ra"]=[deg(x,True) for x in t.RA]; t["dec"]=[deg(x,False) for x in t.Dec]
def match(ra,dec,maxam=15):
    s=tiles.sep_arcmin(ra,dec,t.ra.values,t.dec.values); i=np.flatnonzero(s<=maxam); i=i[np.argsort(s[i])]
    return [(str(t.Name.values[j]),str(t.Type.values[j]),round(float(s[j]),1),float(t.MajAx.values[j])) for j in i]
