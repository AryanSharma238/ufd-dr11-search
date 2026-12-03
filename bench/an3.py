import pandas as pd, numpy as np, glob, sys
from scipy.stats import binomtest
C=pd.concat([pd.read_csv(f) for f in glob.glob('v3/calib_*.csv')])
meth={'count':'count','isochrone':'isochrone','bump_v2':'bump','bump_v3':'bump2'}
def comb(D,ref):   # per-scale empirical p from calibration, min over scales -> same rule for every method
    out={}
    for m,c in meth.items():
        P=[]
        for j in range(3):
            r=np.sort(ref[f'{c}_{j}'].values); P.append(1-np.searchsorted(r,D[f'{c}_{j}'].values,side='left')/ (len(r)+1))
        out[m]=np.min(P,axis=0)
    return pd.DataFrame(out,index=D.index)
Cs=comb(C,C); T={m:np.quantile(Cs[m],0.05) for m in meth}   # 5% false-alarm on calibration
print('calib patches',len(C))
G=pd.concat([pd.read_csv(f) for f in glob.glob('v3/grid_*.csv')]); Gs=comb(G,C)
for m in meth: G['d_'+m]=Gs[m]<=T[m]
for kind in ('canonical','off_template'):
    S=G[G.kind==kind]; print(f"{kind} n={len(S)}: "+' | '.join(f"{m} {S['d_'+m].mean():.0%}" for m in meth))
    for o in ('isochrone','count','bump_v2'):
        b=int((S.d_bump_v3&~S['d_'+o]).sum()); c=int((~S.d_bump_v3&S['d_'+o]).sum())
        print(f"   v3-only {b} vs {o}-only {c}  p={binomtest(b,b+c).pvalue if b+c else 1:.3g}")
R=[pd.read_csv(f) for f in glob.glob('v3/real_*.csv')]
if R:
    R=pd.concat(R); Rs=comb(R,C)
    for m in meth: print(m,'real dwarfs',int((Rs[m][R.truth==1]<=T[m]).sum()),'/',int((R.truth==1).sum()),' controls ok',int((Rs[m][R.truth==0]>T[m]).sum()),'/',int((R.truth==0).sum()))
