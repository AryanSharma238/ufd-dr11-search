import pandas as pd,numpy as np,json
from scipy.stats import genpareto, poisson
D=pd.read_parquet('/tmp/pilot/windows_masked.parquet'); N=D[~D.masked]
rng=np.random.default_rng(42); tiles=N.tile.unique(); half=set(rng.choice(tiles,len(tiles)//2,replace=False))
N=N.assign(half=np.where(N.tile.isin(half),'A','B'))
out={}
for sc,g in N.groupby('scale'):
    A=g[g.half=='A'].z.values; B=g[g.half=='B'].z.values
    u=np.quantile(A,0.999); exA=A[(A>u)&(A<37)]-u
    xi,loc,sig=genpareto.fit(exA,floc=0)
    pu=(A>u).mean()
    def sf(z): return pu*genpareto.sf(z-u,xi,0,sig)
    print(f'\nchannel {sc}: u={u:.2f}  xi={xi:.3f} sigma={sig:.3f}  nA={len(A)} nB={len(B)}  saturated(>=37) A:{(A>=37).sum()} B:{(B>=37).sum()}')
    print('  thresh   predicted_B   observed_B   Poisson 95% range of prediction')
    for t in np.quantile(A,[0.9995,0.9999,0.99999])+[0,0,0]:
        pred=sf(t)*len(B); obs=int((B>t).sum()); lo,hi=poisson.ppf([0.025,0.975],pred)
        print(f'  {t:6.2f}  {pred:10.1f}  {obs:10d}   [{lo:.0f},{hi:.0f}]  {"OK" if lo<=obs<=hi else "MISMATCH"}')
    out[str(sc)]=dict(u=float(u),xi=float(xi),sigma=float(sig),pu=float(pu),n=len(A))
json.dump(out,open('/tmp/pilot/tailfit.json','w'),indent=1)
