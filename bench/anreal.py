import pandas as pd, numpy as np, glob, sys
from scipy.stats import binomtest
C=pd.concat([pd.read_csv(f) for f in glob.glob('bench/v8/calib_*.csv')]); R=pd.concat([pd.read_csv(f) for f in glob.glob(f'{sys.argv[1]}/real_*.csv')]).reset_index(drop=True)
M=['count','isochrone','bump','bump6']
def comb(D): return pd.DataFrame({m:np.min([1-np.searchsorted(np.sort(C[f'{m}_{j}'].values),D[f'{m}_{j}'].values,side='left')/(len(C)+1) for j in range(3)],axis=0) for m in M})
Cs=comb(C); T={m:np.quantile(Cs[m],.05) for m in M}; S=comb(R)
pos=R.truth==1; print(f"real dwarfs {pos.sum()}, controls {(~pos).sum()}, thresholds from {len(C)} held-out calibration patches (5% FAR)")
det={m:S[m]<=T[m] for m in M}
for m in M: print(f"{m:10s} dwarfs found {int(det[m][pos].sum())}/{pos.sum()}   controls flagged {int(det[m][~pos].sum())}/{(~pos).sum()}")
for a,b in [('bump6','bump'),('bump6','isochrone'),('bump6','count')]:
    u=int((det[a]&~det[b])[pos].sum()); v=int((~det[a]&det[b])[pos].sum()); print(f"{a} vs {b}: {u}-{v} (p={binomtest(u,u+v).pvalue if u+v else 1:.3g})")
print("\nper dwarf (Y=found):"); 
for i in np.where(pos)[0]: print(f"  {R.name[i]:22s} "+" ".join(f"{m}={'Y' if det[m][i] else '.'}" for m in M))
