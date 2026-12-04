import pandas as pd, numpy as np, glob, sys
from scipy.stats import binomtest, beta
d=sys.argv[1]; C=pd.concat([pd.read_csv(f) for f in glob.glob(f'{d}/calib_*.csv')]); G=pd.concat([pd.read_csv(f) for f in glob.glob(f'{d}/grid_*.csv')])
M=['count','isochrone','bump','bump6','bump9a','bump9b']
def comb(D):
    out={}
    for m in M:
        P=[1-np.searchsorted(np.sort(C[f'{m}_{j}'].values),D[f'{m}_{j}'].values,side='left')/(len(C)+1) for j in range(3)]
        out[m]=np.min(P,axis=0)
    return pd.DataFrame(out,index=D.index)
Cs=comb(C); T={m:np.quantile(Cs[m],.05) for m in M}; Gs=comb(G.reset_index(drop=True)); G=G.reset_index(drop=True)
def ci(k,n): lo=beta.ppf(.025,k,n-k+1) if k else 0; hi=beta.ppf(.975,k+1,n-k) if k<n else 1; return f"{k/n:.0%} ({lo:.0%}-{hi:.0%})"
print(f"calibration patches {len(C)}, fakes {len(G)}")
names={'A':'canonical','B':'mixed old+young','C':'young metal-rich','D':'distance spread'}
for p in 'ABCD':
    S=G.kind==p; det={m:(Gs[m]<=T[m])[S] for m in M}; n=int(S.sum())
    b=int((det['bump']&~det['isochrone']).sum()); c=int((~det['bump']&det['isochrone']).sum())
    b2=int((det['bump']&~det['count']).sum()); c2=int((~det['bump']&det['count']).sum())
    for vv in ('bump6','bump9a','bump9b'):
        u=int((det[vv]&~det['bump']).sum()); v=int((~det[vv]&det['bump']).sum()); bi=int((det[vv]&~det['isochrone']).sum()); ci_=int((~det[vv]&det['isochrone']).sum())
        print(f"   {vv}: vs v4 {u}-{v} (p={binomtest(u,u+v).pvalue if u+v else 1:.3g}); vs isochrone {bi}-{ci_} (p={binomtest(bi,bi+ci_).pvalue if bi+ci_ else 1:.3g})")
    print(f"{names[p]:18s} n={n}: "+' | '.join(f"{m} {ci(int(det[m].sum()),n)}" for m in M)+
          f"\n   bump-only {b} vs isochrone-only {c} (p={binomtest(b,b+c).pvalue if b+c else 1:.3g}); bump-only {b2} vs count-only {c2} (p={binomtest(b2,b2+c2).pvalue if b2+c2 else 1:.3g})")
