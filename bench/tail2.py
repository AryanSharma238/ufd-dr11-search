import pandas as pd,numpy as np
from scipy.stats import genpareto
D=pd.read_parquet('/tmp/pilot/windows_masked.parquet'); N=D[~D.masked]
rng=np.random.default_rng(42); tiles=N.tile.unique(); half=set(rng.choice(tiles,len(tiles)//2,replace=False))
N=N.assign(half=np.where(N.tile.isin(half),'A','B'))
for sc,g in N.groupby('scale'):
  for fit,test in (('A','B'),('B','A')):
    Fz=g[g.half==fit].z.values; T=g[g.half==test]
    u=np.quantile(Fz,0.999); ex=Fz[(Fz>u)&(Fz<37)]-u; xi,_,sig=genpareto.fit(ex,floc=0); pu=(Fz>u).mean()
    sf=lambda z: pu*genpareto.sf(z-u,xi,0,sig)
    ts=np.quantile(Fz,[0.9999,0.99999])
    # tile block bootstrap of observed counts in test half
    cnt=T.groupby('tile').z.apply(lambda z: np.array([(z.values>t).sum() for t in ts])); C=np.vstack(cnt.values); nt=len(C)
    bs=np.array([C[rng.integers(0,nt,nt)].sum(0) for _ in range(400)])
    obs=C.sum(0); pred=np.array([sf(t)*len(T) for t in ts])
    lo,hi=np.percentile(bs,[2.5,97.5],axis=0)
    print(f'ch {sc:5} fit {fit}->{test} xi={xi:+.3f}: '+' | '.join(f't={t:.2f} pred {p:.0f} obs {o} [{l:.0f},{h:.0f}] {"OK" if l<=p<=h else "MISS"}' for t,p,o,l,h in zip(ts,pred,obs,lo,hi)))
