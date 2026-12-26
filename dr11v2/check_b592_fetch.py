import sys,time,shutil,numpy as np,pandas as pd,fitsio
sys.path.insert(0,'run2/dr11'); import sweep
ra0,de0=234.88,10.06; R=0.25
COLS=['RA','DEC','TYPE','FLUX_G','FLUX_R','FLUX_IVAR_G','FLUX_IVAR_R','MW_TRANSMISSION_G','MW_TRANSMISSION_R','MASKBITS']
out=[]
for ra in (230,235):
  for de in (5,10):
    for att in range(5):
        try: p=sweep._ensure(sweep.fname(ra,de)); a=fitsio.read(p,columns=COLS); break
        except Exception as e: print('retry',e,flush=True); time.sleep(30)
    else: raise SystemExit('download failed %d %d'%(ra,de))
    x=(a['RA']-ra0)*np.cos(np.radians(de0))*60; y=(a['DEC']-de0)*60; k=np.hypot(x,y)<R*60
    a=a[k]; d={c:a[c] for c in COLS}; d['TYPE']=np.char.strip(a['TYPE'].astype(str))
    d=pd.DataFrame({c:(v if c=='TYPE' else np.asarray(v).astype(v.dtype.newbyteorder('='))) for c,v in d.items()}); d['file_ra'],d['file_dec']=ra,de; out.append(d); print(ra,de,len(d),flush=True)
pd.concat(out).to_csv('/tmp/b592_dr11.csv',index=False); print('DONE')
