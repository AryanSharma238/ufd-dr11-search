import pandas as pd,ast,glob,sys
d=pd.concat([pd.read_csv(f) for f in glob.glob("/tmp/vo_*.csv") if open(f).read().strip()])
P=lambda s: ast.literal_eval(str(s).replace("np.float64",""))
for c in ["all","gal","star_blue_0.0_0.6","star_red_0.6_1.6","prof","star_g22-23.5","star_g23.5-24.5"]: d[c]=d[c].apply(P)
d["z_blue"]=d["star_blue_0.0_0.6"].str[2]; d["z_red"]=d["star_red_0.6_1.6"].str[2]; d["z_gal"]=d.gal.str[2]; d["peak"]=d.prof.str[0]/d.bg
n=d["star_g22-23.5"].str[0]+d["star_g23.5-24.5"].str[0]; m=d["star_g22-23.5"].str[1]+d["star_g23.5-24.5"].str[1]; d["z_mid"]=(n-m)/m.clip(lower=1)**0.5
d["z_all"]=d["all"].str[2]
from astropy.coordinates import SkyCoord; import astropy.units as u
d["absb"]=abs(SkyCoord(d.ra.values*u.deg,d.dec.values*u.deg).galactic.b.deg)
# corrected after Aqr II control (galaxy excess +7.8 from unresolved members): blue-dominated, gal < blue allowed
d["dwarf_like"]=(d.z_all>3)&(d.z_blue>4)&(d.z_blue>=d.z_red+3)&(d.z_gal<d.z_blue)&(d.peak>1.2)&(d.z_mid>3)&(d.absb>10)
print(len(d),"checked; dwarf-like:",int(d.dwarf_like.sum()))
print(d.sort_values("z_blue",ascending=False)[["name","ra","dec","rw","z_blue","z_red","z_gal","z_mid","peak","dwarf_like"]].head(6).round(2).to_string())
d.to_csv(sys.argv[1],index=False)
v=pd.read_csv("rubin/vetted.csv"); pd.concat([v,d[["ra","dec"]]]).to_csv("rubin/vetted.csv",index=False)
