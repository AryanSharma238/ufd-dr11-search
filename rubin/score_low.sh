#!/bin/bash
cd /home/claude/ufd-dr11-search; V=$1; rm -f /tmp/vo_*.csv
for j in 0 1 2 3; do git fetch -q origin rubin/vetlow-$V-$j 2>/dev/null && git show FETCH_HEAD:rubin/vetlow_out_$j.csv > /tmp/vo_$j.csv 2>/dev/null; done
cp rubin/vetted.csv /tmp/vetted_bak.csv; python3 rubin/score.py rubin/vetlow_scored.csv; cp /tmp/vetted_bak.csv rubin/vetted.csv
python3 -c "
import pandas as pd; d=pd.read_csv('rubin/vetlow_scored.csv'); print('controls:'); print(d[d.name.isin([n for n in d.name])].pipe(lambda x: x[((x.ra-186.35).abs()<0.1)&((x.dec-4.44).abs()<0.1) | ((x.ra-338.48).abs()<0.1)&((x.dec+9.33).abs()<0.1)])[['name','ra','dec','z_blue','z_all','z_gal','z_mid','peak','dwarf_like']].round(2).to_string())
print(d[d.dwarf_like][['name','ra','dec','rw','z_blue','z_all','z_gal','z_mid','peak']].round(2).to_string())"
