#!/bin/bash
cd /home/claude/ufd-dr11-search; G=repos/AryanSharma238/ufd-dr11-search
R=$(gh api "$G/actions/workflows/rubin_vet_low.yml/runs?per_page=1" --jq '.workflow_runs[0].id'); S=$(gh api $G/actions/runs/$R --jq .status); echo "sweep run $R $S"
rm -f /tmp/vo_*.csv; for j in 0 1 2 3; do git fetch -q origin rubin/vetlow-$R-$j 2>/dev/null && git show FETCH_HEAD:rubin/vetlow_out_$j.csv > /tmp/vo_$j.csv 2>/dev/null; done
[ -f rubin/vetlow2_prev.csv ] && cp rubin/vetlow2_prev.csv /tmp/vo_prev.csv
cp rubin/vetted.csv /tmp/vb.csv; python3 rubin/score.py rubin/vetlow2_scored.csv > /tmp/l2.txt 2>&1; cp /tmp/vb.csv rubin/vetted.csv; head -1 /tmp/l2.txt
python3 - <<'PY'
import pandas as pd; d=pd.read_csv("rubin/vetlow2_scored.csv"); h=d[d.dwarf_like]
if len(h): print(h[[c for c in ['name','ra','dec','rw','z_blue','z_red','z_gal','z_all','z_cmd','peak','debv','ebv','absb'] if c in h]].round(3).to_string())
PY
if [ "$S" = completed ]; then
  python3 - <<'PY'
import pandas as pd; a=pd.read_csv("rubin/low_z_cands2.csv"); d=pd.read_csv("rubin/vetlow2_scored.csv")
d.to_csv("rubin/vetlow2_prev.csv",index=False); rest=a[~a.name.isin(d.name)]; rest.to_csv("rubin/low_z_cands2_rest.csv",index=False); print("remaining",len(rest))
PY
  git add rubin/low_z_cands2_rest.csv rubin/vetlow2_prev.csv rubin/vetlow2_scored.csv; git commit -qm "sweep2 remainder"; git push -q origin main; sleep 5
  [ "$(tail -n +2 rubin/low_z_cands2_rest.csv | wc -l)" -gt 0 ] && gh api -X POST $G/actions/workflows/rubin_vet_low.yml/dispatches -f ref=main -f 'inputs[cands]=rubin/low_z_cands2_rest.csv' && echo "sweep relaunched"
fi
