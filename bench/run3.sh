cd /home/claude/ufd-dr11-search
(python bench/bench3.py calib 0 2 >> bench/v3_c0.log 2>&1; python bench/bench3.py real 0 2 >> bench/v3_r0.log 2>&1; python bench/bench3.py grid 0 2 300 >> bench/v3_g0.log 2>&1) &
(python bench/bench3.py calib 1 2 >> bench/v3_c1.log 2>&1; python bench/bench3.py real 1 2 >> bench/v3_r1.log 2>&1; python bench/bench3.py grid 1 2 300 >> bench/v3_g1.log 2>&1) &
wait
