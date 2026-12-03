# Benchmark v5 protocol (locked before running)
Identical to PROTOCOL_v4.md (same calibration seeds, same 500 fakes, same thresholds rule, 5% false alarms),
plus one new method: bump hunt v5 = CWoLa with a BDT ensemble (4 seeds x 3 folds; Finke et al. 2023),
features g, g-r, r-i, g-i, err_g, err_r, and working points 0.90/0.95/0.98 (max z, calibrated like all methods).
Primary questions: (1) bump5 vs isochrone per population (McNemar, two-sided);
(2) bump5 vs bump (v4) per population, to measure the upgrade. Claims only at p<0.05. No changes after results.
