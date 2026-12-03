# Benchmark v4 protocol (locked before running)
Methods: star counts, isochrone matched filter (12 Gyr, Z=0.0001 template, DM 16-23), CWoLa bump hunt v2 score.
Patches: radii 2', 4', 8'; ring 2r-4r; bright-star zones (MASKBITS 1, 11) removed for every method.
Calibration: 300 random control patches (DR11 south, >=0.5 deg from known objects), separate from test patches.
Each method/size -> empirical p-value against calibration; combined score = minimum p over sizes;
detection threshold = 5th percentile of combined calibration score (5% false alarms) for every method.
Fakes: 500, four populations x 125, M_V U[-5.5,-2.5], D U[40,150] kpc, r_h log-U[20,200] pc, survey noise and depth applied:
  A canonical: 12.5 Gyr, Z=0.0001
  B mixed: half the mass canonical + half young (1-2 Gyr, Z=0.004)
  C young metal-rich: 0.3-1 Gyr, Z=0.006-0.01
  D distance spread: canonical, each star's distance modulus scattered by +/-0.5 mag (debris depth)
Primary result: paired comparison bump vs isochrone per population (McNemar, two-sided), recovery with 95% CIs.
Success claim only if bump > isochrone with p<0.05 in a population; otherwise report tie/loss as is.
No rule above changes after results are seen.
