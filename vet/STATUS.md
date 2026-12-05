# Blind search v6: vetting status (first ~1,163 of 1,978 tiles)
Gate 0  |b| > 25 deg, z > 6, de-duplicated within 15'                        -> 68 hotspots
Gate 1  real star-count excess in window (Poisson > 3 sigma)                 -> 11 (incl. known Andromeda VI, M33 outskirts)
Gate 2  images + Hess-difference CMD + radial profile (vet/cmd_*.png)         -> 2 survivors
        rejected: coverage/depth edges (#0, #3, #8), smooth depth gradient (#7),
                  faint RED excess = background galaxy cluster signature (#1, #2, #5)
Gate 3  calibrated scores from all four benchmark methods (held-out v8 calibration) + isochrone distance scan
  cand4  RA 31.8531  Dec +21.2458  : all four methods p ~= 0.004 (more extreme than every calibration patch);
                                     isochrone excess ~5 sigma, broad over DM 18-20.5 (40-125 kpc), peak DM 20.5;
                                     centrally concentrated; excess = faint BLUE stars (g~24, g-r~0.3) = old turnoff colour.
                                     -> BEST CANDIDATE (not a detection: look-elsewhere effect not yet quantified)
  cand6  RA  7.8637  Dec +22.6672  : passes at 5% but isochrone weak (max 3.3 sigma at grid edge) -> weak
  Andromeda VI (positive control)  : passes all four strongly
