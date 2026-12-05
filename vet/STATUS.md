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

## UPDATE: verification FAILED: cand4 was a tile-edge artifact
Full-survey check (sweep-030p020-035p025, sha256 verified): window 124 stars vs 122.6 expected (z=+0.1);
v6 bump hunt on complete data z = 0.0-1.1 at 2/3/4/8'. Cause: blind search loaded one HEALPix tile at a time, so near
tile edges the ring was truncated (expected counts halved; classifier compared to a one-sided ring). cand6 likewise
discounted (also 8.6' from a redMaPPer cluster). Fix: scan_job6.py v6b pads each tile with its 8 neighbours and only
scores centres inside the tile. Blind search restarted from scratch -> bump/out_v6b.
