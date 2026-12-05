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

## v6b vetting (first ~974 tiles), gates G1-G6 on complete data
Round 1 (top 47 hotspots): 0 new pass (hot7 = M33 disk). Round 2 (397 hotspots z>5, |b|>20): 3 pass + known recoveries.
Blind recoveries passing every gate: Centaurus I (known UFD, 0.4'), NGC 3109, M33 disk.
Unknown survivors:
  h5_361 RA 234.4618 Dec -83.7831: compact excess (z_star 6.9), dust matched, ring complete; excess is faint & RED
          (g 22-24, g-r 1.3-1.6) -> most likely a background galaxy cluster. Gaia PM: no clump (4 vs 1).
  h5_211 RA 297.4660 Dec -30.6333: compact spike <2' (z_star 5.3); excess includes blue turnoff-like stars g~21,
          g-r~0.25 (DM~17, ~25 kpc, Sgr-stream distance). Gaia PM clump weak (10 vs 4.7, max over trials) and no
          excess of Gaia-bright stars -> UNCONFIRMED; adjacent coverage hole. Needs deeper data to settle.
Centaurus I control: Gaia PM clump 15 vs 0.7 at (-0.01,-0.14) mas/yr — test works on a real satellite.
