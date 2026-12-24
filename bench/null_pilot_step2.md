# Pilot step 2 — all-sky null from existing CWoLa scores (frozen config v1, commit c6e8447)
- Windows: 28.3M from 5,899 DR11-south tiles; after coverage cut 25.6M; masked (|b|<20, <15° LMC/SMC, <20' LVDB objects, big PGC galaxies, Abell/WHL/redMaPPer clusters) → 18.6M null windows in 5,027 tiles.
- Channels: density 1.5', density 3', CWoLa 6', CWoLa 12' (CWoLa 3' exists only in 26 full tiles; excluded).
- Tail model (GPD above 99.9th pct, two-way tile-split, tile-block bootstrap): VALIDATED only for CWoLa 6'. FAILS for density 1.5'/3' (extremes spatially clustered, halves disagree) and for CWoLa 12' (statistic saturates at z=37.05).
- Per pre-registered rule: no tail extrapolation; counting limits only. Best achievable with 5,027 tiles: ≤0.73 false-alarm tiles per 1,000 (95% CP, zero exceedances). 0.1/1,000 is NOT validated.
- Combined any-channel thresholds at k=1: density3 z>10.66, density1.5 z>7.31, CWoLa6/12 saturated → 2 null tiles, 0.40/1000 (95% upper 1.44/1000).
- Contaminants found in the "null" top tails: (1) Sagittarius stream/core direction (RA≈290–298, Dec≈−28…−32, e.g. tile 9128); (2) known dust-hole patch RA 244–253, Dec −10…−19; (3) saturated CWoLa 6'/12' windows (galaxy groups/clusters not in catalogues).
- Required before step 3: store uncapped statistic (−log10 p) in the scan; extend null mask (Sgr stream footprint, reddening-gradient mask); scrambled-sky controls (step 3) to get a contamination-free null.
