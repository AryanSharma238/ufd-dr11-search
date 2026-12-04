# Benchmark v9 protocol (locked before running) — fresh seed set #3
Goal: close canonical-old and distance-spread gaps vs isochrone without templates.
bump6 = depth-matched, 95% working point (reference). bump9a = depth-matched, rank-sum over all window stars.
bump9b = depth-matched, tail-weighted sum (-log(1-u)) over all window stars. Same calibration (min-p over 2/4/8', 5% FAR).
Primary: bump9a/9b vs bump6 and vs isochrone on canonical and distance-spread (McNemar). Must not lose significantly on young/mixed.
