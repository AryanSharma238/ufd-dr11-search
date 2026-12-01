# Tiny-object mode (written before any result)
Stars: same DR11 star rows as v5 (PSF, S/N g,r>5, dereddened g<24.5), main+no-i caches; additionally drop stars with
MASKBITS bit 1 (BRIGHT) or bit 11 (MEDIUM), since bright-star halos fake small clumps.
Distances m-M 16.0-22.0 step 0.5. For each: keep stars inside the authors' simple isochrone path (12 Gyr, Z=0.0001, g,r).
Statistic: at every kept star, N = kept stars within 15"; background rate from stars 60"-180" from that star (local);
significance = Poisson z of N given expected = rate * area(15"). Peak = local maximum; merge peaks within 30" across distances.
Detection: z >= 5 and N >= 5. Report all with 4 <= z < 5 as below-threshold.
Vetoes kept as flags (not deletions): galaxy (non-PSF) excess within 15" (z>=3); OpenNGC/known match within 1'.
Test: recovery of known compact Milky Way objects (rhalf<1.5', m-M<23) with cached data; false hits = unflagged
detections not near known objects, counted per tile on the same tiles.
- fix (before any result): maskbits as numpy array (pandas Series >> failed)
- memory fix (same counts): return_length=True; one process
## Vetting rule added 2026-12-01 19:58 (after the first tiny lead, applied to all leads equally)
Luminosity-function check: a lead must have >=2 members within 15" at least 1 mag brighter than the local g limit
(g < depth10_g - 1). Leads made only of faint-limit sources are rejected as background galaxy groups or noise.
First rejected this way: tile 3339 (212.729, +26.661).
