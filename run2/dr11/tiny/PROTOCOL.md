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
## Threshold change 2026-12-01 22:35 (after a chance-rate test, applied to all tiles)
Chance test on 40 local DR11 tiles: star-centred 15" circles holding >=7 PSF stars occur 0-6 times per typical tile
by chance (mean 21 incl. crowded tiles). So 5-7-star clumps at z~5 are expected thousands of times sky-wide.
Leads now require z >= 7 (known-object recoveries at z>=7 in the test: Whiting 1 13.8, Fornax 1/2 8.3/9.0).
Peaks with 5 <= z < 7 are listed as low priority only. Lead t1804 (194.7566, +44.3192) rejected as consistent with chance.
## Dust cut 2026-12-01 23:40 (south main + tiny tile lists)
Unsearched tiles with >=50% of their area flagged E(B-V)>0.2 in the DELVE census map (bit 32) are dropped, as in the
census itself. Trigger: 7 low-latitude leads (Orion, Ophiuchus) all from patchy dust. Dropped lists saved alongside.
