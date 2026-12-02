# Learned multi-channel satellite detector (novel finding method; locked before training)

Idea: the published searches each use ONE signal (a star-count excess, or RR Lyrae, or
Gaia motions) with hand-set cuts. We train ONE detector that combines all channels and
learns from simulated dwarfs injected into the real DR11 sky, so it knows the real noise.

Inputs per sky patch (about 0.5 deg box, several distance hypotheses):
 - DR11 star map filtered to the isochrone at each distance (g,r,i,z; no-i fallback)
 - colour-magnitude Hess residual vs local background
 - Gaia DR3 proper-motion clumpiness of matched stars + parallax consistency
 - RR Lyrae / blue horizontal branch counts at matching distance
 - nuisance maps: dust E(B-V), depth, star-galaxy confusion, mask fraction
Training: positives = DELVE-census fake dwarfs injected into real tiles (sizes, distances,
brightnesses drawn wide); negatives = real empty patches + known false-alarm types
(galaxy groups, dust edges, survey seams, NGC outskirts). Known real dwarfs are NEVER in training.
Tests (fixed now):
 1. Held-out fakes: recovered fraction vs locked v5 at equal false-alarm rate (McNemar).
 2. Held-out real dwarfs: must recover the known DR11 dwarfs v5 finds, and report the ones it adds.
 3. False alarms per 1000 sq deg on sky with nothing known.
Success = beats v5 on 1 and 3 without losing on 2. Then it is run on the whole footprint.
