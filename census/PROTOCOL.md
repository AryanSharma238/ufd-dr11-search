# DR11 satellite census -> dark-matter constraint (locked before results)

Goal: measure DR11's satellite detection efficiency everywhere, correct the observed
satellite count for it, and turn the corrected total into a dark-matter limit.

1. Selection function: inject fake dwarfs (same DELVE-census simulation as the v5
   injection test) over a grid of M_V [-1,-8], log r_half [1,3] pc, distance [10,300] kpc,
   at random positions in every searched DR11 tile (south and north). Run the locked v5
   pipeline with the same pass rules. Detection efficiency eps(M_V, r_half, d, sky).
2. Feeble-giant channel: the same is done for the RR Lyrae search (rrl/PROTOCOL.md), so
   low-surface-brightness systems are covered.
3. Observed sample: confirmed known dwarfs passing our rules + any vetted new candidate.
4. Inference: Poisson likelihood of the observed count given a satellite population model
   (luminosity function x radial profile) times eps; posterior on the total number of
   satellites (M_V<0, r<300 kpc).
5. Dark matter: compare with published CDM / WDM subhalo-abundance predictions to set
   a lower limit on the warm-dark-matter particle mass. Assumptions are stated, not tuned.
Nothing here is changed after seeing the census result; changes go in CHANGELOG with reasons.
