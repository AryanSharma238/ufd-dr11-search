# Feeble-giant search with Gaia DR3 RR Lyrae (written before the catalogue was looked at), 2 Dec 2026
Stars: Gaia DR3 vari_rrlyrae (RRab and RRc), |b| > 8 deg. Distance from G: M_G = 0.32 [Fe/H] + 1.11 (Muraveva+2018),
[Fe/H] from the catalogue, else -1.5; G0 = int_average_g - g_absorption (else phot_g_mean_mag, no extinction, flagged).
Keep 25 kpc < d < 250 kpc. Exclude LMC (< 20 deg), SMC (< 10 deg), and the Sagittarius stream (galstreams Sgr tracks:
within 12 deg on sky AND within 30% in distance).
Search: log10(d) slices of width 0.15 dex, step 0.05. Sky: HEALPix nside 64 pixel centres. Aperture radii 1, 2, 3 deg.
Background: same slice, 15-deg disc density with the aperture removed. Significance: Poisson z of N in aperture.
Peaks: z >= 5 and N >= 6; merge peaks within 3 deg and 0.1 dex. Known-object test run WITHOUT masking known objects.
Motion test for each peak: members = aperture + slice; statistic = largest number of members within 0.4 mas/yr of
each other (members with pm errors < 0.6 mas/yr); compared with 300 random apertures of the same radius and slice
elsewhere on the sky (fraction doing as well = p_motion). A lead needs z >= 5, p_motion < 0.01, and no catalogued
match (known_objects.csv within max(1 deg, 5 r_half), OpenNGC galaxies, galstreams streams at matching distance).
Validation: must recover Antlia II and Crater II (the two known feeble giants) as z >= 5 peaks with p_motion < 0.01,
plus report every other known dwarf recovered.
