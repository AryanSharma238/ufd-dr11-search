# Survey candidate verification summary
Euclid DR1 (~90% of tiles): 87 candidates verified (41 + 46), 0 survive. All explained: no stellar excess (most),
  Fornax dSph outskirts, M81 group, Fornax galaxy cluster (NGC 1399), X-ray galaxy clusters, faint-only galaxy excess.
SMASH DR2 (~83% of tiles, outside LMC 8 deg / SMC 4 deg bodies): 43 candidates verified, 2 passed all 5 star gates:
  c591 (31.157, -73.365): inside Gaia cluster HSC 2465 (Hunt & Reffert; centre 6.9', r50 ~8.7') -> known.
  c520 (35.102, -68.168): passed all gates + Gaia DR4 motion support, no catalogued cluster (Bica 2020, Hunt & Reffert
        2023/24, SIMBAD); smooth extended profile. KILLED by independent DELVE DR3 morphology: stars 86 vs 97.5 expected
        (no excess), galaxies 1055 vs 959 (z=3.0) -> SMASH 'prob' misclassified compact galaxies; image shows an
        uncatalogued background galaxy group (elliptical + companions). Not a dwarf.
Lesson -> pipeline: add an independent-survey morphology gate (DELVE spread_model) for SMASH/DR11 candidates.

## Euclid multi-scale (2/4/8/16') batch 2: 129 candidates
3 pass all 5 star gates: Eridanus II outskirts (13.9'), NGC 2976 (10.8'), and c104 (201.89, +67.50, 16' scale, unknown).
c104 KILLED by independent surveys: Pan-STARRS stars g<22 708 vs 694 (z=0.5), Gaia DR4 334 vs 333.5 (z=0),
  Pan-STARRS galaxies 1030 vs 950 (z=2.6) -> background galaxy overdensity passed by Euclid's point-like flag.
Rule change: 'known' match radius now max(10', 2 x window) (multi-scale windows sit on known dwarfs' outskirts).

## Batch: Euclid multi-scale batch 3 (135) + Gaia DR4 batches 3 (33) and 4 (42)
Gaia b3: only M83 passes (known). Gaia b4: only c92 = NGC 1316 (Fornax A) globular-cluster system (known; also explains Euclid c5).
Euclid MS b3: 3 passed all star gates, all killed by independent surveys:
  c43  (75.25, -29.37, 16'): DELVE stars g<22 866 vs 862, Gaia 504 vs 541; Pan-STARRS 'star' excess offset by galaxy deficit (class swap).
  c187 (70.33, -65.45, 4'):  DELVE stars 1249 vs 1352 (none), DELVE galaxies 2080 vs 1832 (z=5.7) -> background galaxy cluster; SIMBAD galaxies.
  c218 (71.24, -52.70, 16'): DELVE stars g<22 846 vs 901, Gaia 525 vs 558 -> no bright-star excess.
  c264 (26.53, -43.57, 4'): DELVE stars 63 vs 60 (z=0.4), SkyMapper 12 vs 9.9 -> no stellar excess. Killed.

## Euclid MS batch 4 + Gaia batch 5
32 Euclid + 1 Gaia new candidates verified; see euclid_ms_verified_batch4.csv, gaia_verified_batch5.csv.

## Blind-spot re-test (all surveys): 4909 z=4-5 / near-known hotspots, deep LS DR10 old-star test
224 deep excesses -> 190 inside big systems (LMC/SMC/Sgr/LVDB), 18 catalogued galaxies/GCs, 10 bulge gradients,
4 star/galaxy swaps, F (126.196,+42.044) = bright-star halo artifact (image), C (49.895,-34.985) flat profile. 0 new.

## Euclid multi-scale COMPLETE (1061/1061). Batch 5 (112): 2 PASS, both killed by deep LS + Gaia:
c378 (79.294,-48.041,16'): old-star 976 vs 921 (+1.8), flat profile, Gaia +0.4. c409 (46.065,-51.956,8'): 183 vs 177 (+0.4), Gaia +0.1.

## Gaia batch 6 (207/379 verified; shards time-limited): 8 PASS, 0 new
c16, c14, c239 = inside LMC; c43 = inside SMC; c1 = NGC 253. c246, c84, c186 (l=1-15, b=+20-22, Ophiuchus):
dust holes, E(B-V) centre 0.45-0.51 < ring 0.48-0.70. -> Gaia vetter needs dust-gradient gate + LMC/SMC exclusion.
## Low-latitude DR11 (481/3607 so far): 1 PASS = lb515 = Melotte 66 (open cluster, 1.6'). Open-cluster catalog now required.
## Low-latitude, 1323/3607 checked: 3 PASS, 0 new
lb515 = Melotte 66 (OC, 1.6'); lb143 = NGC 2243 (OC, 3.3');
lb2753 (216.611,-48.041) = r-band coverage artifact: 100% of window stars have r imaging vs 40-56% in ring; Gaia 705 vs 713 (no excess).
New gate G3b: |frac(NOBS_r>0) window - ring| < 0.2 (lb2753 0.485 fails; NGC 2243 0.10 and Cen I 0.10 pass).

## Rubin EDP2 (dp2.Object, ~4400 deg2 well-filled, 1548 nside-32 tiles)
Validation (fixed adapter: NULL refExtendedness kept via r_extendedness; i-band optional): Aqr II rank 1/6993 in tile (z=5.89),
Vir III z=4.54 (rank 15), Aqr III z=3.06, Psc II z=1.91 (183 kpc). Rubin vetter controls: Aqr II blue-star excess +10.7, Vir III +11.1.
First 6 unknown top windows: r1,r3 red/galaxy-cluster pattern; r2,r5,r6 no excess; r4 (186.564,+5.480) blue excess +4.1 = galaxy group
Z 42-101 / LEDA 1283936 / AGC 227964 at z=0.014 (0.24'). 0 new.
Rubin batch 1 (136/1548 tiles): 27 candidates, 0 dwarf-like (blue-star excess >4 with no galaxy excess and peaked profile);
strongest R5058_14 (5.92,+9.36) & R5309_4 (352.47,+8.29) = galaxy clusters (gal excess z=+15, +12).
Rubin batch 2 (204 tiles): 83 candidates, 1 dwarf-like by colour test: R5825_61 (5.052,+2.155): excess only at g 24.5-25.8 (+6.6),
none at 22-24.5, flat profile; 5.6' from ACT-CL J0019.8+0210 (z=0.856) -> faint cluster galaxies. Criterion added: star excess
at g 22-24.5 must be > 3 (Aqr II +9.1, Vir III +5.0). 0 new.
Rubin batch 3 (362 tiles): 149 candidates, 1 passed colour+mid-mag test: R5378_0 (186.06,+7.28) = globular-cluster system of
giant Virgo elliptical NGC 4365 (4.1'); R5506_1 (184.79,+5.81) = NGC 4261 group (MCXC J1219.2+0547); R5378_10 = NGC 4365/4343 halo.
New rule: flag candidates within 25' of any galaxy with major axis > 2' (GC systems mimic UFDs at Rubin depth). 0 new.
Rubin batch 4 (476 tiles): 117 candidates (vet now 10 parallel shards), 0 dwarf-like. Near-miss R6705_22 (318.651,-5.480):
blue +14.6 but excess only at g>23.5, flat profile over 8' -> coadd depth variation. Top-z R7332_7 (281.29,-11.97) gal +45 = cluster/low-b.
Rubin batch 5 (512 tiles): 91 candidates, 0 dwarf-like (top blue excesses near l~10,b~+12 with flat profiles = bulge-side gradients).
Rubin batch 6 (86 candidates): 0 dwarf-like. FIX: Rubin TAP allows 12 concurrent queries per user; 20 search + 10 vet jobs exceeded it,
and the adapter recorded failed tiles as empty -> 151 well-covered tiles silently skipped. Now 10 search + 2 vet jobs, 40 retries with
backoff, failed tiles raise (never written), collector deletes empty files for tiles with >=30 Rubin patches. 151 tiles queued for rescan.
Rubin batch 7 (422 tiles): 93 candidates, 0 dwarf-like (top R7330_15 (275.25,-11.57): galaxy excess +34, low-b field).
Rubin batch 8 (454 tiles): 66 candidates, 0 dwarf-like (top signals all with galaxy excess +14 to +24, low-b crowded fields). Tile queue reordered: high |b| first (494 tiles |b|>30 left).
Rubin batch 9 (524 tiles): 54 candidates, 0 dwarf-like (top: tile 7460 near (283,-12), low-b, galaxy excess +15 to +50).
Rubin batch 10 (561 tiles, high-|b| fields): 18 candidates, 0 dwarf-like.
Rubin batch 11 (616 tiles): 13 candidates. R7733_3 (331.54,-14.51) passed colour test (blue +20) but ALL objects 8598 vs 8669 (-0.8): +1129 'stars' = -1007 'galaxies' -> star/galaxy classification swap (sharper-seeing patch). New criterion: total-object excess z_all>3 (Aqr II +11.3, Vir III +9.3). 0 new.
Rubin batch 12 (641 tiles): 12 candidates, 0 dwarf-like.
Rubin batch 13 (665 tiles): 11 candidates, 0 dwarf-like.
Rubin batch 14 (672 tiles; search run 3 ended at 6h, relaunched): 1 candidate, 0 dwarf-like.
Rubin batch 15 (686 tiles): 3 candidates, 0 dwarf-like. Search rate limited by compute on dense tiles (~40 min each), not TAP; next relaunch uses 18 jobs (query-refusals handled by retry/raise).
Rubin batch 16: 18 candidates, 0 dwarf-like
Rubin batch 17: 10 candidates, 0 dwarf-like
Rubin batch 18: 17 candidates, 0 dwarf-like
Rubin batch 19: 37 candidates, 0 dwarf-like
Rubin batch 20: 6 candidates, 0 dwarf-like
Rubin batch 21: 40 candidates, 0 dwarf-like

## Rubin: criterion correction + low-threshold sweep
Aqr II control has galaxy excess +7.8 (unresolved members) -> old rule z_gal<3 would reject a real dwarf. New rule: z_blue>4, z_blue>=z_red+3,
z_gal<z_blue, z_mid>3, z_all>3, peak>1.2, |b|>10. Rescored all 1215 Rubin candidates: 8 pass = NGC 7492, M72 (x2), AM 1, Aqr II (known);
NGC 4365 GC system; R7330_15 (b=+1.4, molecular cloud) and R7460_8 (b=-5.2) plane fields. 0 new.
Scan threshold z>5 missed Vir III (scan 4.54, vet +11): now vetting all 3752 |b|>25 hotspots with 3.5<z (rubin_vet_low.yml, 4 shards).
Rubin batch 22: 108 checked; dwarf-like: 0
Low sweep 3077/3752 scored; Vir III control 3.2' off-centre: blue +7.4, total +10.6 but gal +9.9 > blue -> fails strict rule.
Looser rule (gal < blue+4) admits 2 new: R7192_17 (248.88,-10.69) = galaxy group [LH2011] 1511 z=0.028 (6.7');
R9261_4 (307.77,-29.63) = excess at all mags/colours incl. bright & red, flat 12' plateau, neighbours also high -> coadd depth patch.
Plain counts cannot separate weak dwarfs (Aqr II blue/gal 1.21) from depth patches (1.11): next = CMD/isochrone-sequence test. 0 new.

## Template-free confirmation: CMD-concentration z_cmd (rubin/cmdconc.py)
Max Poisson z over compact (g-r, g) boxes, window vs background, normalised by off-window nulls. No isochrone assumed.
Validation: NGC 7492 115.7, Aqr II 17.2, Vir III 9.4 | depth patches R9261_4 0.1, R6705_22 0.9 | galaxy group R7192_17 1.6 |
class swap R7733_3 14.8 but total -1.6. Rule: z_cmd>5 AND z_all>3 AND |b|>10 (+ known/big-galaxy/cluster checks).
Re-running all 527 prior Rubin candidates with total & star excess >3 at |b|>10 (rubin/cmd_rerun.csv).
R8596_12 (236.224,-24.151; b=+23.8): blue +8.2, red +1.2 but faint-end DEFICIT -6.8, bumpy profile; 12' from molecular cloud PGCC G346.00+23.97; E(B-V) centre 0.44 vs ring 0.24-0.39 -> dust artifact. Added Rubin dust gate: |debv|<0.03 and E(B-V)<0.3 (per-object ebv). Low sweep COMPLETE (3752): 0 new.
CMD re-run of 527 prior candidates: 28 pass z_cmd>5 & total>3 -> recovered NGC 7492, M72, AM 1, M30, Aqr II, Aqr I, UGC 7636 region;
Virgo GC systems (NGC 4365/4261); 7 on redMaPPer/Abell clusters; 2 galaxy-dominated; 1 dusty (E(B-V) 0.54); 2 marginal galaxy-heavy;
R6978_94 flat 12' plateau. Batch 24: R7850_128 galaxy-dominated; R9640_136 (292.607,-33.596): z_cmd 9.15, blue +7.7, gal +0.6, dust flat,
central peak -- BUT Gaia G<20.7 612 vs 591 (+0.9) and DECam DR11 (masked) g<22 839 vs 861, 22-23.5 737 vs 767, flat profile 30-33/arcmin2;
several G=10-12 stars within 8' -> Rubin-only bright-star artifact. 0 new. Independent-survey confirmation is mandatory for every Rubin pass.
Rubin batch 25: 178 candidates, 0 dwarf-like (z_cmd+dust rule).
Rubin batch 26: 2 candidates, 0 dwarf-like
Rubin batch 27: 380 candidates, 1 pass (R9384_193 291.679,-31.288; z_cmd 6.7, peak 1.12, 6.9 deg from Sgr core) -> Gaia 732 vs 748 (-0.6), DECam DR11 g<22 -1.0, 22-23.5 +0.7, blue +1.1, total 0.0 -> not confirmed. 0 new.
Rubin batch 28: 400 candidates, 0 dwarf-like.
Rubin batch 29: 395 candidates, 1 rule pass R9126_150 (287.00,-29.06): blue +1.5, gal +5.9>blue, flat (peak 1.00), 3.4 deg from Sgr core (Sgr main body). 0 new.
Rubin batch 30: 120 candidates, 0 dwarf-like.
Rubin batch 31: 15 checked; dwarf-like: 0
Rubin batch 32: 300 checked; dwarf-like: 3
  batch 32 passes rejected: R9380_105/R9380_111 inside Sgr dSph body (2.3 deg), red>=blue, gal>blue; R9108_284 red-dominated, flat.
Rubin batch 33: 376 checked; dwarf-like: 0
Rubin batch 34: 521 checked; dwarf-like: 0
Rubin batch 35: 290 checked; dwarf-like: 0

## Local Group host satellites (Rubin, i<25.6) — NGC 6822, IC 1613 (Sextans B: host not covered, dropped)
NGC 6822: 3.3M point sources, g/r/i; host control z=15.0 (core <4' unresolved by Rubin); no peaks >8.2 inside the field (top ones at 164-168', field edge).
IC 1613: 362k sources, i-band only (g 0%, r 9%); host control z=22.2. Top peak (16.453,+2.772), 42' NE, z=25.6, 18.5 vs 3.8/arcmin2, faint i 23.5-25.6
-> two DESI Legacy galaxy clusters z~0.65 at 2.1' and 5.4' (Zou+2021), DECam DR11 PSF g<24 +1.7, z<23 -0.4, red galaxies +3.3 -> galaxy cluster. 0 new.
Batch 35: 290, 0. Low sweep 2: 913/14903 scored, 0.
Rubin batch 36: 81 checked; dwarf-like: 0
Batch 36: 81, 0. Sweep 2: 1633/14903 scored; 1 rule pass M8877_831 (305.93,-25.84): gal +4.3 > blue +3.7, flat (1.04), z_cmd 5.4 -> rejected. 0 new.
Rubin batch 37: 506 checked; dwarf-like: 4

### Rubin batch 37 + sweep 2 (2026-12-12 ~23:00 UTC)
- Sweep 2: 2552/14903 scored, 3 rule passes. M8490_2497 (298.201,-22.091, z_cmd 38.9) = Sagittarius II (known, 2' off) — pipeline recovery. M7733_1895: galaxy deficit -9.7 (classification swap); DECam DR11 null (PSF g<22 z=+1.6, blue z=+0.3, all z=+0.5, Gaia z=+1.3) → reject. M8877_831 previously rejected.
- Batch 37: 506 checked, 4 passes. R8359_394, R8359_504: flat profiles (peak 1.10) → reject. R8996_361 (Sgr body, 2.4° from M54) and R9507_182 (z_all 35, z_gal 22.8): DECam DR11 check running.
- Tiles done 1136/1548; batch 38 (556) vet launched.
- R8996_361 (282.408,-28.380): DECam DR11 null (PSF g<22 z=+1.3, blue z=+1.0, all z=-4.0, Gaia z=+1.1, flat profile) → Sgr-body/crowding fluctuation, reject.
- R9507_182 (279.902,-33.697): DECam DR11 null (PSF g<22 z=-0.7, all z=-2.0, Gaia z=-1.3) → reject. Batch 37 total: 0 new.
Rubin batch 38: 556 checked; dwarf-like: 1

### Rubin batch 38 + sweep 2 (2026-12-13 ~01:30 UTC)
- Sweep 2: 4098/14903 scored; new passes M6721_3954 (galaxy 12.4 > blue 6.2, peak 1.10) and M9387_3986 (galaxy 6.6 > blue 2.0, peak 0.96) → reject. Sweep relaunched on remaining 10805.
- Batch 38: 556 checked, 1 pass: R9124_107 (281.969,-28.531; Sgr body, |b|=11.9) galaxy excess 89 > blue 77, z_cmd only 5.7 → reject (crowded/artifact). 0 new.
- Tiles 1200/1548; search relaunched; batch 39 (836) vet launched.
Rubin batch 39: 836 checked; dwarf-like: 2

### Rubin batch 39 + sweep 2 (2026-12-13 ~04:10 UTC)
- Sweep 2: new pass M9003_5612 (peak 1.00, flat) → reject.
- Batch 39: 836 checked, 2 passes. R8985_596 (252.253,-27.713; |b|=10.9, E(B-V)=0.26): galaxy 29.5 > blue 21.2 → reject. R8230_766 (289.378,-19.505): peak 1.12 flat, galaxy 6.7 > blue 6.5 → reject. 0 new.
- Tiles 1239/1548; batch 40 (447) vet launched.
Rubin batch 40: 447 checked; dwarf-like: 0

### Rubin batch 40 (2026-12-13 ~05:35 UTC)
- Batch 40: 447 checked, 0 passes. Sweep 2: no new passes. Tiles 1262/1548; batch 41 (299) vet launched.
Rubin batch 41: 299 checked; dwarf-like: 1

### Rubin batch 41 (2026-12-13 ~07:10 UTC)
- Batch 41: 299 checked, 1 pass: R9251_93 (280.88,-29.90; Sgr body, |b|=11.6) galaxy 30.7 > blue 24.6, z_cmd 5.6 -> reject.
- Sweep 2: new pass M7471_7244 (313.323,-12.525) = NGC 6981 (M72), known GC 2.5' away -> pipeline recovery.
- cycle.py was OOM-killed during step; reran alone (tiles 1286/1548, 224 new), cancelled stale vet run, relaunched batch 42 vet.
Rubin batch 42: 224 checked; dwarf-like: 0

### Rubin batch 42 (2026-12-13 ~08:15 UTC)
- Batch 42: 224 checked, 0 passes. Sweep 2: no new passes; relaunched on remaining 6692. cycle.py OOM again inside step.sh; reran alone (tiles 1288/1548, 50 new), redispatched batch 43 vet.
Rubin batch 43: 50 checked; dwarf-like: 0

### Rubin batch 43 (2026-12-13 ~09:30 UTC)
- Batch 43: 50 checked, 0 passes. Tiles 1297/1548; batch 44 (65) vet launched.
Rubin batch 44: 65 checked; dwarf-like: 0

### Rubin batch 44 (2026-12-13 ~10:55 UTC)
- Batch 44: 65 checked, 0 passes. Sweep 2: no new passes.
- Fixed cycle.py OOM (filter z>5 per file before concat). Tiles 1303/1548; batch 45 (91) vet relaunched.
Rubin batch 45: 91 checked; dwarf-like: 0

### Rubin batch 45 (2026-12-13 ~12:20 UTC)
- Batch 45: 91 checked, 0 passes. Sweep 2: no new passes. Tiles 1304/1548; batch 46 (30) vet launched.
Rubin batch 46: 30 checked; dwarf-like: 0

### Rubin batch 46 + remaining-tile diagnosis (2026-12-13 ~14:00 UTC)
- Batch 46: 30 checked, 0 passes. Sweep 2: no new passes. Tiles 1305/1548.
- The ~243 unsearched tiles return 0 stars because they lack g and/or r photometry in DP2. Sample of 12: 7 single-band (r, i or z only), 5 with 2-3 bands (g+i; r+i+u; i+z(+y)). Single-band tiles cannot carry a CMD search; multi-band ones need a colour-adaptive adapter (not yet built). The g/r search is effectively complete at ~1305 tiles.
Rubin batch 47: 40 checked; dwarf-like: 0

### Rubin batch 47 + colour-adaptive run (2026-12-13 ~15:10 UTC)
- Batch 47: 40 checked, 0 passes; 0 new candidates; g/r search complete at 1305/1548 tiles (relaunch cancelled). Sweep 2: 12577/14903 scored, no new passes.
- Built surveys/rubin_dp2c.py (uses best 2-3 bands present per tile) and launched rubin.yml on the 243 remaining tiles (out rubin/out_color, run 49124670597).

### Colour run fix (2026-12-13 ~16:30 UTC)
- First dp2c run crashed on every multi-band tile (missing e1 column); 60 tiles were single-band skips. Fixed and relaunched (run 49133394927). Sweep 2: no new passes.

### Colour-adaptive run, partial (2026-12-13 ~18:50 UTC)
- Run 49133394927: 179/243 tiles returned so far, 128 with output. 39 merged z>5 detections; top = IC 1613 (known, 6.6'). 
- DECam DR11 + Gaia on top 8 unknowns — all null: (230.935,-35.329) blue z=+3.2 but PSF g<22 +1.5, Gaia 0.0, flat profile; (236.770,-13.981), (16.841,-2.950), (19.379,16.214), (13.300,9.827), (15.532,16.224), (10.876,13.748), (296.023,-8.919) all |z|<2 in stars & Gaia. 0 new.
- Sweep 2: 14210/14903; new pass M8597_13531 (galaxy>blue, peak 1.04) → reject.

### Colour-adaptive run COMPLETE + sweep 2 COMPLETE (2026-12-13 ~21:00 UTC)
- dp2c run: 243/243 tiles, 183 with ≥2 usable bands. 483 merged z>5 detections. 387 at |b|>10; of 155 at |b|>15, 128 lie in the Lupus molecular-cloud box (l 325-350, b 8-25) = patchy-dust fakes; rest are IC 1613 outskirts (known) or marginal z 5-7.
- DECam DR11 + Gaia on 9 more: (237.110,-13.681), (237.518,-13.348), (18.249,17.224), (17.480,17.058), (11.883,-7.147), (14.634,8.186), (53.647,-49.241), (68.266,-48.441) all null in PSF stars and Gaia (|z|<2); (16.217,15.681) excess is galaxies (all +7.3, PSF +0.4) → background group. 0 new.
- Sweep 2 finished: 14903/14903, no new passes beyond those rejected.
- STATUS: every Rubin DP2 tile with ≥2 bands has been searched and vetted. Result: 0 new satellites; known recoveries incl. Sgr II, M72, NGC 7492, Aqr II, Vir III, IC 1613.

### Rubin injection–recovery (2026-12-15)
- 300 synthetic old metal-poor dwarfs (12 Gyr, Z=1e-4; M_V −1…−5, 25–400 kpc, r_h 15/40/100 pc, 4 fields each) injected into real DP2 fields (|b|>30, >1° from known objects), scanned with the identical CWoLa scan; 289 usable (11 fields empty). Model used only for injection; search stays template-free.
- Same centres without the fake: false-alarm rate 1.4% (z>5). 
- Recovery (scan z>5): ~100% for M_V ≤ −3 out to 100 kpc (r_h ≤ 40 pc); M_V −5 recovered to 200–400 kpc; M_V −2 complete to 50 kpc; M_V −1 only within ~25–50 kpc for compact objects. Extended (100 pc) systems lose ~1 mag of reach. Files: rubin/inj/results.csv, rubin/inj/recovery.png. Caveat: scan-stage recovery only (vetting stage not re-applied to injections).

### CWoLa vs isochrone on Rubin injections (2026-12-15)
- 36 on-template (12 Gyr, Z=1e-4) + 36 off-template (3 Gyr, Z=0.002) fakes, paired fields, M_V −2/−3/−4, 50/100/200 kpc, r_h 40 pc; 360 null centres. Same windows/rings/scales/grid for both.
- Isochrone matched filter has heavy-tailed nulls (31% of nulls z>5) → needs z>8.7 (5% FA) / 14.9 (1% FA); CWoLa nulls are near-Gaussian (5.3% > 5).
- Equal 5% FA: on-template iso 0.81 vs CWoLa 0.58; off-template CWoLa 0.75 vs iso 0.67.
- Equal 1% FA: on-template iso 0.56 vs CWoLa 0.44; off-template CWoLa 0.64 vs iso 0.36.
- Verdict: isochrone wins when its template is right; CWoLa wins when the population differs from the template (largest gap at strict false-alarm). Small samples (±0.08). Files rubin/inj/cmp_results.csv, cmp.png.

### Gaia DR4 RR Lyrae search (2026-12-16)
- Gaia DR4 (released 2026-12-02) vari_rrlyrae ⨝ gaia_source, G>17: 164k; after RUWE<1.4, |b|>15, D>25 kpc, outside LMC/SMC/Sgr core: 23,390.
- Template-free 3D+kinematic clump test (companions within 100 pc, |Δdm|<0.25, pm-consistent, vs 0.3–1.5 kpc annulus). Recovers Sculptor, Draco, UMi, Sextans, Carina, Boötes I, Sgr II (5 RRL), Laevens 3, NGC 2419, Pal 3, Pal 15 etc.
- Best unknown clump z=3.7 (not significant for ~23k trials). 5 isolated distant RRL pairs (41–68 kpc) checked in DECam DR11 + Gaia: all null. 0 new.

### Gaia DR4 proper-motion search: finishing (2026-12-17)
- Started a duplicate all-sky Gaia DR4 run by mistake (an earlier run already covered 6968/8076 tiles with PM features); cancelled it and reverted.
- Now: (1) vetting the 172 unverified batch-6 candidates (vetgen tag gaia6rest); (2) scanning the remaining 1108 unscanned Gaia tiles.

- Gaia b6 rest (partial 72/172): c248 (37.670,-73.899) = Magellanic Bridge cluster/association BS246 (1.9') + ICA53 association (4.3') + OGLB 30, Bica+2020 -> known.

- Gaia b6 rest2 (30/48 so far): c407 (43.358,-73.499) real stellar excess in DR11 (PSF g<22 z=+6.0, blue +4.6, Gaia +3.8) = Magellanic Bridge association ICA65sw (Bica+2020, 1.4', 7' size) -> known. c532 (258.983,-1.227; l=20,b=+20.5) DR11 null (PSF +0.7, Gaia +1.7) -> reject.
- Gaia batch 7 (109/205 so far): g7_50 (192.767,41.110) = M94 (NGC 4736) -> known.

- g7_81 (248.313,-18.643; l=358.8,b=+19.4, Oph clouds): DECam DR11 PSF g<22 867 vs 868 (z=0.0), flat profile; only Gaia-matched counts excess (z=+6.2) -> Gaia scanning/completeness artifact, reject.
- Gaia b6 rest2 done: 42/48 verified (passes c407 known, c532 null); 6 left -> gaia_candidates_batch6_rest3.csv.
- Gaia batch 8 (partial 30/40): g8_1 (114.151,65.581) = NGC 2403 -> known.
- c490 (31.157,-73.366; SMC wing / Magellanic Bridge): REAL stellar overdensity. DECam DR11 PSF g<22 266 vs 160 (z=+8.3), blue +4.3, all +7.6, peaked profile 12.5 -> 7.3 /arcmin2. Gaia DR4: excess is almost entirely very blue (BP-RP<0.2: 59 vs 11.7) = young OB/MS stars; pm (1.4,-1.1) Magellanic. SIMBAD within 4': only field stars, RSG candidates, EBs; Bica+2020 nearest OGLB 21 at 7.9'. => candidate young star association/cluster in the Magellanic Bridge, apparently uncatalogued — NOT a dwarf galaxy (young, at SMC distance).

## FINAL — Gaia DR4 proper-motion CWoLa search (2026-12-17)
- Sky: all 8,076 nside-32 tiles at |b|>20 (outside LMC/SMC cores) scanned; features G, BP−RP, pmRA, pmDec; windows 4–30'.
- Vetting: batch 6 (379) verified 373; batch 7 verified 195/205; batch 8 35/40; batch 9 2/6. Never verified: 4 (g7_142, c52, c415 inside the LMC body; c282 inside the SMC body) — vetting jobs time out in those crowded fields; they are Magellanic Cloud substructure, outside the dwarf search region.
- Every PASS identified: Magellanic Clouds/Bridge (incl. c248 = BS246, c407 = ICA65sw, c490 = young Bridge association with no catalogue entry within 4' in SIMBAD or 7.9' in Bica+2020 — real (DECam PSF z=+8.3), young, NOT a dwarf), NGC 253, M94, NGC 2403, Ophiuchus/Aquila dust holes, g7_81 (Gaia-only count excess; DECam flat).
- Result: 0 new dwarf galaxies or old star clusters in Gaia DR4. One possible new young stellar association in the Magellanic Bridge (c490, 31.157, −73.366) worth a literature check.

### Euclid DR1 CWoLa search (in progress, 2026-12-19)
- Adapter surveys/euclid_dr1.py: stars from the VIS mumax−mag locus to VIS 25.3 (catalogue point_like_prob fails below VIS~23); features VIS, VIS−Y, Y−J. Recovers Ret II (z=11.6), Eridanus I (29), Holmberg I, UGC 6456, IKN, NGC 4236, DDO 82, KK77, DDO 165, F8D1-GC1.
- 556/1037 tiles: 148 merged z>5 (cov 0.75–1.3); 130 not in LVDB. Euclid-native vet (euclid/vet_euclid.py): 9 with stellar excess, no galaxy excess, peaked. All 9 are shallow-exposure mosaic patches: median VIS error at 23–24.5 mag is 1.2–2.1× higher in the window than the ring (real objects Ret II/Eri I/KK77: 0.92–1.09), excess only at faint mags, VIS image of (47.297,−35.319) shows a coverage-gap edge with noise speckles. 0 new. New gate: err_ratio < 1.15 (euclid/depthcheck.py).
- Euclid 874/1037 tiles: newly recovered Horologium I (z=17.7), NGC 1851, Pictor I, Phoenix GC-3, Eridanus III, Reticulum III, Horologium II, Reticulum (LMC GC), ESO 245-005. 107 new unknowns vetted: 5 pass star/galaxy/peak gates, all fail depth gate (err_ratio 1.21–3.37) → shallow-exposure artifacts. 0 new. Scan relaunched for remaining 163 tiles.

## FINAL — Euclid DR1 CWoLa search (2026-12-19)
- 1034/1037 nside-32 tiles over Euclid DR1 wide (~2,750 deg²; 3 tiles still running at close), stars from the VIS mumax−mag locus to VIS 25.3, features VIS, VIS−Y, Y−J.
- Known objects recovered without a template: Ret II, Ret III, Hor I, Hor II, Pictor I, Eri III, Eridanus I, AM 1, NGC 1851, Phoenix GC-3, LMC GC Reticulum, ESO 245-005, Holmberg I, UGC 6456, IKN, NGC 4236, DDO 82, KK77, DDO 165, F8D1-GC1.
- Unknowns: 130 + 107 + 68 = 305 vetted with Euclid-native checks (point-source vs galaxy excess, profile, PGC galaxies); 15 passed star/galaxy/peak gates; all 15 failed the depth gate (window/ring median VIS error 1.2–3.4 vs 0.92–1.09 for real objects) = shallow-exposure mosaic patches. 0 new dwarfs or old star clusters.

### Known-dwarf recovery benchmark (2026-12-20/21)
- bench/recover.py: blind-equivalent (search grid of the dwarf's tile, centres within max(r_h, 1.5 step)), every survey (DR11 south/north via sweeps, Rubin, Euclid, Gaia DR4).
- Fixes: (1) use DR11 wherever it covers (many dwarfs had only been tried in Gaia); (2) depth margin 0 (keep stars to 10σ); (3) DR11 no longer drops SGA-masked stars (bit 4096) — Hydra II 3.2→9.2, Centaurus I window had 661/780 stars SGA-flagged; (4) blue-star density channel (−0.3<g−r<0.9) for tiny dwarfs; (5) 15' windows.
- Null control (bench_null.yml, blank fields 2° away): 37% of blank fields exceed z=5 somewhere, almost all via 30' windows (null max 24) and 12' windows (null max 7.3). Calibrated thresholds: 30' dropped; 12' 7.26; 15' 6.03; 3' 5.21; others 5.
- Calibrated tally before v5: 38/45. Misses: Tucana V, Boötes IV, Draco III, Pisces II, Boötes III, Centaurus I, Phoenix III (several DR11 rows incomplete because NERSC downloads timed out). v5 rerun launched with retries.
- 04:10 UTC Dec 21: v5 partial (66 rows) → 39/45. Tucana V now 9.07 (z6, DR11) after SGA fix, but 98 of the window PSF objects sit inside an SGA ellipse centred on it (81 blue); non-SGA stars alone give a ~17% excess. Counted under the uniform rule, flagged TENTATIVE pending CMD check. Pisces II's Rubin signal exists only at 30' (12.6), which blank fields also reach → still a miss.
- 05:20 UTC: Tucana V CMD check — window stars in the old-MSTO box (g 22.3–23.5, g−r 0.15–0.45) 41 vs 11.5 expected (3.6×), off-isochrone only 1.3× → genuine old population; recovery KEPT (no longer tentative). Pooled 30' nulls are dominated by DR11 (max 23.8); Rubin had only 5 null fields (max 5.7) — too few. Launched bench_null mode=multi (16 blank offsets per dwarf at 1.2°/2°) for Rubin to calibrate a Rubin-specific 30' threshold (Pisces II Rubin z30 = 12.55).
- 06:00 UTC: Rubin multi-offset nulls (64 blank fields): 30' z reaches 23.8 (99th pct 20.3), 4.7% exceed Pisces II's 12.55 → 30' unusable in Rubin too; Pisces II stays a miss. Rubin 15' null max 7.81 → Rubin z15 threshold must rise too. Tally 39/45.
- 06:15 UTC: added zh (split-half Hess-diagram test, ≥6' windows; CMD cells chosen on half the window stars, tested on the other half). Launched bench v6 (all surveys) + multi-offset nulls (dr11_cone, rubin_dp2). Cancelled slow v5 (rows kept).
- 06:45 UTC: zh (split-half Hess) FAILED calibration — blank DR11 fields reach zh12 17, zh15 20, zh30 37; Rubin zh15 20. Ring-based expectations are not good enough at large scales (depth/galaxy-clustering structure). Channel abandoned; runs cancelled.
- VERDICT: null-calibrated ceiling of this pipeline on the 45 known dwarfs = 39/45. Misses (Boötes IV, Draco III, Boötes III, Pisces II, Centaurus I, Phoenix III) are all faint, distant or very extended; every large-window statistic tried (CWoLa 30', Rubin-specific 30', split-half Hess) is matched by blank sky. 43/45 not reachable honestly with current data.

### DR11 v2 blind re-search (improved pipeline), Dec 21
- Phase A batch 1: 403 south tiles → 168 above null-calibrated limits → 150 after Abell/PGC filter → vetgen: 110 vetted (40 NERSC timeouts, re-queued). Pass G1–G5: v1 = NGC 7793 (galaxy), v3 = NGC 4147 (GC), v36 (29.594, −56.773). v36 CMD: excess only at g>23.5 and blue, not centrally concentrated (inner 2' density below 2–4') → faint unresolved background galaxies, NOT a dwarf. Batch 1 new dwarfs: 0.
- Batch 1 retry (40; 13 timed out again): v2 = NGC 4147 region; v166 (47.510, +8.736) PASS G1–G6-free. CMD: excess at BRIGHT mags (g 17–22: 40 vs 15 expected within 3'), centrally concentrated (inner 1' density 3.6× background); but DR11 here is shallow (no stars g>23), objects mixed: a few blue g≈21–22 (g−r 0.2–0.4, possible MSTO at ~30 kpc) plus red M-dwarf-like; no Gaia co-motion (pm z 0.4); no PGC/Abell/WHL/redMaPPer/MCXC within 10'. Status: WEAK LEAD needing deeper imaging; not a claim.
- Cycle 2 launched (6572 tiles left incl. 96 error tiles). Batch 2: 871 tiles total → 344 cands → 303 after filters → 158 new (cands_A2.csv) → vetgen v2A2.
- Batch 2 (158): 109 vetted, 49 timeouts (re-queued in cands_retry.csv). Passers: w29 (Ret II), w2 (NGC 7793), w56 (NGC 45) known; w84 (97.38, −71.61) PASS but sits in the LMC outskirts (66 stars/arcmin²), excess only 10–30% with flat profile → LMC structure, rejected.
- v166 in Pan-STARRS: inner 1' 3.2 vs 1.5 objects/arcmin² background, but only ~10 objects, no MSTO-like blue sequence → most likely a compact galaxy group; downgraded to inconclusive.
- Cycle 3 gathered: 2249 south tiles done, 5194 left (scan relaunched, max-parallel 12). Batch 3 vet partial (396/650; 110 timeouts): 7 PASS, w3 = NGC 1261 (GC); the other 6 all lie in one patch RA 244–251°, Dec −8 to −14° (towards the bulge, b≈+23°). Checked strongest (x35, 251.416 −12.825): ~20% excess at all magnitudes, flat radial profile, window stars systematically bluer (g−r 0.24 vs 0.30) → a hole in the dust (extinction residual), not a dwarf. All 6 rejected as dust. Batch 3 new dwarfs: 0.
- Batch 3 vet (608/650 read; 132 timeouts → cands_retry2.csv with unprocessed, 174): 8 PASS = NGC 1261 + 7 all in the RA 244–251, Dec −8…−15 dust-hole patch (x324 added). 0 new. A colour-shift dust gate was considered but rejected (real dwarfs' blue MSTO stars would also shift colour); dust holes are rejected by hand via flat profile + uniform all-magnitude excess.
- Cycle 4: 2976 tiles done, 4467 left (relaunched). Candidate flood: 1751 new from ~730 tiles, 1637 of them CWoLa 6'/12' — the blank-field calibration (41 fields near dwarfs) under-estimated the all-sky tail at those scales; density channels (114) behave as calibrated. Vetting prioritised: all density-channel candidates + top 120 CWoLa by z/threshold + 174 retries (cands_A4p.csv). Lower-ranked 6'/12' candidates deferred.
- Batch 4 vet (236 read): 23 PASS. 17 in LMC/SMC outskirts (Magellanic clusters/structure; exclusion radii were too small) → rejected; x162 dust patch; y89 = globular-cluster system of NGC 4278 (3' away); y1722 = WHL/redMaPPer galaxy cluster z=0.35 (2.3'); y1546 (258.22, +14.73) mixed red faint excess → likely uncatalogued galaxy cluster.
- **STRONG LEAD y1068 (RA 356.650, Dec +27.960)**: blind detection (1.5' scale). 19 stars in a blue MSTO-like CMD box (g 21.3–23.6, g−r 0–0.6) within 1.5' vs 3.1 expected; central density ~10× background, falls to background by 1.5'; Pan-STARRS shows the g≈21.7 members are point-like (PSF≈Kron). Not in LVDB (nearest And VI at 3.6°), no PGC/WHL/redMaPPer/MCXC/Harris match, no literature hit. If old MSTO at g≈22: distance ~40–50 kpc, r_h < 1' (~<10 pc) → most consistent with a new faint halo STAR CLUSTER (Kim/DELVE-type), not a dwarf galaxy. Caveat: CMD box chosen after inspection; needs deeper imaging/independent data. Figure dr11v2/leads/y1068.png.
- y1068 follow-up: empirical null — 2989 random 1.5' windows over a 3.2°×3.2° region around it: mean 2.4 CMD-box stars, max 11; y1068 has 19 (none of 2989 reach it, p < 3e-4 per window). Plummer fit: r_h = 0.58', ~19 members in the box, centre RA 356.6386 Dec +27.9577. Brightest blue members g≈21.6 (likely subgiants/MSTO) → distance ~40–50 kpc → r_h ≈ 7–8 pc, very low luminosity → consistent with an ultra-faint halo star cluster. Literature search (2025–2026 discoveries incl. DELVE 8/Gemini I, Rubin Aquarius IV / Rubin-GC1) — none at this position. v2cands now excludes 12° around LMC, 6° around SMC.
- y1068 luminosity: CMD-box members alone (19 stars, g≈21.6–23.5) sum to g≈19.2; total flux in 1.2' after ring subtraction is dominated by a few brighter field stars (gives V≈16.7, an upper bound). With an old-population LF correction for unseen faint stars (~1–1.5 mag) and D≈40–50 kpc: M_V ≈ 0 (plausible range −1.5 to +1) — typical of the faintest halo star clusters (Kim 1, Koposov 1/2, Muñoz 1). Gaia DR3: one G=20.3 source at the centre with small PM (−1.2, +1.3 mas/yr) and parallax ≈0, consistent with a distant halo star; too few Gaia members for a PM test.
- y1068 CLASSIFICATION TESTS (Dec 22):
  * Real vs chance: blind density z=6.83 (per-window Poisson p≈4e-12) × ~6e6 independent 1.5' windows searched → global false-alarm ≈2e-5 (~4σ).
  * Stars vs background galaxies: (a) extended (non-PSF) galaxies within 1.2': 14 vs 19.6 expected — NO galaxy excess (a galaxy group would show one), while point sources in the blue box are 18 vs 1.9. (b) g−r vs r−z: 10 members with z-band lie on the stellar locus (median offset −0.02) vs field galaxies in the same colour/mag box offset +0.47; summed log-likelihood ratio star/galaxy = 11.6 (odds ~1e5:1). → stellar at >4σ.
  * Cluster vs dwarf galaxy: r_h=0.58' → 6.7–8.4 pc at 40–50 kpc (≤13 pc even at 80 kpc). LVDB: 26 known MW systems with r_h 4–13 pc and M_V>−3 — all globular/star clusters or ambiguous, 0 confirmed galaxies; smallest confirmed dwarf galaxy (Draco II) r_h=16.5 pc. 0/26 → galaxy fraction <20% at 99.7%. Verdict: almost certainly a faint halo STAR CLUSTER; formal galaxy/cluster test needs spectroscopy (velocity/metallicity dispersion).
- y1068 final searches: SIMBAD (both mirrors) and NED down. VizieR all-catalog cone (2'): only generic surveys (Gaia, PS1, SDSS, WISE, GALEX, Pristine, LAMOST, DESI DR1, REGALADE) — no cluster, satellite, galaxy-group or nebula catalog. DESI DR1 spectra nearest at 1.0–1.6' are non-members (galaxies z=0.18, 1.0, 1.27; one star). PS1-PSC: inner members have point-source scores 0.6–0.97. Legacy DR10 image (dr11v2/leads/y1068_ls.jpg): a loose group of faint blue point sources, no fuzzy galaxies → sparse star cluster appearance.

### DR11 v2 south: vetting audit (2026-12-23 ~00:45 UTC)
- Tiles: 4404 on main + 212 more on live run 51177529052 branches; 2827 of 7443 left (includes tiles the live run is still working on).
- Audit of cands_*.csv against returned verdicts: 2827 unique candidates, 1706 had none. 82 were batch 5 (still running). 1545 are batch-4 6'/12' CWoLa candidates deferred on purpose (threshold under-calibrated at those scales); STILL UNVETTED. 79 others had fallen through (timeouts) -> cands_gap1.csv, tag v2gap1 (running).
- Batch 5 passes so far: z11, z12 (all colours + galaxies up, ~3% of random windows as high), z13 (8.165,-19.638; blue faint stars 22 vs 10.5, colours between stars and galaxies, within chance for ~6e6 windows), z15 (5.580,-64.948; 1.4x, SMC outskirts). No new lead.
- Gap1 passes so far: g63 (26.999,-69.989, z=8.3) = BS196 (0.9'); g64 (33.242,-74.065, z=7.1) = BS236 (0.8'), both Bica+2020 SMC/Bridge -> known recoveries. g70, g71 not yet examined.
- Pipeline: added vet/bica2020.psv to surveys/v2filter.py; rebuilt missing vet/pgc_big.psv (HyperLEDA VII/237, logD25>1.1) so the filter runs from a fresh clone.

### DR11 v2 south: batch 5 + gap1 verdicts (2026-12-23 ~02:15 UTC)
- v2A5: 115/167 read; v2gap1: 53/79 read. 78 NERSC timeouts -> cands_retry3.csv (tag v2retry3, running).
- Passes: g55 = ESO 51-9 (0.7'); g63 = BS196; g64 = BS236; g58 inside BS222. z11/z12/z13/z15 as above -> no lead. g70 (all colours, 4.7% of random windows as high; LMC outskirts) and g71 (b=+20 bulge side, window E(B-V) below ring) rejected.
- g54 (22.346,-71.657; z=16.9): real blue excess (PSF 1636 vs 858 in 3'), extends past 6', nearest Bica+2020 entry 19' away. Interpreted as SMC-wing structure, possibly an uncatalogued young association; NOT a satellite. SIMBAD not checked (CDS unavailable).
- Scan: partial results of run 51177529052 collected; 4935/7443 tiles, 2508 left.
- Batch 6 from new tiles: 1303 new positions (1253 at 6'/12'); vetting 170 (all small-scale + top 120 large) as v2A6 (cands_A6p.csv). Rest of cands_A6.csv unvetted.

### DR11 v2 south: retry3 + batch 6 (partial) (2026-12-23 ~04:25 UTC)
- Scan: 5174/7443 tiles, 2269 left (run 51177529052 still going; last 6 shards end ~09:15 UTC).
- retry3: 56/78 read (22 still NERSC timeouts, to retry). A6p: 54/170 read so far.
- g52 (15.480,-70.123; z=14.9): PSF and galaxies both ~2x over ring, extended past 6'; SMC structure (like g54), not a satellite.
- z9 (Orion dust, E(B-V)=0.46), g66 (all colours, 3.7% of random windows as high), n1584 (Oph dust E(B-V)=1.1, 20%) rejected.
- n1181 (241.730,-20.476; z=5.3, E(B-V)=0.33): 2.2x in sweeps, visible in cutout, but Gaia DR3 G<20.5 only 57 vs 44 and no proper-motion clump (75% of random windows as clumped). Unconfirmed, likely extinction structure.
- Batch 7: 283 new positions; vetting 128 (cands_A7p.csv, tag v2A7).

### DR11 v2 south: batch 6+7 verdicts (2026-12-23 ~06:55 UTC)
- A6p: 113/170 read; A7p: 89/128 read. 118 unread (incl. 22 from retry3) -> cands_retry4.csv (tag v2retry4, queued).
- New passes n1377, n1383, n1250, n698 (Sco/Oph, b=20-30): excess in red and blue alike (1.35-1.8x), n698 galaxies 2x. No satellite; likely extinction/depth structure.
- Scan: 5301/7443, 2142 left. Run 51177529052: 11 shards hit time limit, 1 lost its runner, 6 still running.
- Batch 8: 111 new positions, all being vetted (tag v2A8).

### DR11 v2 south: batches 8/9, scan relaunch, n342 (2026-12-23 ~10:15 UTC)
- retry4: 98/118 read; A8p: 86/111 read. Batch 9 (A9, 41 new) -> tag v2A9; unread from before -> cands_retry5.csv (45, tag v2retry5). Both queued.
- Scan relaunched: run 51297697889, 2023 tiles left (5420/7443 done); 12 shards running, 6 queued.
- Triage rejects: n495 (1.3x all colours, 1.4% random), n432 (1.5x all colours, galaxies 1.25x), A7_n583 / A6_n764 / A6_n577 (Sco/Oph, E(B-V) lower in window than ring), A5_z7 (stars 2.2x AND galaxies 2x).
- n342 (221.542, -5.385): real overdensity, NOT claimed as a satellite. Blue g 22.3-24.3: 201 vs 107 (r<4'), 71 vs 27 (r<2'); DR10 sweep gives the same (202 vs 106; top 0.05% of the 5x5 deg brick region; mostly the same exposures, so not independent data). Centre not sharply peaked.
  Lies 0.7 deg from the Sgr orbital plane; 2 PS1 RR Lyrae ~4.6' away at DM 17.7-18.4; Gaia PM (-0.9,-0.9). Hunt & Reffert 2023 HSC_2933 (1622 members, half-radius 77', centre 53' away, PM (-1.07,-0.54), Sgr offset 0.0 deg) covers it.
  Reading: most likely a clump in the Sagittarius stream (HSC_2933 looks like stream debris; my inference, its catalogue type was not retrieved). A bound object inside the stream is not excluded; would need deeper imaging or spectra.

### DR11 v2 south: retry5, batch 9, batch 10 (2026-12-23 ~14:05 UTC)
- retry5 38/45 read; batch 9 29/41 read; 19 unread -> cands_retry6.csv (tag v2retry6, queued).
- Two passes, neither a candidate: A9_n221 (286.013, -50.556; 1.15x, 4% of random windows); A9_n473 (289.133, -45.327; 1.6x, 0.6% of random, galaxies below ring, no Gaia PM clump) = unconfirmed, low priority. SIMBAD was unavailable.
- Batch 10: 130 new positions, 121 queued (tag v2A10). Large-scale ones beyond the top 120 not vetted.
- Scan: 5815/7443 done, 1628 left (run 51297697889).

### DR11 v2 south: batch 10/11 (2026-12-23 ~17:00 UTC)
- Batch 10: 93/121 read; retry6 14/19. No passes. 33 unread -> cands_retry7.csv (tag v2retry7, queued).
- Batch 11: 304 new filtered positions, 132 queued (12 small-scale + top 120 large; tag v2A11); 172 large-scale not vetted.
- Scan: 6015/7443, 1428 left. Run 51297697889: 12 shards hit the time limit, 6 still running; relaunch when they end.

### DR11 v2 south: batch 11/12 (2026-12-23 evening)
- Batch 11: 97/132 read; retry7 26/33. 42 unread -> cands_retry8.csv (tag v2retry8, queued).
- Passes, all rejected or weak: A11_n309 (296.344, -35.385; inside the Sgr dwarf body near Terzan 8, E(B-V) lower in window), A11_n692 (158.640, -34.635; 1.67x but 7.6% of random windows), A11_n145 (198.638, -40.128; 6', 1.17x, weak).
- Run 51297697889 ended (cancelled/time limit). 6156/7443 done; relaunched on 1287 tiles.
- Batch 12: 187 new filtered positions (67 small-scale + 120 large), all queued (tag v2A12).

### DR11 v2 south: batch 12/13 (2026-12-24)
- Batch 12: 137/187 read; retry8 31/42. 61 unread -> cands_retry9.csv (tag v2retry9, queued).
- 14 passes, all RA 290-302, Dec -22 to -35 (Sgr dwarf body, b -20 to -29). All triaged: stars 1.15-2.0x ring. Highest blue excesses: n428 (297.213, -28.598; 2.3x, 0.7% of random windows), n409 (297.725, -30.722; 2.15x, 0.5%), n359 (301.881, -29.900; 2.15x, 3%). None claimed: random windows in the same fields match them often enough given the number of windows; only n554 (12', 1.15x) had no random match. Sgr is a known contaminant (see bench/null_pilot_step2.md). Parked, not rejected individually.
- Batch 13: 481 filtered positions, 135 queued (15 small-scale + top 120 large; tag v2A13); 346 large-scale not queued here.
- Scan: 6892/7443 done, 551 left (run 51439988153).

### DR11 v2 south: batch 13/14 (2026-12-24 ~09:30 UTC)
- Batch 13: 90/135 read; retry9 42/61. 64 unread -> cands_retry10.csv (tag v2retry10, queued).
- Passes: retry9_A12_n198 (288.813, -37.469; 12', Sgr body, galaxies below ring), n352 (288.802, -36.619; 19% of random windows), n623 (296.249, -22.951; 5.5% of random) = not candidates.
- A13_n823 (165.451, -23.768; 3'): PSF 1.76x, blue 2.15x, 0.03% of random windows, galaxies 1.25x; no common Gaia PM, PGC 797446 lies in the field. Unconfirmed; background galaxies not excluded.
- Run 51439988153 ended (cancelled/time limit): 6980/7443, 463 left; relaunched as run 51553136414.
- Batch 14: 191 new filtered positions, 124 queued (4 small-scale + top 120 large; tag v2A14).

### DR11 v2 south: batch 14/15, A14_n688 = Piscis Austrinus I candidate (2026-12-24 ~14:30 UTC)
- A14_n688 (window 329.516, -32.697; blue-faint centroid 329.513, -32.717). Blue g>22 stars 109 vs 43 (r<3'); red 47 vs 47; galaxies 164 vs 154; E(B-V) 0.029 vs 0.031; 2 of 20000 random windows in the brick as dense. CMD: turnoff-like excess g~23-24, g-r 0.1-0.5.
- ALREADY REPORTED: arXiv 2612.17300 (R. Wechsler) lists LSDR11 J2157-3242 / "Piscis Austrinus I" candidate (81 kpc, M_V -3.1, r_h 54 pc; 11/18 Gaia DR4 co-moving, 3 BHB candidates). Match by name-precision coordinates (within ~1'). NOT our discovery; an independent recovery. y1068 is not among the paper's eight named candidates (152 others unnamed).
- Batch 14: 83/124 read; retry10 52/64. 53 unread -> cands_retry11.csv (queued).
- Other passes, not candidates: retry10_A13_n911 (209.051, -19.021; galaxies 1.8x) and A14_n565 (307.587, -34.129; galaxies 2x) = likely background galaxy clusters; retry10 n381 (293.853, -30.250) = Sgr body, parked.
- Batch 15: 160 filtered positions, 122 queued (tag v2A15). Scan: 7266/7443, 177 left (run 51553136414).

### DR11 v2 south: batch 15/16 (2026-12-24 ~18:20 UTC)
- Batch 15: 98/122 read; retry11 50/53. No passes. 27 unread -> cands_retry12.csv (queued).
- Run 51553136414 ended (cancelled/time limit): 7292/7443, 151 left; relaunched.
- Batch 16: 56 filtered positions, 56 queued (tag v2A16).

### CORRECTION: attributions (2026-12-24)
- y1068 (356.6386, +27.9577) = SCOUT 3 (Cerny et al., Zenodo 25443689, 2026-12-21; 356.636, +27.960). NOT a new lead.
- n342 (221.533, -5.379) matches Virgo IV (Wechsler et al., arXiv 2612.15439, 2026-12-10; 56 kpc, spectroscopic members). The earlier "Sagittarius stream clump" reading above is wrong. Match by position and size, not member stars.
- n688 (329.513, -32.717) matches the Piscis Austrinus I candidate (arXiv 2612.17300).
- No unreported strong lead from this search at present. Check SCOUT list, arXiv 2612.15439 and 2612.17300 before calling anything new.

## DR11 v2 check, 2026-12-24 ~22:15 UTC
- Scan: 7,441/7,443 south tiles done; tiles 10164, 10400 relaunched.
- v2retry13: 15 of 22 read, no passes; 7 re-queued (v2retry14).
- Batch 17: 185 new candidates, 129 sent to vetting (v2A17).
- Cross-match to newly reported objects (within 3'): in candidates = Virgo IV, SCOUT 3, Aquarius E, PsA I; scanned but not candidates = Indus C (z 4.7), SCOUT 1 (4.7), Legacy 1 (2.9), SCOUT 4 (1.8), SCOUT 2 (1.7), SCOUT 5 (1.6).

## Re-review of rejected candidates (2026-12-24)
- vg_v2* files: 1,512 distinct rejected positions. Failing exactly one test: G2 57, G4 28, G3 10, G1 4, known-object 12, cluster 1.
- Aquarius E (A5_z3) was rejected by G4 (bright-star excess, z_bright 1.03) ONLY. G4 penalises faint, distant systems.
- 23 near-misses outside Magellanic/Sgr/dust regions (dr11v2/rereview_nearmiss.csv); 14 screened with screen/screen.py, unchanged (rereview_screen.jsonl). Only Aquarius E is strongly concentrated (4.0); others show large galaxy excess or a deeper window. No new lead. vet_generic.py not changed.

## DR11 v2 south scan COMPLETE, 2026-12-24 ~23:50 UTC
- 7,443/7,443 tiles scanned. The last 2 tiles (10164, 10400) gave no candidates above thresholds.
- v2retry14: 5 of 7 read, no passes; the other 2 re-queued (tag v2A18).
- Pending: v2A17 (129 candidates) and v2A18 vetting. 6'/12' candidates outside the top 120 per batch remain unvetted.

## Final batch and G4-only re-review, 2026-12-25
- v2A17: 107 of 129 read, 1 pass; v2A18: 1 of 2, 0 pass. 23 unread re-queued (v2retry16).
- A17_n648 (289.781,-42.307; b=-23): ~1.3x in all colours and magnitudes, mild concentration (1.8), galaxy z_ext 0.95, no random window matched in triage. No LVDB object within 6 deg. Weak, unresolved; not claimed.
- All 29 G4-only rejects now screened (rereview_screen.jsonl + rereview_screen_g4.jsonl). Concentration >=3 besides Aquarius E: g68 (9.838,-67.485; SMC outskirts; 2.6% of random windows as rich) and n674 (293.272,-30.050; Sgr body; all colours and galaxies up; 3.7%). Neither claimed.

## Last retries, 2026-12-25 ~02:55 UTC
- v2retry16: 17 of 23 read, no passes. v2retry17: 4 of 6 read, no passes.
- Left UNREAD, not re-queued (dr11v2/cands_unread_final.csv): A17_n714 (298.8438,-14.7442; 1.5'), A17_n85 (49.7229,-9.0941; 6'). Neither is judged.
- DR11 v2 south: scan complete (7443/7443). No confirmed new satellite. Scheduled checks stopped.

## DR11 v2 NORTH started, 2026-12-25 ~03:00 UTC
- 2129 tiles (surveys/dr11v2_north_tiles.json), Dec 32.8..88.5, output dr11v2/out_north. Imaging is BASS/MzLS (DR11 added no new northern data), not DECam.
- Caveat: thresholds in v2cands.py were calibrated on the south; treat north pass rates with care. Vet with adapter dr11n_cone.

## DR11 v2 north, 2026-12-25 ~08:50 UTC
- 444/2129 tiles collected (run 51715566256 still running).
- v2N1: 5 of 8 read, no passes; 3 re-queued with batch N2.
- N2: 8 new candidates (all 6'/12'), sent to vetting (v2N2).

## DR11 v2 north, 2026-12-25 ~11:55 UTC
- 860/2129 tiles collected; 12 of 18 jobs of run 51715566256 hit the time limit, 4 still running. Relaunch once none are active.
- v2N2: 10 of 11 read, no passes (north so far: 0 passes).
- N3: 11 new candidates (2 small-window) + 1 retry, sent to vetting.

## DR11 v2 north, 2026-12-25 ~14:55 UTC
- 1005/2129 tiles; run 51715566256 ended (time limit). Relaunched on 1124 remaining (dr11v2_north_todo.json).
- v2N3: 12 of 12 read, no passes (north so far: 0 passes).
- N4: 4 new candidates (2 small-window), sent to vetting.

## DR11 v2 north, 2026-12-25 ~19:00 UTC
- 1959/2129 tiles (run 51802983186, 6 jobs still running).
- v2N4: 2 of 4 read, no passes; 2 re-queued with N5.
- N5: 20 new candidates (1 small-window), sent to vetting.

## DR11 v2 north: first pass, N5_v81 (217.8703,+39.8322; 3'; l=70.8 b=65.7)
- v2N5: 21 of 22 read, 1 pass (first in the north).
- triage (north): PSF 114 vs 66, blue 43 vs 20.5, galaxies 159 vs 169, E(B-V) 0.011, no random window as rich. screen.py: conc 2.36, z_ext 0.49, dcol -0.43.
- No LVDB object within 4.8 deg; not among UNIONS 2611.34775 four. SIMBAD unavailable; unnamed 2612.17300 candidates not checkable. DR9 cutout: no visible clump (spiral galaxy ~1.6' away).
- Status: unconfirmed; follow up (independent imaging, e.g. UNIONS/PS1) before any claim.
- N5_v81 PS1 DR2 check (VizieR II/349, r-rKron<0.05; 3' vs 5-20' ring): all g<22.5 37 vs 26.1 (2.6% random circles as rich); blue (g-r -0.2..0.6) 26 vs 12.0, g<21.5 18 vs 7.8 (0 of 2000). Excess is not a BASS-only artifact; same stars, so not an independent test against chance.
- North 2026-12-25 21:00 UTC: 2003/2129 tiles (run 51802983186 hit time limit); no new candidates from the 44 new tiles. v2N6 = 1 retry only. Relaunched scan on 126 tiles.
- North 2026-12-26 00:05 UTC: 2101/2129 tiles; v2N6 (1 retry, N5_v24) timed out, unread. v2N7 sent: 17 new + retry; most are in tile 2457 around M13 (250.42,+36.46), expected to be the globular cluster. Scan relaunched on 28 tiles.

## Candidate tally 2026-12-26 ~00:20 UTC
- South: 6259 candidates; 2737 read (92 passed automatic check, 2645 failed); 29 unread (correction: not 2) -> cands_leftover.csv, tag v2left; 3493 never vetted (6'/12') -> cands_rest1-3.csv, tags v2rest1-3.
- North so far: 68; 57 read, 1 pass (N5_v81), 1 unread, 10 in v2N7.

## N5_v81 deep/kinematic check (2026-12-26): DOWNGRADED, very unlikely a satellite
- CFHT MegaPipe.334.260 r cutout (CADC): blue stars g<23 in 3' are point sources (21/22); not galaxy contamination.
- But the bright blue stars (same colour g-r~0.3-0.5) span g=18-23, not a single-distance old population.
- DESI DR1 (VizieR V/161): 4 of them have RV -45, -34, -70, -176 km/s. Gaia DR3 proper motions of the brighter ones scatter by several mas/yr. Unrelated field stars.
- Verdict: chance superposition most likely. A very faint system below g~22 cannot be excluded, but there is no positive evidence for one.
- North 2026-12-26 02:00 UTC: 2121/2129 tiles (8 relaunched). v2N7: 14 of 18 read, 0 pass (4 unread are M13 field, not retried). v2N8: 1 new candidate sent.
- South leftovers v2left: 23 of 29 read, 0 pass; 6 unread after repeated timeouts (y18,y70,y102,y121,y131,y134), not retried again.

## Full candidate ledger, 2026-12-26 (surveys/ledger.py -> dr11v2/ledger.csv.gz)
- All scan windows are saved (south 34.4M, north 7.7M); ledger lists each above-threshold window with the filter that removed it.
- Galaxy-cluster cuts (Abell 15', WHL/redMaPPer 4') and 9 never-listed south candidates now queued for vetting (tags v2cut, v2cutN).
- vet_generic: G4 (bright-star excess) is now a warning (faint_only), not a veto. Older runs: recompute PASS from G1,G2,G3,G5.
- Not vetted: |b|<=20, Magellanic zones, incomplete coverage, near known objects. Below-threshold windows stay in raw files. CWoLa was not run at 1.5'/3' (blue-density channel only).

## Rule audit on real satellites, 2026-12-26 (surveys/audit_known.py)
- Scan cutoff keeps 33/41 known (tuning) vs 4/11 newly published (held out; also fainter) -> evidence of over-tuning.
- Old G4 bright cut fails 6/10 held-out vs 3/27 tuning (partial run). Now a warning only.
- Cutoff lowered to 0.8x for vetting: 4769 extra candidates (dr11v2/cands_band_*.csv, tags v2band1-4, v2bandN1). Recovers Indus C and SCOUT 1 as candidates. NB: the held-out set has now informed the rules; it is no longer a blind test.
- Cuts that removed known dwarfs: plane |b|<=20 (Carina II, III), Abell 15' (Horologium I), large-galaxy (classical dwarfs, harmless). 
- 2026-12-26 ~05:00 UTC interim: 4383 positions read, 254 pass G1235 (74 faint-only). screen.py on 28 newest shortlisted (25 done): none with conc>=3; no lead. North 2125/2129.

2026-12-26 07:00 UTC check. Runs unfinished. READ so far: 1,131/3,493 (rest), 969/4,769 (band), 176/561 (cut). new.py: 5,060 unique positions read, 310 pass (91 faint-only; includes known objects). North scan 2,125/2,129 (4 tiles failed twice, stopping); no new north candidates; v2N8 no pass.
Screened 14 newest shortlisted south + 5 north band passes: none has conc>=3. Closest: bn9 (180.13,+80.55; 3'; conc 2.94, z_all 6.78, z_bright 5.45) - keep, not yet catalog-checked; b762 (319.80,-32.15; conc 2.60). DR9/DR10 cutouts of both show no obvious clump.

2026-12-26 09:00 UTC check. Runs still unfinished. Read: rest 1,984/3,493, band 1,343/4,769, cut+never-listed 392/561. No job failures. PASS (G1&G2&G3&G5) 382 unique, 118 faint-only (incl. known objects). Shortlist 131, 29 new, all screened: only b1850 (325.160,-49.802; 12') has conc>=3 (3.77) but z_ext 33 and DR10 cutout shows a large galaxy with many galaxies -> galaxy contamination, rejected. No other new one conc>=3; none taken to published-list check. b404 lies on the Sgr plane. 15:00 check already scheduled.

2026-12-26 15:00 UTC check. v2rest1-3, v2cut, v2band1, v2bandN1 finished; v2band2 26/30, band3 29/30, band4 20/30. Finished runs had download timeouts: 1,149 south + 4 north rest/cut candidates never got a result -> requeued as tags v2timeout, v2timeoutN (dr11v2/cands_timeout_*.csv). Band read 3,249/4,769 (timeouts there not yet separated). PASS 574 unique (179 faint-only, incl. known). Shortlist 210, 79 new, all screened. conc>=3: b2476 (z_ext 37, galaxies, reject), b702 (z_bright -0.06), b305, b597 (galaxy groups in DR10 image), b592 (234.88,+10.06; 1.5'; z_all 6.2, conc 3.88, z_ext 0.34). b592 PS1 g<22.3 point sources: blue 9 vs 4.6 in 1.5' (6 vs 2.0 in 1') - weak support, NOT a lead. DESI: 12 stars in 3.6', no informative group. None of b592/b597/b305 in SCOUT table or coordinate grep of 2612.15439/17300. SIMBAD/VizieR unreachable.

2026-12-26 b592 closer look (DR11 stars from all 4 neighbouring sweep files). BUG: screen/screen.py reads only one 5x5 deg sweep per candidate; b592 is 3.6' from the Dec=10 edge, so the background ring was cut: exp 20.6 -> 30.9, z 6.05 -> 3.71, conc 4.07 -> 2.72. Other screened candidates near sweep edges may be affected (not yet checked; screen/ left unchanged). b592: blue g 19-23 12 vs 2.8 but no excess at 23.75-24.5 and no common Gaia motion (bright stars are foreground) -> most likely chance alignment; not a lead.

2026-12-26 21:00 UTC check. v2band1-3, v2bandN1 done; v2band4 28/30; v2timeout 9/30 (all 347 rows read); v2timeoutN 29/30 (1 job failed: LVDB clone 403). PASS 594 (188 faint-only), shortlist 218. Edge bug is only in screen/screen.py (scan tile_stars and vet dr11 cone already read all neighbouring files). Added surveys/screen_edge.py + screenedge.yml (all touched files + ring coverage correction; b592 -> z 3.71, conc 2.72) and dispatched it on all 594 passes (branches se/<run>-<job>); 223 passes have rings crossing a file edge. Requeued band timeouts: 799 south (v2timeoutB), 74 north (v2timeoutBN). band4 timeouts still to requeue.

2026-12-27 03:00 UTC check. Corrected screen (screen_edge) 444/594 returned (south 18/20 jobs, 21 rows FAIL on download timeouts). conc>=3 & z_all>=3: A5_z3 (= published Aquarius E), y1068 (= SCOUT 3), g55 (SMC, z_ext 8.7), y309 (LMC outskirts, z_ext 8.6), b305, b702 (z_bright -0.06). b305 (11.95,-33.13) star by star: blue 28 vs 9.9 but 21 of them at g 23.75-24.5 and galaxies 50 vs 38 -> likely faint galaxies classed as stars; Gaia query 503. No new lead. PASS now 648, shortlist 237. v2timeout 26/30, v2timeoutB 14/30. Requeued: band4 532 (v2timeoutC2), north 14 (v2timeoutCN2), screen retry/new 56 south + 19 north (cands_screenedge2_*). First timeoutC dispatch cancelled (files not yet pushed).

2026-12-27 09:00 UTC check. PASS 692 (226 faint-only), shortlist 257, corrected screen 497 returned. conc>=3 & z_all>=3 unchanged (A5_z3=Aquarius E, y1068=SCOUT 3, g55, y309, b305, b702) -> no new lead. Rows still unread: 650 south + 4 north + 158 band4 (v2timeoutC2 26/30) of 8,685. Requeued v2timeoutD_south/north and screen of 190+5 unscreened passes (cands_screenedge3_*). v2timeoutB 29/30.

2026-12-27 15:00 UTC check. PASS 700 (227 faint-only), shortlist 261, corrected screen 653. New conc>=3: bn83 (96.73,+76.55; z_all 3.08, 38 vs 21.8, z_ext 0.97; DR9 cutout no obvious clump; SIMBAD down) - too weak, not a lead; y518 (40.23,-73.25; SMC side, z_ext 4.15). No new lead. Unread 678/8,683 (v2timeoutD_south 10/30 queued/running; band4 158 -> v2timeoutE). Screen of 46+1 unscreened passes dispatched (cands_screenedge4_*).

2026-12-27 21:00 UTC check. Read 11,253 rows / 11,117 unique positions. PASS (G1,G2,G3,G5) 722 (235 faint-only), shortlist 269. Corrected screen 711 of 722 (37 new dispatched as cands_screenedge5_south, 26 returned so far, max conc 2.28). conc>=3 & z_all>=3 list unchanged (A5_z3=Aquarius E, y1068=SCOUT 3, g55, y309, b305, b702, bn83, y518) -> no new lead. 323 of 8,683 listed rows without a result (321 south, 2 north) -> requeued once more as v2timeoutF_south, v2timeoutFN. One job of v2timeoutD_south still running.

2026-12-28 03:30 UTC check. All vetting reruns finished. PASS 737 (243 faint-only), shortlist 279. 42 of 8,683 listed rows never got a result (timeouts); not requeued again, listed in dr11v2/unread_final.csv. Corrected screen 728 of 737 (run 52218240372, 13/20 jobs done; 9 passes pending). conc>=3 & z_all>=3 list unchanged -> no new lead.

## DECam DR11 v2 re-search: close-out, 2026-12-28 09:30 UTC
- PASS 737 (243 faint-only; includes known objects), shortlist 279. Corrected screen 728 of 737; run 52218240372 completed; 9 passes returned no result (dr11v2/unscreened_final.csv), not rerun.
- 42 of 8,683 listed candidates have no vetting result (dr11v2/unread_final.csv), not rerun. Both lists are unchecked, not rejected.
- conc>=3 & z_all>=3: A5_z3 (= Aquarius E), y1068 (= SCOUT 3), g55, y309 (Magellanic), b305, b702, bn83, y518 (weak or contaminated). No new lead. No confirmed new satellite.
- Not started: re-search of Rubin and Euclid with the v2 method. No further checks scheduled.

## Rubin / Euclid re-search, 2026-12-28
- Rubin: not run. The Rubin Science Platform has been offline since 2026-12-24 (security incident); not back before 2026-12-30.
- Euclid run 52339416914: CANCELLED, output not to be used. Anonymous ESA TAP silently truncates a result at 50,000 rows (tile 301: 149,527 rows matched, 50,000 returned).
  Fix in surveys/euclid_dr1.py: all cuts moved into SQL; a capped result is split by declination and re-queried (tile 301: 105,879 stars, agrees with a server COUNT).
- The 2026-12-19 Euclid search logged counts above 50,000 (tile 301: 91,176), so it was not cut at this limit.

### Euclid v2 build and vet, 2026-12-30 (1055 of 1061 tiles; 6 still scanning in run 52680814393)
- 1055 tiles read (171 with no searchable window). Files: euclid/v2_flagged.csv (15544), v2_cands.csv (1045), vet_v2_all.csv, vet_v2_annot.csv (run 52697181748).
- 1045 vetted, no error column filled. flag=1: 180 (25 by a large galaxy, 52 in crowded regions, 103 isolated).
- Isolated, flag=1, >=4 sigma: 52, of which 9 also have peak >= 1.3 (e933 e359 e373 e728 e992 e850 e491 e633 e551; same positions as e917 e352 e366 e713 e976 e836 e483 e621 e542 in v2p1).
- Excess >=3 sigma with galaxies lower: 313, of which 133 fail only depth.
- The 9: no visible object in 5' LS DR10 / DSS2 images; NED 3' cone shows no object typed as cluster or group (most entries are unclassified). SIMBAD unreachable. None confirmed.

### Euclid v2 complete, 2026-12-30 (all 1061 tiles)
- Final build: v2_flagged.csv 15735, v2_cands.csv 1048. 5 positions new since the partial build (v2b_cands.csv, run 52732448792): none flagged. 2 earlier positions drop out of the final list but stay in vet_v2_all.csv.
- vet_v2_all.csv: 1050 vetted, 180 flag=1 (25 by a large galaxy, 52 crowded, 103 isolated); 52 isolated >=4 sigma, 9 of them peaked. No confirmed satellite.

### Top 9 Euclid candidates vs Legacy Survey (independent imaging), 2026-12-30
Table: euclid/independent_check_top9.csv. LS DR10 (DR9 for e728, e633), PSF sources, snr_g,r>5, r<23.5, optical mask bits only; same window/ring as vet_v2.
- No significant star excess (z<2): e933 0.68, e359 -0.22, e373 0.82, e728 1.08, e491 1.53, e551 1.52 (blue 2.25).
- Excess also in LS: e992 4.28, e850 3.32, e633 2.14, each with a red (g-r 1.2-1.8) excess too (2.2, 3.0, 2.3) and colours like the surroundings (KS p 0.999, 0.31, 0.52). No distinct population.
- e491: 6 of 20 Euclid "stars" are extended in LS. e933: excess is mainly red stars, not blue.
- Limits: LS sees largely the same stars, so this is not an independent sample of the sky; DR9 is shallower (26 and 14 Euclid stars missing for e728, e633). None confirmed.
