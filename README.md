# ufd-dr11-search
Automated search for faint Milky Way satellite (dwarf) galaxies in DESI Legacy Surveys DR11 (south), via NOIRLab Astro Data Lab.

**Progress and any leads: [results/SUMMARY.md](results/SUMMARY.md)** (updated automatically after each run). All hits: `results/hits.csv`.

- Datasets: DR11 south (results/) and DR11 north, Dec>32, g and r only (results_north/; BASS/MzLS photometry with DECam-band isochrones: an approximation).
- Sky (south): Galactic latitude 10-25 deg (searched first; skipped by the 2025/26 DELVE census) plus remaining |b|>25 tiles. 2,597 tiles.
- Detector: the authors' `simple` star-count search plus `ugali` likelihood fits; depth-adaptive first stage (v5); stars
  without i-band use g-r only. Tested on 41 known galaxies (14/18 untouched ultra-faint dwarfs recovered) and 120 planted fakes.
- Thresholds are borrowed from DELVE/DES, not calibrated for DR11, and NOT re-tested at low latitude yet.
  An "UNEXPLAINED" hit is a lead to vet, not a discovery.
- Runs itself: 20 parallel jobs, each saving every 25 minutes; a collect job merges results, classifies hits against
  known objects, OpenNGC galaxies and galstreams streams, then restarts the workflow until every tile is done.
  A 3-hourly schedule restarts the chain if it ever stops. Failed tiles (data-server errors) are retried.
