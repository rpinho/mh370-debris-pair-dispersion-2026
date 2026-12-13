# STATUS.md — MH370 Debris Pair-Dispersion Clock (LEADS.md #40)

**Last Updated (UTC):** 2026-12-13T17:58:00Z
**Phase:** R2 REVISION COMPLETE — All 4 R1 Referee Items Resolved, True 50/50 OOS Split Verified, 14/14 Pytest Passed

## Checklist
- [x] Workspace initialized & raw NOAA GDP drifter data (`gdp_tracks_io_2005_2024.npz`, 3,463 drifters / 1,112,359 daily obs) prepared in `data/`
- [x] `FREEZE.md` committed to git (`830ad4b`) BEFORE any model code or real MH370 scoring (left untouched as immutable pre-registration)
- [x] 3 independent models built (`src/models.py`):
  - Model A: Empirical NOAA GDP pair dispersion
  - Model B: Analytical Richardson-to-Diffusive pair dispersion (dead `weights` removed in R2)
  - Model C: Effort-stratified coastal thinned Poisson model (R2: algebraically exact single-particle Poisson log-likelihood documented & written directly, dead `stratum_dist_km` removed; pairwise clustering tested separately via `close_pair_coincidence_pvalue()`)
- [x] True 50/50 drifter-level out-of-sample control & injection swarm (`results/controls_and_injections.json`, `1,732` train vs `1,731` test drifters, `0` overlap):
  - Full climatology: 3,880 simultaneous co-located NOAA GDP pairs ($R_0 \le 100\text{ km}$)
  - Pre-saturation clock (10–300 d, $N=1{,}000$ OOS): Model A `MAE=100.1 d, r=0.907, cov90=0.940`; Model B `MAE=99.7 d, r=0.895, cov90=0.851`
  - MH370-regime clock (420–960 d, $N=2{,}000$ OOS): Model A `MAE=121.3 d, r=0.303, cov90=0.993` (slight conservative over-coverage from ~700 d saturated CI); Model B `MAE=128.6 d, r=0.285, cov90=0.938` (PASSES strict `[0.80, 0.98]`)
  - Start-latitude recovery ($25^\circ\text{S}\text{–}40^\circ\text{S}$, $N=2{,}000$ OOS):
    - **Model C (Winner):** `MAE=2.00°, r=0.847, cov90=0.928, width90=8.68°, AUC=0.982` (PASSES strict `[0.80, 0.98]`!)
    - Model A (joint): `MAE=2.89°, r=0.841, cov90=0.660, AUC=0.983` (under-covers OOS due to finite-sample 3D KDE variance + zero beaching lag)
    - Model A (R-only): `MAE=4.04°, r=-0.110, cov90=0.867, AUC=0.420` (pure noise OOS)
    - Model B (Richardson): `MAE=3.89°, r=0.163, cov90=0.868, AUC=0.611`
  - Nulls ($N=2{,}000$ OOS): Scrambled-date `FPR(p<0.05) = 0.0050`; Unpaired-release `FPR(p<0.05) = 0.0180` (both PASS `<= 0.07`)
  - Observer-clustering stress test ($N=500$ OOS): Unfiltered close-pair `FPR = 0.884` -> Filtered `FPR = 0.008` (PASS); Model A close-pair clock bias `-439.3 d` -> `-142.1 d` (disclosed in `GRIEF.md`)
  - **R1 Gate Drift Disclosure:** R1 (`7dc5ec2`) used in-sample resampling and widened Gate 1A from `[0.80, 0.98]` to `0.99`; R2 enforces strict `[0.80, 0.98]` on true 50/50 OOS data and transparently reports where Model A fails OOS calibration while Model C and Model B pass.
- [x] Unblinded MH370 debris pairs (`results/unblinded_mh370.json` — headline numbers intact):
  - Primary strict subset (`independent_local`, $n=9$, mean $t = 740.4\text{ d}$, 36 pairs): `median R = 2,378 km`, `RMS R = 2,406 km`
  - Close-pair coincidence ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$): **`obs = 2` vs null `2.51 ± 1.05`, `p = 0.8362`** (NULL; `confirmed_almost_certain`: `obs = 0`, `p = 1.0000`; `all_catalog` with Blaine Gibson: `obs = 8`, `p = 0.1404`)
  - Global travel-time clock: Model A `553 d [226, 938]`, Model B `700 d [396, 972]` (all_catalog with Blaine Gibson: Model A `398 d` = `-155 d` bias)
  - Pure pair-separation start latitude ($25^\circ\text{S}\text{–}40^\circ\text{S}$): Model A (R-only) `-32.40° [-39.71°, -25.46°]`, Model B `-32.77° [-39.74°, -25.40°]` (flat/uninformative)
  - Coastal arrival-time start latitude: Model C `-37.35° [-40.00°, -30.97°]` (jackknife `[-38.11°, -36.46°]`); Model A joint `-39.09° [-40.00°, -36.86°]` (zero-beaching-lag boundary artifact)
- [x] `ASSUMPTIONS.md` & `GRIEF.md` updated
- [x] Permanent pytest regression suite (`tests/test_pair_dispersion.py`, 14/14 PASSED)
- [x] Clean fresh-clone rerun verification (`14/14 pytest PASSED`, `diff -u results/unblinded_mh370.json fresh_unblinded.json` -> `FRESH_CLONE_R2_DIFF=IDENTICAL`)
