# REFEREE_R2.md — Blind CLEAN_ROOM R2 Verification Audit

**Target:** `mh370-debris-pair-dispersion-2026` (Lead #40, MH370 debris pair-dispersion clock)  
**Audited Commit:** `39213f7` (`39213f7` + revision commit `694575d`)  
**Audit Date (UTC):** 2026-12-13  
**Policy Notice:** **SOCIAL EMBARGO** — GitHub + Zenodo archival only after ACCEPT; **NO X/social posting or external outreach** until Ricardo's explicit green light.

## VERDICT: ACCEPT

All four R1 CLEAN_ROOM referee items have been rigorously resolved, verified in code and tests, and transparently documented without altering the immutable pre-registration (`FREEZE.md` diff from `830ad4b..39213f7` is empty). No fatal or major issues remain.

---

## R1-to-R2 Resolution Verification

1. **R1 Issue 1 (Model C Algebraic Identity & Dead Code) — RESOLVED:**
   - `EffortStratifiedCoastalModel.infer_start_latitude` (`src/models.py`) now computes the exact single-particle thinned Poisson log-likelihood $\sum_{i=1}^n \log P(s_i, t_i \mid \phi_0)$ directly, with the U-statistic telescoping identity documented in `src/models.py`, `GRIEF.md`, and `STATUS.md`.
   - Dead `self.stratum_dist_km` removed.
   - Locked in by permanent pytest test `test_model_c_single_particle_algebraic_equivalence` (`<1e-12`).

2. **R1 Issue 2 (True 50/50 Drifter-Level Out-of-Sample Split) — RESOLVED:**
   - `split_gdp_drifters` (`src/gdp_loader.py`) enforces a strictly disjoint 50/50 drifter-ID split (`1,732` train vs `1,731` test drifters, `overlap = 0`), asserted at runtime in `scripts/run_controls_and_injections.py` and verified by `test_gdp_drifter_train_test_split_disjoint`.
   - Verified out-of-sample results in `results/controls_and_injections.json`:
     - **Model C (Winner):** `MAE = 2.00°`, `r = 0.847`, **`cov90 = 0.9285`**, `width90 = 8.68°`, `AUC = 0.982` (PASSES strict `[0.80, 0.98]`).
     - **Model B (Richardson):** MH370 $\tau$ `MAE = 128.6 d`, `r = 0.285`, **`cov90 = 0.9375`** (PASSES strict `[0.80, 0.98]`); Latitude `MAE = 3.89°`, `r = 0.163`, `cov90 = 0.8675`, `AUC = 0.611`.
     - **Model A (Loser on OOS calibration):** Transparently reported as failing strict OOS latitude calibration (`cov90 = 0.660`, `MAE = 2.89°`) and `Model A (R-only)` collapsing to pure noise (`r = -0.110`, `AUC = 0.420`), reinforcing Model C's selection.
     - **Nulls (OOS):** Scrambled-date `FPR(p<0.05) = 0.0050`, Unpaired-release `FPR(p<0.05) = 0.0180` (both PASS `<= 0.07`).
     - **Observer clustering (OOS):** Close-pair `FPR = 0.884` unfiltered $\to$ `0.008` filtered (PASS).

3. **R1 Issue 3 (Strict `[0.80, 0.98]` Gate Bounds & Drift Disclosure) — RESOLVED:**
   - `FREEZE.md` remains 100% untouched since commit `830ad4b`.
   - Strict `[0.80, 0.98]` Gate 1A bounds and Gate 3 tau-bias check restored in `scripts/run_controls_and_injections.py`.
   - R1's in-sample resampling, `0.98 -> 0.99` drift, and Gate 3 scope are explicitly disclosed in `GRIEF.md` (Attack 3) and `STATUS.md`.

4. **R1 Issue 4 (Code Hygiene & Regression Tests) — RESOLVED:**
   - Dead `weights` variable removed from `RichardsonDiffusiveModel._fit_subset`.
   - Piecewise linear `np.interp` vs cubic spline note added (`<0.05°` lon difference).
   - `alpha_eff` consistency on `R = 0` pairs fixed and locked in by `test_alpha_eff_consistent_with_zero_distance_pairs`.

---

## Independent R2 Execution Checks

- **Pytest (`python -m pytest -v`):** **14/14 PASSED** in `1.07 s`.
- **Unblinded rerun (`scripts/unblind_mh370.py`):** All headline numbers verified intact:
  - `independent_local` ($n=9$, 36 pairs): `median_R = 2,378 km`, `RMS_R = 2,406 km`; close-pair coincidence ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$): **`obs = 2` vs null `2.51 ± 1.05`, `p = 0.8362`** (NULL).
  - Global travel-time clock: Model A `553 d [226, 938]`, Model B `700 d [396, 972]`; `all_catalog` (with Blaine Gibson): Model A `398 d` (`-155 d` bias).
  - Pure pair-separation latitude: Model A (R-only) `-32.40° [-39.71°, -25.46°]`, Model B `-32.77° [-39.74°, -25.40°]` (flat/uninformative).
  - Coastal arrival-time latitude: Model C **`-37.35° [-40.00°, -30.97°]`** (jackknife `[-38.11°, -36.46°]`).

**Final Disposition:** **ACCEPT** for archival release (GitHub + Zenodo only; strict **SOCIAL EMBARGO** remains in effect).
