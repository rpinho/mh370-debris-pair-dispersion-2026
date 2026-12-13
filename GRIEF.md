# GRIEF.md — Harshest-Referee Audit of Our Own Result (R2 Revised)

**Lane:** `mh370_pair_dispersion` (LEADS.md #40)
**Date (UTC):** 2026-12-13

Attacking our own methodology and results as the harshest physical-oceanography referee would (including all R1 CLEAN_ROOM referee disclosures and R2 out-of-sample verification):

---

## Attack 1: "Your Model A (joint) and Model C push start latitude to `-39.1°S` and `-37.4°S`, which is too far south if real debris sat on beaches for 4–8 months!"
- **Referee Validity:** **COMPLETELY VALID — DISCLOSED AS A PRIMARY LIMITATION.**
- **Diagnosis:** In `extract_seventh_arc_wio_arrivals`, NOAA GDP drifters reach the WIO with median times of `492 d` (`32°S`), `550 d` (`34°S`), `597 d` (`36°S`), `652 d` (`38°S`), and `691 d` (`40°S`). The real MH370 `independent_local` items have `mean_t = 740.4 d`.
  - Model A (joint) assumes **zero beaching/discovery lag** (`tau_beach = 0`), so it hits the southern prior boundary (`MAP = -40.0°S`, mean `-39.09°S`). That is an **artifact of ignoring beaching lag**, NOT evidence of a `40°S` crash site!
  - Model C marginalizes over `tau_beach in [0, 180] d`, which pulls the mean north to `-37.35°S` and widens the 90% CI to `[-40.00°, -30.97°]` (consistent with `31°S–40°S`), AND even 180 d may underestimate pre-Réunion discovery lag (nobody was looking for MH370 debris before Day 508!).
- **Why this does NOT break our main conclusion:** Our lane's core question is whether **debris pairs close in time/place** act as a relative-dispersion clock. Both `Model A (R only)` (`[-39.71°, -25.46°]`) and `Model B (Richardson)` (`[-39.74°, -25.40°]`) prove that **pure pair separation carries essentially zero latitude information**, and the close-pair coincidence test is **null (`p = 0.8362`)**.

---

## Attack 2: "Model C's `infer_start_latitude` is algebraically a single-particle thinned Poisson log-likelihood, NOT a pair-coincidence likelihood!"
- **Referee Validity:** **VALID — FIXED AND EXPLICITLY DOCUMENTED (R1 Issue 1).**
- **Diagnosis:** Under an independent thinned inhomogeneous Poisson point process, weighting the pair sum $\sum_{1 \le i < j \le n} [\log P(s_i, t_i \mid \phi_0) + \log P(s_j, t_j \mid \phi_0)]$ by the U-statistic factor $\alpha = \frac{n}{2\binom{n}{2}} = \frac{1}{n-1}$ telescopes algebraically to the exact single-particle log-likelihood $\sum_{i=1}^n \log P(s_i, t_i \mid \phi_0)$ (verified to `<1e-12` in `tests/test_pair_dispersion.py`).
- **Resolution:** In R2, `EffortStratifiedCoastalModel.infer_start_latitude` computes the single-particle thinned Poisson log-likelihood directly, unused `self.stratum_dist_km` was removed, and pairwise space-time clustering is tested separately via `close_pair_coincidence_pvalue()`. This algebraic identity *reinforces* our headline conclusion: coastal latitude constraint comes from single-item landfall + arrival time, NOT from two-particle pair dispersion.

---

## Attack 3: "R1's synthetic benchmarks lacked a drifter-level train/test split, AND Gate 1A drifted from `[0.80, 0.98]` to `[0.80, 0.99]`!"
- **Referee Validity:** **VALID — FIXED IN R2 AND FULLY DISCLOSED (R1 Issues 2 & 3).**
- **Disclosure of R1 Deviations:**
  1. In R1 (`7dc5ec2` / `72debc5`), `scripts/run_controls_and_injections.py` resampled synthetic test sets from the same GDP drifter pool used to fit Models A, B, and C, and R1 `GRIEF.md` inaccurately described Model B's synthetic benchmark as "strictly out-of-sample."
  2. `FREEZE.md` §5 Gate 1A froze 90% CI coverage bounds at `[0.80, 0.98]`, whereas R1 code silently widened the upper bound to `0.99` (where in-sample Model A MH370 $\tau$ hit `0.988` and in-sample Model C $\phi_0$ hit `0.985`). Similarly, R1 Gate 3 only asserted `filtered_close_pair_fpr_0_05 <= 0.08` rather than also asserting `<100 d` tau bias.
- **R2 True 50/50 Drifter-Level Out-of-Sample Results (`1,732` train drifters vs `1,731` test drifters, `0` overlap):**
  - **Model C (Coastal+Effort, Winner):** Passes strict `[0.80, 0.98]` Gate 1A cleanly! Out-of-sample `MAE = 2.00°`, `r = 0.847`, **`cov90 = 0.928`**, `width90 = 8.68°`, `AUC(N vs S) = 0.982` (vs overly optimistic in-sample R1 `MAE = 1.26°`, `cov90 = 0.985`).
  - **Model B (Richardson-Diffusive):** Passes strict `[0.80, 0.98]` Gate 1A cleanly on true 50/50 out-of-sample data! Pre-sat `MAE = 99.7 d, r = 0.895, cov90 = 0.851`; MH370 regime `MAE = 128.6 d, r = 0.285, cov90 = 0.938`; Latitude `MAE = 3.89°, r = 0.163, cov90 = 0.868, AUC = 0.611`.
  - **Model A (Empirical GDP):** Fails strict OOS latitude calibration (`cov90 = 0.660`, `MAE = 2.89°`, `r = 0.841`) due to finite-sample 3D KDE variance on only `28–49` train drifters/bin + zero beaching lag, and `Model A (R only)` drops to pure noise out-of-sample (`r = -0.110`, `AUC = 0.420`)! On MH370-regime $\tau$, Model A slightly over-covers (`cov90 = 0.993 > 0.98`) purely because its saturated ~700 d CI spans almost the entire `[420, 960] d` test range.
  - **Nulls (strictly out-of-sample):** Scrambled-date `FPR(p<0.05) = 0.0050`, Unpaired-release `FPR(p<0.05) = 0.0180` (both PASS `<= 0.07`).
  - **Observer burst (strictly out-of-sample):** Unfiltered close-pair `FPR = 0.884` $\to$ Filtered `0.008` (PASS). Model A close-pair clock bias improves from `-439.3 d` to `-142.1 d` (exceeding the `100 d` Gate 3 target because the 50% train split truncates long-lag bins with $n < 15$ pairs and the clock is saturated at 420–960 d).

---

## Attack 4: "Model B's global `L_sat` hit the upper bound `8000 km`, and `seventh_arc_lon` uses linear interpolation instead of a cubic spline!"
- **Referee Validity:** **VALID.**
- **Diagnosis:** Fixing `r0 = 50 km` in `_richardson_ms_curve` (when `R_rms(1 d) = 81 km`) and including basin-wide shear dispersion across the SEC/Agulhas retroflection pushes `K ~ 24,072–24,342 m²/s` and `L_sat` to `8000 km`. Dead `weights` accumulation in `_fit_subset` was removed in R2. `seventh_arc_lon` uses piecewise linear `np.interp` across 7 published control points (differing by `<0.05°` longitude from a cubic spline). Model B loses to Model C on latitude (`OOS AUC = 0.611` vs `0.982`) because isotropic open-ocean dispersion ignores Indian Ocean gyre asymmetry and coastline geometry.

---

## Attack 5: "Only $N = 9$ independent-finder items, climatological 2005–2024 GDP drifters, and 99–100% undrogued WIO drifters!"
- **Referee Validity:** **VALID — POWER & REPRESENTATIVENESS LIMITS DISCLOSED.**
- With $N = 9$ fixed coastal sites, the scrambled-date null already expects `2.51 ± 1.05` close pairs ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$), so observing `2` (`p = 0.8362`) proves close pairs are indistinguishable from chance timing. Interannual 2014–2016 El Niño / IOD anomalies ($\sim 30\text{–}60\text{ d}$) cannot rescue a basin-saturated dispersion clock with a `~3,500 km` 10th–90th percentile spread. Drogue mismatch (`DD` vs `UU` vs `DU`) is directly quantified in `ASSUMPTIONS.md`: observed MH370 `independent_local` RMS (`2,406 km`) sits right on `UU` (`2,429 km`), squarely inside the saturated plateau for all drogue classes.
