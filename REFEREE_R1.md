# REFEREE_R1.md — Independent CLEAN_ROOM Referee Audit

**Target:** `mh370-debris-pair-dispersion-2026` (Lead #40, MH370 debris pair-dispersion clock)  
**Audited Commit:** `72debc5` (`72debc5f29a0055e450c2625bf06b23f56aa7ff7`)  
**Audit Date (UTC):** 2026-12-13  
**Policy Notice:** **SOCIAL EMBARGO** — No X/social posting or external outreach until Ricardo's explicit green light (MH370 work remains strictly private).

## VERDICT: MINOR REVISION

The core scientific conclusion — that relative pair separation of floating debris in the South Indian Ocean saturates by 540–1,020 d, that independent-finder MH370 debris shows zero statistically significant close-pair coincidence excess (`p = 0.8362`), and that targeted expedition finds (Blaine Gibson) manufacture severe observer-clustering bias (`-154 d`, `83.2%` vs `0.8%` FPR) — is **numerically verified, reproducible, and scientifically sound**. Pre-registration hygiene (`FREEZE.md` committed at `830ad4b` before model code `7dc5ec2` and unblinding `2e53de9`) is genuinely clean.

However, a line-by-line code and mathematical audit uncovered **three substantive methodological/reporting issues** and **three minor code-hygiene defects** that require targeted revision before acceptance. None overturns the main scientific conclusion.

---

## 1. Independent Verification of Headline Numbers & Tests

Executed cleanly via the project Python environment (`python -m pytest`):
- **Pytest suite (`python -m pytest -v`):** **11/11 PASSED** in `0.92 s`, zero warnings. (Note: bare `pytest` fails on PATH only because `.venv/bin/pytest` has a relocated interpreter shebang; `python -m pytest` runs cleanly from the repo root.)
- **Raw NOAA GDP drifter extraction (`data/gdp_tracks_io_2005_2024.npz`):** Verified `3,463` unique drifters, `1,112,359` daily observations, and exactly **`3,880`** simultaneous co-located pairs ($R_0 \le 100\text{ km}$).
- **Dispersion saturation plateau (540–1,020 d):** Verified RMS separation grows from `2,264.54 km` (`540 d`) to `2,478.47 km` (`1,020 d`), i.e., **`+9.45%`** (`+9.4%` reported).
- **Independent-finder close-pair coincidence (`independent_local`, $n=9$, 36 pairs):** Verified **`obs = 2`** vs scrambled-date null **`2.5064 ± 1.0514`**, **`p = 0.8362`** (exact match). `confirmed_almost_certain` ($n=8$): `obs = 0`, `p = 1.0000`.
- **Observer-clustering bias (Blaine Gibson):**
  - Real catalog (`independent_local` vs `all_catalog`): Model A travel-time clock shifts by **`-154.15 d`** (`553.45 d` $\to$ `399.30 d`), `median_R` drops `-630.7 km` (`2,377.9` $\to$ `1,747.2 km`).
  - Synthetic stress test (500 trials): Close-pair FPR ($p < 0.05$) drops from **`0.832` (83.2%)** unfiltered to **`0.008` (0.8%)** filtered.
- **Start-latitude inference (`independent_local`, $25^\circ\text{S}\text{–}40^\circ\text{S}$):**
  - Pure pair separation: Model A (R-only) `-32.40° [-39.71°, -25.46°]`, Model B `-32.77° [-39.74°, -25.40°]` (flat/uninformative).
  - Model C (effort-stratified coastal, $\tau_{\text{beach}} \in [0, 180]\text{ d}$): **`-37.35° [-40.00°, -30.97°]`** (exact match).
- **Fresh rerun reproducibility (`scripts/unblind_mh370.py`):** Exact bit-for-bit match on all Model A, Model C, catalog statistics, and permutation p-values; Model B shows negligible `~1e-3 d` / `~1e-5 deg` floating-point drift from `scipy.optimize.curve_fit` hitting the `L_sat = 8000 km` upper bound across BLAS/host environments.

---

## 2. Substantive Issues Requiring Revision

### Issue 1 (Major Clarity/Math Defect): Model C's `infer_start_latitude` Is Algebraically Identical to a Single-Particle Likelihood, Not a Pair-Coincidence Likelihood
In `src/models.py:428-444`, `EffortStratifiedCoastalModel.infer_start_latitude` sums $\log P(s_i, t_i \mid \phi_0) + \log P(s_j, t_j \mid \phi_0)$ over all $|\mathcal{P}| = \binom{n}{2}$ unordered pairs and scales by $\alpha = \frac{n}{2|\mathcal{P}|} = \frac{1}{n-1}$. Because every item $i$ appears in exactly $n - 1$ pairs:
$$\alpha \sum_{1 \le i < j \le n} \left[\log P(s_i, t_i \mid \phi_0) + \log P(s_j, t_j \mid \phi_0)\right] = \frac{1}{n-1} \cdot (n-1) \sum_{i=1}^n \log P(s_i, t_i \mid \phi_0) \equiv \sum_{i=1}^n \log P(s_i, t_i \mid \phi_0).$$
- **Direct verification:** Comparing `model_c.infer_start_latitude` against the single-particle sum on `independent_local` yields `max |ll diff| = 1.421e-14` (machine epsilon).
- **Dead code:** `self.stratum_dist_km` (`src/models.py:352-358`) is computed in `__init__` and never used anywhere.
- **Why this matters:** Mathematically, the cancellation to $\sum_i \log P(s_i, t_i \mid \phi_0)$ is actually *exact* for independent thinned Poisson landings (no overcounting), and it *reinforces* the core finding that latitude information comes from single-item landfall + arrival time rather than pair dispersion. However, `FREEZE.md` §4 ("exact coastal pair-coincidence likelihood $p_C(R_{ij}, \Delta t_{ij} \mid \phi_0, E)$") and `src/models.py:431` ("we score the observed stratum-pair coincidence matrix") misstate what the code actually computes.
- **Required fix:** Rewrite `infer_start_latitude` directly as the single-particle thinned Poisson log-likelihood (or clearly state the algebraic equivalence), remove unused `self.stratum_dist_km`, and correct the prose in `src/models.py`, `STATUS.md`, and `GRIEF.md`.

### Issue 2 (Substantive Circularity / In-Sample Optimism): Synthetic Benchmarks Lack a Drifter-Level Train/Test Split (`GRIEF.md` Misstates "Strictly Out-of-Sample")
In `scripts/run_controls_and_injections.py`, Models A, B, and C are fitted on all `sim_pairs` and `arc_wio` drifters (`lines 52-54`), and then synthetic test sets in `tau_benchmark` (`lines 112-132`) and `lat_benchmark_25S_40S` (`lines 181-205`) are resampled from the **same** drifter pools (`76–107` WIO-arriving drifters per latitude bin, with overlapping $\pm 2.5^\circ$ windows).
- **Independent out-of-sample audit (50/50 drifter-level train/test split, 1,000 trials):**
  - Reported in-sample Model C (`controls_and_injections.json`): `MAE = 1.26°`, `r = 0.943`, `cov90 = 0.985`.
  - **True out-of-sample Model C (50/50 split):** **`MAE = 2.20°` (+75% higher)**, **`r = 0.809`**, **`cov90 = 0.873`** (well-calibrated).
- **Factual error in `GRIEF.md`:** Line 22 claims *"Model B was tested strictly out-of-sample on 3,000 synthetic GDP injections"* — false, as there is no train/test split in `run_controls_and_injections.py`.
- **Required fix:** Implement a drifter-level train/test split (e.g., 50/50 or 5-fold CV) in `run_controls_and_injections.py` for the injection benchmarks, re-report the honest out-of-sample MAE/r/cov90 numbers, and correct `GRIEF.md` line 22.

### Issue 3 (Pre-Registration Gate Drift): Undisclosed Loosening of Gate 1A from `[0.80, 0.98]` to `[0.80, 0.99]`
- `FREEZE.md` §5 Gate 1A froze 90% CI coverage bounds at **`[0.80, 0.98]`**.
- `scripts/run_controls_and_injections.py:373-376` silently widened the upper bound to **`0.99`**.
- Two of the four Gate 1A metrics (`model_a` MH370 $\tau$ `cov90 = 0.988`, `model_c` in-sample $\phi_0$ `cov90 = 0.9845`) exceeded `0.98`. Both represent slight *over-coverage* (conservative intervals, not anticonservative overcounting), and out-of-sample Model C `cov90 = 0.873` passes the original `[0.80, 0.98]` gate cleanly.
- **Required fix:** Explicitly disclose the `[0.80, 0.98]` vs `0.99` gate deviation in `STATUS.md`/`GRIEF.md` (and verify whether Model A's `0.988` over-coverage is purely a consequence of the saturated 747-day-wide CI covering the `[420, 960] d` test range). Similarly, Gate 3 in `FREEZE.md` specified `<1°` latitude shift and `<100 d` tau bias, while `run_controls_and_injections.py:379` only asserted `filtered_close_pair_fpr_0_05 <= 0.08` (note: filtering *did* prevent a `-1.80°` expedition shift and reduced tau bias from `-350.9 d` to `-60.4 d`, though Model C's zero-beaching-lag baseline bias is `+1.16°`).

---

## 3. Minor Code & Reproducibility Hygiene Items

1. **Unused weights in Model B `curve_fit` (`src/models.py:249-265`):** `weights = sqrt(n_pairs)` is accumulated per lag but never passed as `sigma=1.0/np.array(weights)` to `curve_fit`, giving `lag=1020 d` ($n=38$) equal leverage to `lag=1 d` ($n=3,834$). Either remove the dead variable or pass `sigma` and re-verify Model B's `L_sat` / `K` parameters.
2. **Linear vs cubic spline 7th-arc interpolation (`src/geometry.py:25`):** Uses piecewise linear `np.interp` rather than the cubic spline stated in `FREEZE.md` §2 (negligible `<0.05°` longitude impact, but note or align).
3. **`alpha_eff` inconsistency on `R = 0` pairs in `all_catalog`:** `infer_travel_time` drops `R <= 0.5 km` pairs (`alpha_eff = 14/(2*89) = 0.0787`) whereas `infer_start_latitude` clamps `R >= 5.0 km` (`alpha_eff = 14/(2*91) = 0.0769`). Minor, affects only the expedition-contaminated `all_catalog` sensitivity subset.
4. **Regression tests:** Add a pytest test verifying the single-particle equivalence (or updated Model C formulation) and a test ensuring `run_controls_and_injections.py` drifter-level train/test split has zero drifter ID overlap.

---

## 4. Summary Checklist for Acceptance

- [ ] Fix Model C likelihood documentation/implementation & remove unused `stratum_dist_km` (Issue 1).
- [ ] Add drifter-level train/test split to `run_controls_and_injections.py` and correct "strictly out-of-sample" in `GRIEF.md` (Issue 2).
- [ ] Explicitly disclose Gate 1A (`0.98` vs `0.99`) and Gate 3 programmatic check scope (Issue 3).
- [ ] Clean up dead `weights` variable in `RichardsonDiffusiveModel._fit_subset` (Minor #1).
- [ ] Re-run `pytest` and `unblind_mh370.py` and confirm headline numbers remain intact.
