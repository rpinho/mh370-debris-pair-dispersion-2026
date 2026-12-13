# ASSUMPTIONS.md — Explicit Assumptions, Proofs & Counterexamples

**Lane:** `mh370_pair_dispersion` (LEADS.md #40)
**Date (UTC):** 2026-12-13

Every implicit assumption of using MH370 debris pairs as a relative-dispersion clock is listed below and either **proven mathematically/numerically** or **refuted with a concrete counterexample** from our NOAA GDP drifter and synthetic-injection experiments.

---

## Assumption 1: Coastal Beaching-Lag & Discovery-Lag Blurring Is Negligible
- **Verdict:** **REFUTED (Concrete Numerical Counterexample)**
- **Mechanism:** Observed recovery time is $t_{\text{rec},i} = t_{\text{drift},i} + \tau_{\text{beach},i}$, where $\tau_{\text{beach},i} \ge 0$ is the unknown time an item sits on a beach (or recirculates in nearshore surf) before discovery. Crucially, public awareness of MH370 debris only turned on after the Réunion flaperon discovery on Day 508 (2015-07-29), creating an asymmetric, non-stationary discovery lag.
- **Numerical Counterexample (from `results/controls_and_injections.json` beaching-lag sweep, 300 trials/level):**
  - $\tau_{\text{beach}} = 0\text{ d}$: Model C start-latitude MAE = `1.54°`, close-pair rate ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$) = `0.0148`.
  - $\tau_{\text{beach}} = 60\text{ d}$: MAE = `1.37°`, close-pair rate = `0.0150`.
  - $\tau_{\text{beach}} = 120\text{ d}$: MAE degrades to `2.11°`, close-pair rate drops **-45%** to `0.0082`.
  - $\tau_{\text{beach}} = 180\text{ d}$: MAE degrades to `2.50°`, close-pair rate drops **-43%** to `0.0085`.
- **Direct Impact on Real MH370 Unblinding:** Because NOAA GDP WIO arrival times shift monotonically southward from median `443 d` at `30°S` to `550 d` at `34°S` to `691 d` at `40°S` (~`18–25 d/deg`), assuming $\tau_{\text{beach}} = 0$ (Model A joint) forces `mean_t = 740.4 d` all the way to the southern boundary (`-39.09°S`, MAP `-40.0°S`). Marginalizing over $\tau_{\text{beach}} \in [0, 180]\text{ d}$ (Model C) shifts the posterior northward by `+1.74°` to `-37.35°S` (90% CI `[-40.00°, -30.97°]`), and an unmodeled 200+ d discovery lag would shift it further north into `32°S–35°S`.

---

## Assumption 2: Coastal Finds Are Independently Sampled (No Observer-Clustering Bias)
- **Verdict:** **REFUTED (Concrete Counterexample — Both Synthetic & Real Blaine Gibson Expeditions)**
- **Mechanism:** Targeted beach-combing expeditions (e.g., Blaine Gibson's June 2016 Madagascar trip covering Riake Beach on 2016-06-06 and Antsiraka Beach 24.5 km away on 2016-06-12) concentrate search effort into narrow space-time windows, manufacturing artificial $(R \le 25\text{ km}, \Delta t \le 6\text{ d})$ pairs that reflect **observer trajectory**, not ocean relative dispersion.
- **Synthetic Counterexample (500 stress-test trials in `controls_and_injections.json`):**
  - Injecting 4 expedition finds within 25 km & 6 d on top of 8 diffuse independent finds inflates the close-pair coincidence false-positive rate ($p < 0.05$) from **`0.008` (0.8%)** to **`0.832` (83.2%)** — a **104x false-positive blow-up**!
  - Simultaneously, Model A's close-pair travel-time clock suffers a **`-350.9 d` young-clock bias** (reduced to `-60.4 d` when filtered).
- **Real MH370 Counterexample (from `results/unblinded_mh370.json`):**
  - Excluding Blaine Gibson expeditions (`independent_local`, $n=9$): `median_R = 2,378 km`, `obs close pairs = 2` (`p = 0.8362`), Model A clock = `553 d`.
  - Including Blaine Gibson expeditions (`all_catalog`, $n=14$): 6 artificial Madagascar pairs at `0.0–24.5 km` and `0–6 d` drag `median_R` down by **-631 km** (to `1,747 km`) and bias Model A's travel-time clock **-154 d younger** (to `399 d`)!

---

## Assumption 3: Paired Debris Items Have Identical Windage / Leeway
- **Verdict:** **REFUTED (Concrete Empirical Counterexample from 3,880 NOAA GDP Drifter Pairs)**
- **Mechanism:** Real MH370 debris spans low-freeboard submerged structures (right flaperon, outboard flap) and high-freeboard buoyant honeycomb panels (cabin interior panels, engine cowling segments). Differential windage adds a systematic relative velocity $\Delta \mathbf{v}_w \propto \Delta \alpha_{\text{wind}} \mathbf{U}_{10}$ that accelerates pair separation beyond pure ocean turbulence.
- **Empirical Counterexample (NOAA GDP `DD` both-drogued vs `UU` both-undrogued vs `DU` mixed-drogue simultaneous pairs):**
  - At $\tau = 30\text{ d}$: `DD` median `223 km` ($n=609$) < `UU` `255 km` ($n=1470$) < **`DU` mixed `307 km` ($n=1332$, +37.7% vs DD)**.
  - At $\tau = 180\text{ d}$: `DD` `775 km` ($n=354$) < `UU` `901 km` ($n=839$) < **`DU` mixed `944 km` ($n=805$, +21.8% vs DD)**.
  - At $\tau = 360\text{ d}$: `DD` `1,120 km` ($n=181$) < `UU` `1,243 km` ($n=373$) < **`DU` mixed `1,407 km` ($n=417$, +25.6% vs DD)**.
  - At $\tau = 720\text{ d}$: `DD` `1,506 km` ($n=45$, RMS `2,131 km`) < `UU` `1,856 km` ($n=59$, RMS `2,429 km`) < **`DU` mixed `1,914 km` ($n=63$, RMS `2,684 km`, +27.1% median vs DD)**.
- **Consequence:** Even for a modest drogued-vs-undrogued windage mismatch (~0.5–1% of 10m wind), mixed pairs separate **22%–38% faster** than matched pairs, introducing a `+150 to +300 d` systematic bias if scored against a homogeneous-windage dispersion curve.

---

## Assumption 4: Pair Separation Remains Un-Saturated at 400–1,000 Days
- **Verdict:** **REFUTED (Empirical Saturation Plateau Proven)**
- **Empirical Proof (3,880 NOAA GDP simultaneous pairs):**
  - From $\tau = 10\text{ d}$ to $300\text{ d}$, RMS separation grows **9.5x** (`198 km` $\to$ `1,891 km`); synthetic injection recovery is strong ($r = 0.883$ for Model A, $r = 0.858$ for Model B).
  - From $\tau = 540\text{ d}$ to $1,020\text{ d}$ (the MH370 recovery window), RMS separation grows only **+9.4%** (`2,265 km` $\to$ `2,478 km`) while the 10th–90th percentile span is `486–3,962 km`.
  - Consequently, on 2,000 MH370-regime synthetic injections ($\tau \in [420, 960]\text{ d}$), travel-time correlation collapses to $r = 0.318$ (Model A) and $r = 0.307$ (Model B) with MAE `~149 d` and 90% CI widths of `576–712 d`.

---

## Assumption 5: Unordered Pair Separations $\binom{N}{2}$ Are Statistically Independent
- **Verdict:** **REFUTED (Mathematical Proof + U-Statistic Correction Verified)**
- **Mathematical Proof:** For $N$ items, the $\binom{N}{2} = N(N-1)/2$ pairwise distances share vertices (each item appears in $N-1$ pairs) and satisfy the triangle inequality $R_{ik} \le R_{ij} + R_{jk}$. Treating all $\binom{N}{2}$ pairs as independent inflates Fisher information by $\mathcal{O}(N)$ and produces severely anticonservative credible intervals.
- **Verification:** Scaling pair log-likelihoods by the U-statistic effective-DOF factor $\alpha_{\text{eff}} = \min(1, N / (2|\mathcal{P}|))$ achieved calibrated 90% CI coverage across all 5,000+ pre-unblinding injections (`0.930–0.988` for $\tau$, `0.865–0.985` for $\phi_0$, all passing Gate 1A).
