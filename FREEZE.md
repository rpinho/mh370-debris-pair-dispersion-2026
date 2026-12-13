# FREEZE.md — Pre-Registered Analysis Plan (MH370 Debris Pair-Dispersion Clock)

**Lane:** `mh370_pair_dispersion` (LEADS.md #40, blind clean-room)
**Freeze Timestamp (UTC):** 2026-12-13T17:35:00Z
**Status:** FROZEN BEFORE ANY REAL MH370 DEBRIS SCORING

---

## 1. Scientific Question

Can pairs of MH370 debris finds that are close in time and/or space serve as a **two-particle relative-dispersion clock** constraining:
1. Travel time / drift age $\tau$ (and travel distance) from release to coastal arrival, and
2. Start latitude $\phi_0 \in [25^\circ\text{S}, 40^\circ\text{S}]$ along the 7th arc?

---

## 2. Raw Data Inputs (Strictly Public)

1. **NOAA Global Drifter Program (GDP) Indian Ocean tracks:** `data/gdp_tracks_io_2005_2024.npz`
   - 3,463 unique drifters, 1,112,359 daily observations (2005–2024), `lat` $\in [-50^\circ, 5^\circ]$, `lon` $\in [15^\circ, 120^\circ]$, `undrogued` boolean flag.
2. **Published MH370 debris recovery catalog** (ATSB Final Report AE-2014-054, Oct 2017; Malaysian ICAO Annex 13 Safety Investigation Team Final Report / *Summary of Possible MH370 Debris Recovered*, Apr 2017 & Jul 2018):
   - Restricted to **Confirmed**, **Almost Certain**, and **Highly Likely** items with documented recovery dates, coastal coordinates, and finder provenance (`independent_local` vs `blaine_gibson` targeted expedition).
   - Release time fixed at $t_0 = \text{2014-03-08 00:19 UTC}$.
   - **Primary unblinded dataset (strict):** Independent-finder items only (`independent_local`), eliminating same-expedition observer clustering.
   - **Secondary sensitivity datasets:** (i) Confirmed + Almost Certain only, (ii) All Confirmed/Almost Certain/Highly Likely including Blaine Gibson trips (to explicitly quantify observer-clustering bias).
3. **7th-Arc Parameterization (published BTO 7th arc, 25°S–40°S):**
   - Piecewise-smooth published 7th-arc longitudes $\lambda_0(\phi_0)$ from $(-25^\circ, 108.5^\circ)$ through $(-30^\circ, 101.6^\circ)$, $(-35^\circ, 93.2^\circ)$, $(-40^\circ, 83.2^\circ)$ (interpolated via cubic spline across the 16 one-degree grid points $\phi_0 \in \{-40, -39, \dots, -25\}$).

---

## 3. Exact Pair-Dispersion Statistics

For any set of $N$ recovered items $\{(t_i, \phi_i, \lambda_i)\}_{i=1}^N$ with elapsed times $t_i = t_{\text{rec},i} - t_0$:
- Great-circle pair separation: $R_{ij} = d_{\text{gc}}((\phi_i, \lambda_i), (\phi_j, \lambda_j))$ (km, Haversine, $R_\oplus = 6371.0\text{ km}$).
- Arrival-time difference: $\Delta t_{ij} = |t_i - t_j|$ (days).
- Mean pair travel time: $\bar{t}_{ij} = \frac{1}{2}(t_i + t_j)$ (days).
- **Close-in-time pair subset** $\mathcal{P}_{\text{close}}(\Delta t_{\max})$: all unordered pairs $(i, j)$ with $i < j$ and $\Delta t_{ij} \le \Delta t_{\max}$ (primary $\Delta t_{\max} = 60\text{ d}$; sensitivity $\Delta t_{\max} \in \{30, 90, 180\}\text{ d}$).
- **Close-in-space-and-time coincidence count:** $C(R_{\max}, \Delta t_{\max}) = |\{(i,j): R_{ij} \le R_{\max},\ \Delta t_{ij} \le \Delta t_{\max}\}|$ with primary $(R_{\max}, \Delta t_{\max}) = (250\text{ km}, 60\text{ d})$.
- **Composite log-likelihood for $(\tau, \phi_0)$:** Because pairs sharing an item are not independent (U-statistic structure), composite pair log-likelihoods are scaled by the effective independent pair factor $\alpha_{\text{eff}} = \frac{N}{2|\mathcal{P}|}$ (or evaluated via block/item jackknife) so that credible intervals are NOT artificially narrowed by $\binom{N}{2}$ overcounting!

---

## 4. Three Independent Pair-Dispersion Models

### Model A — Empirical NOAA GDP Co-Released Drifter Pair Model (`EmpiricalGDPPairModel`)
- Extracts all simultaneous co-located GDP drifter pairs in the South Indian Ocean ($\phi \in [-42^\circ, -15^\circ]$, $\lambda \in [40^\circ, 115^\circ]$, initial separation $R_0 \le 100\text{ km}$, $|\Delta t_0| \le 5\text{ d}$) AND 7th-arc latitude-band ensembles ($\phi_0 \in [-40^\circ, -25^\circ]$, $|\lambda - \lambda_0(\phi_0)| \le 5^\circ$, $|\phi - \phi_0| \le 2.5^\circ$).
- Measures the empirical distribution $p_A(\log R \mid \tau, \phi_0)$ for $\tau \in [10, 1000]\text{ d}$ via Gaussian KDE on $\log R$ in overlapping time/latitude bins, plus the WIO-arrival pair distribution conditioning on both drifters reaching $\lambda < 65^\circ\text{E}$.
- Stratifies by drogue state (`drogued-drogued`, `undrogued-undrogued`, `mixed`) to bound windage effects.

### Model B — Richardson Super-Diffusive / Ballistic-to-Diffusive Model (`RichardsonDiffusiveModel`)
- Analytical two-particle dispersion law fitted strictly to open-ocean GDP mean-square separation $\langle R^2(\tau \mid \phi_0) \rangle$:
  $$R_{\text{free}}^2(\tau; \phi_0) = R_0^2 + \frac{\beta(\phi_0)\,\tau^3}{1 + (\tau / T_c(\phi_0))^2}$$
  which transitions smoothly from Richardson super-diffusion ($\propto \tau^3$ for $\tau \ll T_c$) to Taylor diffusion ($\propto 4 K(\phi_0) \tau$ for $\tau \gg T_c$, where $4K = \beta T_c^2$), with basin-scale saturation:
  $$\langle R^2(\tau; \phi_0) \rangle = L_{\text{sat}}^2(\phi_0) \left(1 - \exp\!\left(-\frac{R_{\text{free}}^2(\tau; \phi_0)}{L_{\text{sat}}^2(\phi_0)}\right)\right).$$
- Pair separation PDF smoothly blends the 2D Richardson stretched-exponential $p_R(R) \propto R \exp(-(R/r_0)^{2/3})$ at $\tau \ll T_c$ with the 2D diffusive Rayleigh $p_D(R) = \frac{R}{\sigma^2}\exp(-R^2/(2\sigma^2))$ at $\tau \gg T_c$, using crossover weight $w(\tau) = 1 / (1 + (\tau / T_c)^2)$.

### Model C — Effort-Stratified Coastal Pair-Arrival Coincidence Likelihood (`EffortStratifiedCoastalModel`)
- Models coastal detection on the 6 Western Indian Ocean strata (Réunion, Mauritius/Rodrigues, E. Madagascar, Mozambique, South Africa, Tanzania/Pemba) as a thinned inhomogeneous Poisson point process:
  $$\lambda_{\text{det}}(s, t \mid \phi_0) = E(s, t) \cdot \left[\lambda_{\text{GDP}}(\cdot \mid \phi_0) * p_{\text{beach}}(\cdot; \tau_{\text{beach}})\right](s, t)$$
  where $\lambda_{\text{GDP}}(s, t \mid \phi_0)$ is the empirical GDP WIO-arrival kernel from 7th-arc latitude $\phi_0$, $p_{\text{beach}}$ is an exponential beaching/discovery lag marginalized over $\tau_{\text{beach}} \in [0, 180]\text{ d}$, and $E(s, t)$ explicitly separates `independent_local` baseline effort from `targeted_expedition` burst effort.
- Computes the exact coastal pair-coincidence likelihood $p_C(R_{ij}, \Delta t_{ij} \mid \phi_0, E)$ by integrating over the coastal manifold $\mathcal{C} \times \mathcal{C}$.

---

## 5. Pre-Unblinding Injection & Null Pass Gates (SWARM_IT_RULES.md)

All tests below MUST run and pass BEFORE touching real MH370 debris pairs:

1. **Synthetic Co-Released Injections ($N_{\text{inj}} \ge 2{,}000$):**
   - Draw $\ge 2{,}000$ synthetic multi-item / pair sets from real GDP co-released / 7th-arc drifters and from forward stochastic dispersion realizations spanning $\phi_0 \in [25^\circ\text{S}, 40^\circ\text{S}]$ and $\tau \in [400, 1000]\text{ d}$.
   - **Gate 1A (Calibration):** Empirical 90% credible interval coverage for $\tau$ and $\phi_0$ must fall in $[0.80, 0.98]$ (proving no anticonservative $\binom{N}{2}$ overcounting).
   - **Gate 1B (Clock Resolving Power):** Quantify exact $\tau$ MAE, bias, and $r(\hat{\tau}, \tau_{\text{true}})$ across $\tau \in [10, 300]\text{ d}$ (pre-saturation) AND $\tau \in [400, 1000]\text{ d}$ (MH370 regime). Explicitly report whether the relative-dispersion clock has resolving power at $400\text{–}1000\text{ d}$ or has saturated!
   - **Gate 1C (Latitude Resolving Power):** Quantify exact $\phi_0$ MAE, bias, and AUC distinguishing northern ($25^\circ\text{S}\text{–}31^\circ\text{S}$) vs southern ($35^\circ\text{S}\text{–}40^\circ\text{S}$) releases for each of Models A, B, and C.
2. **Scrambled-Date & Unpaired-Release Nulls ($N_{\text{null}} \ge 2{,}000$):**
   - (i) $\ge 1{,}000$ scrambled-date nulls (randomly permuting recovery dates across WIO arrival sites),
   - (ii) $\ge 1{,}000$ unpaired-release nulls (pairing drifters released from different latitudes/years).
   - **Gate 2 (Null False-Positive Rate):** Under both null families, the false-positive rate of claiming a statistically significant close-pair co-release excess ($p < 0.05$) must satisfy $\text{FPR}_{0.05} \le 0.07$.
3. **Observer-Clustering Stress Test:**
   - Inject synthetic Blaine-Gibson-like expedition bursts (3–6 finds within $25\text{ km}$ and $6\text{ d}$) on top of diffuse arrivals.
   - **Gate 3:** Model C effort stratification + independent-finder filtering must prevent $>1^\circ$ spurious latitude shift or $>100\text{ d}$ spurious young-clock bias.

---

## 6. Unblinding Protocol

Only after:
1. `FREEZE.md` and all model/control code are committed to git,
2. All pytest regression tests in `tests/` pass,
3. All $\ge 2{,}000$ injections and $\ge 2{,}000$ nulls complete and pass Gates 1–3,

will we run `scripts/unblind_mh370.py` on the published MH370 debris catalog and report exact numbers from all 3 models, including why losing models fail or saturate, followed by `ASSUMPTIONS.md`, `GRIEF.md`, and a clean fresh-clone rerun verification.
