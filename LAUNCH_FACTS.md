# LAUNCH_FACTS.md — MH370 Debris Pair-Dispersion Clock (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-debris-pair-dispersion-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25162818 (Concept DOI: `10.5281/zenodo.25162817`; Record: https://zenodo.org/record/25162818)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 `VERDICT: ACCEPT` (all 4 R1 CLEAN_ROOM referee items resolved, `14/14` pytest passed, fresh-clone diff identical — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).

## Verified R2 Headline Numbers (Bit-for-Bit Reproduced)

### 1. NOAA GDP South Indian Ocean Pair-Dispersion Saturation
- **Dataset:** `3,463` unique NOAA Global Drifter Program (GDP) Indian Ocean drifters (`1,112,359` daily observations, 2005–2024), yielding **`3,880`** simultaneous co-located pairs ($R_0 \le 100\text{ km}$).
- **Saturation Plateau (`540–1,020 d`):** RMS pair separation grows only **`+9.45%`** across `540–1,020 d` (`2,264.54 km` $\to$ `2,478.47 km`), saturating near the South Indian Ocean basin scale while the 10th–90th percentile span reaches `486–3,962 km`.
- **Differential Windage (`DD` vs `UU` vs `DU`):** Mixed-drogue (`DU`) pairs separate `22%–38%` faster than matched drogued (`DD`) pairs at lags `30–720 d`.

### 2. True 50/50 Drifter-Level Out-of-Sample Benchmarks (`results/controls_and_injections.json`)
- **Strict Disjoint Split:** `1,732` train drifters vs `1,731` test drifters (`0` overlap).
- **Start-Latitude Recovery (`25°S–40°S`, $N=2{,}000$ OOS):**
  - **Model C (Effort-Stratified Coastal Thinned Poisson, Winner):** **`MAE = 2.00°`**, `r = 0.847`, **`cov90 = 0.9285`**, `width90 = 8.68°`, `AUC = 0.982` (PASSES strict `[0.80, 0.98]` Gate 1A).
  - **Model A (Empirical GDP, joint):** `MAE = 2.89°`, `r = 0.841`, `cov90 = 0.660` (under-covers OOS); **Model A (R-only):** `MAE = 4.04°`, `r = -0.110`, `AUC = 0.420` (pure noise OOS).
  - **Model B (Richardson-Diffusive):** MH370-regime $\tau$ `MAE = 128.6 d`, `r = 0.285`, `cov90 = 0.9375` (PASSES strict `[0.80, 0.98]`); start-latitude `MAE = 3.89°`, `r = 0.163`, `cov90 = 0.8675`, `AUC = 0.611`.
- **Null Controls ($N=2{,}000$ OOS):** Scrambled-date `FPR(p<0.05) = 0.0050`; Unpaired-release `FPR(p<0.05) = 0.0180` (both PASS `<= 0.07`).
- **Observer-Clustering Stress Test ($N=500$ OOS):** Injecting a 4-item expedition burst drives close-pair false-positive rate (`p < 0.05`) from **`88.4%` (`0.884`) unfiltered $\to$ `0.8%` (`0.008`) filtered**.

### 3. Unblinded MH370 Debris Pairs (`results/unblinded_mh370.json`)
- **Primary Strict Subset (`independent_local`, $n=9$, 36 pairs, mean $t = 740.4\text{ d}$):**
  - `median_R = 2,378 km`, `RMS_R = 2,406 km`.
  - **Close-Pair Coincidence ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$):** **`obs = 2` vs scrambled-date null `2.51 ± 1.05`, `p = 0.8362`** (NULL; `confirmed_almost_certain` $n=8$: `obs = 0`, `p = 1.0000`).
  - **Global Travel-Time Clock:** Model A `553 d [226, 938]`, Model B `700 d [396, 972]`.
  - **Pure Pair-Separation Start Latitude (`25°S–40°S`):** Model A (R-only) `-32.40° [-39.71°, -25.46°]`; Model B `-32.77° [-39.74°, -25.40°]` (flat / uninformative).
  - **Coastal Arrival-Time Start Latitude (Model C, $\tau_{\text{beach}} \in [0, 180]\text{ d}$):** **`-37.35° [-40.00°, -30.97°]`** (jackknife `[-38.11°, -36.46°]`).
- **Expedition Contamination (`all_catalog`, $n=14$, including Blaine Gibson June 2016 Madagascar trip):**
  - Manufactures 6 artificial Madagascar pairs (`0.0–24.5 km`, `0–6 d`), inflating close-pair count to `obs = 8` (`p = 0.1404` at `250 km / 60 d`, `p = 0.0016` at `200 km / 30 d`) and biasing Model A's travel-time clock **`-155 d`** younger (`553.4 d` $\to$ `398.4 d`).
