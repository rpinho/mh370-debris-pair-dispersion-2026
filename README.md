# MH370 Debris Pair-Dispersion Clock & Observer-Clustering Audit (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25162818.svg)](https://doi.org/10.5281/zenodo.25162818)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A blind, pre-registered, three-model test of whether pairwise space-time separations among Malaysia Airlines Flight 370 (MH370) Western Indian Ocean debris recoveries act as a relative-dispersion clock or independently constrain 7th-arc crash latitude, calibrated against **3,880 simultaneous NOAA Global Drifter Program (GDP) drifter pairs** (2005–2024) and validated on a **strictly disjoint 50/50 drifter-level out-of-sample split**.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R2 **`VERDICT: ACCEPT`** (all four R1 CLEAN_ROOM referee items resolved, `14/14` pytest regression tests passed, fresh-clone diff identical — see [`REFEREE_R1.md`](REFEREE_R1.md) and [`REFEREE_R2.md`](REFEREE_R2.md)).

---

## Headline Scientific Findings

1. **South Indian Ocean Pair Dispersion Saturates Before MH370 Recovery Timescales:**
   Across `3,880` simultaneous co-located NOAA GDP drifter pairs ($R_0 \le 100\text{ km}$ from `3,463` drifters / `1,112,359` daily observations), RMS pair separation grows only **`+9.45%`** across `540–1,020 d` (`2,264.54 km` $\to$ `2,478.47 km`), saturating near the South Indian Ocean basin scale with a 10th–90th percentile spread of `486–3,962 km`.
2. **No Statistically Significant Close-Pair Clustering Among Independent MH370 Debris Finds:**
   In the primary expedition-filtered subset (`independent_local`, $n = 9$, 36 unordered pairs, mean recovery time `740.4 d`), `median_R = 2,378 km`, `RMS_R = 2,406 km`, and close-pair coincidences ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$) are **`obs = 2` vs scrambled-date null `2.51 ± 1.05`, `p = 0.8362`** (NULL; `confirmed_almost_certain` $n = 8$: `obs = 0`, `p = 1.0000`).
3. **Apparent Clustering Is Manufactured by Targeted Expedition Effort (Blaine Gibson June 2016 Madagascar Trip):**
   Including expedition-collected finds (`all_catalog`, $n = 14$) introduces 6 artificial Madagascar pairs at `0.0–24.5 km` and `0–6 d`, biasing Model A's travel-time clock **`-155 d`** younger (`553.4 d` $\to$ `398.4 d`). In out-of-sample synthetic stress tests ($N = 500$), an unmodeled 4-item expedition burst drives close-pair false-positive rates (`p < 0.05`) from **`88.4%` (`0.884`) unfiltered $\to$ `0.8%` (`0.008`) filtered**.
4. **Pure Pair Separation Carries Essentially Zero 7th-Arc Latitude Information; Coastal Arrival Time + Effort Does:**
   On the strictly disjoint 50/50 drifter-level out-of-sample split (`1,732` train vs `1,731` test drifters, `0` overlap):
   - **Model C (Effort-Stratified Coastal Thinned Poisson, Winner):** **`MAE = 2.00°`**, `r = 0.847`, **`cov90 = 0.9285`**, `width90 = 8.68°`, `AUC = 0.982` (PASSES strict `[0.80, 0.98]` Gate 1A). Unblinded MH370 `independent_local` estimate ($\tau_{\text{beach}} \in [0, 180]\text{ d}$): **`-37.35° [-40.00°, -30.97°]`** (jackknife `[-38.11°, -36.46°]`).
   - **Pure Pair-Separation Models:** Model A (`R-only`) collapses to pure noise OOS (`MAE = 4.04°`, `r = -0.110`, `AUC = 0.420`; unblinded `-32.40° [-39.71°, -25.46°]`), and Model B (Richardson-Diffusive) has weak OOS latitude skill (`MAE = 3.89°`, `r = 0.163`, `cov90 = 0.8675`, `AUC = 0.611`; unblinded `-32.77° [-39.74°, -25.40°]`).

---

## Summary Tables

### Out-of-Sample Benchmark (`results/controls_and_injections.json`, 50/50 Drifter Split)

| Benchmark / Model | Metric | Result | Gate Status |
|---|---|---|---|
| **Pre-saturation $\tau$ (`10–300 d`, $N=1{,}000$)** | Model A / Model B | `MAE=100.1 d, r=0.907, cov90=0.940` / `MAE=99.7 d, r=0.895, cov90=0.851` | PASS |
| **MH370-regime $\tau$ (`420–960 d`, $N=2{,}000$)** | Model B / Model A | `MAE=128.6 d, r=0.285, cov90=0.938` / `MAE=121.3 d, r=0.303, cov90=0.993` | Model B PASS; Model A conservative over-coverage |
| **Start latitude (`25°S–40°S`, $N=2{,}000$)** | **Model C (Winner)** | **`MAE=2.00°, r=0.847, cov90=0.9285, AUC=0.982`** | **PASS** (`[0.80, 0.98]`) |
| **Start latitude (`25°S–40°S`, $N=2{,}000$)** | Model A (joint) / Model A (`R-only`) | `MAE=2.89°, cov90=0.660` / `MAE=4.04°, r=-0.110, AUC=0.420` | Model A fails OOS calibration |
| **Nulls ($N=2{,}000$)** | Scrambled-date / Unpaired-release | `FPR(p<0.05) = 0.0050` / `0.0180` | PASS (`<= 0.07`) |
| **Observer burst ($N=500$)** | Unfiltered $\to$ Filtered close-pair FPR | **`88.4%` (`0.884`) $\to$ `0.8%` (`0.008`)** | PASS |

### Unblinded MH370 Results (`results/unblinded_mh370.json`)

| Subset | $n$ | Median $R$ / RMS $R$ | Close Pairs ($R \le 250\text{ km}, \Delta t \le 60\text{ d}$) | Model A $\tau$ | Model B $\tau$ | Model C $\phi_0$ (`25°S–40°S`) |
|---|---:|---|---|---|---|---|
| **`independent_local` (Primary)** | 9 | `2,378 / 2,406 km` | **`2` vs `2.51 ± 1.05` (`p = 0.8362`)** | `553 d [226, 938]` | `700 d [396, 972]` | **`-37.35° [-40.00°, -30.97°]`** |
| `confirmed_almost_certain` | 8 | `2,274 / 2,421 km` | `0` vs `0.78 ± 0.62` (`p = 1.0000`) | `614 d [247, 958]` | `698 d [388, 972]` | `-36.72° [-40.00°, -30.35°]` |
| `all_catalog` (with Blaine Gibson) | 14 | `1,747 / 2,010 km` | `8` vs `5.68 ± 1.64` (`p = 0.1404`) | `398 d [180, 640]` (`-155 d` bias) | `602 d [325, 932]` | `-38.53° [-40.00°, -36.37°]` |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for five explicit assumption audits with concrete counterexamples and [`GRIEF.md`](GRIEF.md) for the full adversarial referee self-critique:
- **Beaching & discovery lag:** Model C marginalizes over $\tau_{\text{beach}} \in [0, 180]\text{ d}$, yielding `-37.35° [-40.00°, -30.97°]`, whereas unmodeled pre-Réunion discovery lag (>180 d) would shift the inferred latitude further north into `32°S–35°S`.
- **Single-particle algebraic identity:** As identified in R1 and verified in R2 (`test_model_c_single_particle_algebraic_equivalence`), Model C's latitude inference is an exact single-particle thinned inhomogeneous Poisson log-likelihood; pairwise clustering is tested separately via `close_pair_coincidence_pvalue()`.
- **Power & windage:** With $N = 9$ independent finds and `22%–38%` differential windage across drogue classes, pair separation cannot distinguish crash latitudes along the 7th arc.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # 5 explicit assumptions with numerical counterexamples
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Immutable pre-registration (untouched since commit 830ad4b)
├── GRIEF.md                        # Adversarial referee self-critique & R1->R2 disclosures
├── LAUNCH_FACTS.md                 # Verified R2 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (MINOR REVISION)
├── REFEREE_R2.md                   # Blind CLEAN_ROOM R2 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Chronological lane checklist & verification log
├── results/
│   ├── controls_and_injections.json
│   └── unblinded_mh370.json
├── scripts/
│   ├── run_controls_and_injections.py
│   └── unblind_mh370.py
├── src/
│   ├── __init__.py
│   ├── debris_catalog.py           # Public MH370 debris catalog & expedition filter
│   ├── gdp_loader.py               # NOAA GDP drifter loader & 50/50 drifter-level split
│   ├── geometry.py                 # Haversine, 7th-arc curve, coastal strata, U-stat scaling
│   └── models.py                   # Models A, B, and C + close-pair permutation test
└── tests/
    └── test_pair_dispersion.py     # 14 permanent pytest regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.11`, `numpy`, `scipy`, and `pytest`.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run permanent unit & regression test suite (14 tests, runs standalone without raw GDP cache)
python -m pytest -v
```

To re-run the full NOAA GDP drifter scripts (`scripts/run_controls_and_injections.py` and `scripts/unblind_mh370.py`), download the public Indian Ocean 6-hourly/daily trajectories (2005–2024) from the [NOAA AOML Global Drifter Program](https://www.aoml.noaa.gov/phod/gdp/) into `data/gdp_tracks_io_2005_2024.npz` (or set `GDP_NPZ_PATH=/path/to/gdp_tracks_io_2005_2024.npz`) and run:

```bash
# 2. Reproduce 50/50 out-of-sample controls & injections
python scripts/run_controls_and_injections.py

# 3. Reproduce unblinded MH370 debris results
python scripts/unblind_mh370.py
```

---

## Primary Data Sources & Credit

- NOAA Atlantic Oceanographic and Meteorological Laboratory (AOML) Global Drifter Program (GDP) — Indian Ocean drifter trajectories (2005–2024).
- Malaysian Ministry of Transport (MOT) / ATSB public MH370 debris recovery records (2015–2017).

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_pair_dispersion,
  author       = {Pinho, Ricardo},
  title        = {{Blind Clean-Room Test of MH370 Debris Pair-Dispersion Clock and Observer-Clustering Bias in the South Indian Ocean}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25162818},
  url          = {https://doi.org/10.5281/zenodo.25162818}
}
```
