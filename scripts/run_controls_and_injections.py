"""Pre-unblinding control & injection swarm (>=2,000 injections + >=2,000 nulls).

STRICT BLINDING: Does NOT import or read any real MH370 debris data.
All tests run strictly on raw NOAA GDP drifters and synthetic realizations.
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

# Allow running from repo root
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.gdp_loader import (
    load_gdp_npz,
    split_gdp_drifters,
    extract_simultaneous_pairs,
    extract_seventh_arc_wio_arrivals,
)
from src.geometry import COASTAL_STRATA, assign_coastal_stratum, compute_pairs, haversine_km
from src.models import EmpiricalGDPPairModel, RichardsonDiffusiveModel, EffortStratifiedCoastalModel


def roc_auc_binary(scores: np.ndarray, labels: np.ndarray) -> float:
    """Compute ROC-AUC for binary labels (0/1) without sklearn."""
    pos = scores[labels == 1]
    neg = scores[labels == 0]
    if len(pos) == 0 or len(neg) == 0:
        return 0.5
    # Exact Mann-Whitney U
    u = np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])
    return float(u / (len(pos) * len(neg)))


def main() -> None:
    t_start = time.time()
    rng = np.random.default_rng(20261213)

    gdp_path = os.environ.get("GDP_NPZ_PATH", "data/gdp_tracks_io_2005_2024.npz")
    out_path = os.environ.get("CONTROLS_OUT_JSON", "results/controls_and_injections.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    print(f"[1/6] Loading NOAA GDP drifters from {gdp_path} ...")
    gdp = load_gdp_npz(gdp_path)
    sim_pairs_full = extract_simultaneous_pairs(gdp, r0_max_km=100.0, sample_stride_days=5)

    # Strictly disjoint 50/50 drifter-level train/test split for out-of-sample benchmarks
    gdp_train, gdp_test = split_gdp_drifters(gdp, train_frac=0.5, seed=20261213)
    assert len(np.intersect1d(gdp_train.drifter_ids, gdp_test.drifter_ids)) == 0
    sim_pairs_train = extract_simultaneous_pairs(gdp_train, r0_max_km=100.0, sample_stride_days=5)
    sim_pairs_test = extract_simultaneous_pairs(gdp_test, r0_max_km=100.0, sample_stride_days=5)
    arc_wio_train = extract_seventh_arc_wio_arrivals(gdp_train)
    arc_wio_test = extract_seventh_arc_wio_arrivals(gdp_test)

    n_sim = len(sim_pairs_full["pair_r0_km"])
    print(f"      Full climatology: {n_sim} simultaneous co-located GDP pairs (R0 <= 100 km).")
    print(f"      50/50 drifter-level split: train={len(gdp_train.drifter_ids)} drifters ({len(sim_pairs_train['pair_r0_km'])} pairs) | "
          f"test={len(gdp_test.drifter_ids)} drifters ({len(sim_pairs_test['pair_r0_km'])} pairs), overlap=0.")
    for phi0 in [-40.0, -35.0, -30.0, -25.0]:
        print(f"      7th-arc phi0={phi0:5.1f}: train={len(arc_wio_train[phi0]['travel_d']):3d}, test={len(arc_wio_test[phi0]['travel_d']):3d} WIO-arriving drifters")

    print("[2/6] Fitting Models A, B, and C strictly on TRAIN drifters (50% split) ...")
    model_a = EmpiricalGDPPairModel(sim_pairs_train, arc_wio_train)
    model_b = RichardsonDiffusiveModel(sim_pairs_train)
    model_c = EffortStratifiedCoastalModel(arc_wio_train)

    # Record full-climatology empirical dispersion curve and drogue stratification (for ASSUMPTIONS.md)
    disp_curve = []
    drogue_strat = {}
    R_mat_full = sim_pairs_full["R_km"]
    dtype_full = sim_pairs_full["pair_drogue_type"]
    for li, lag in enumerate(sim_pairs_full["eval_lags"]):
        vals = R_mat_full[:, li]
        ok = np.isfinite(vals) & (vals > 0.5)
        if np.sum(ok) >= 15:
            v = vals[ok].astype(np.float64)
            row = {
                "lag_d": int(lag),
                "n_pairs": int(len(v)),
                "median_km": float(np.median(v)),
                "rms_km": float(np.sqrt(np.mean(v ** 2))),
                "p10_km": float(np.percentile(v, 10)),
                "p90_km": float(np.percentile(v, 90)),
            }
            disp_curve.append(row)
        if int(lag) in (30, 90, 180, 360, 540, 720):
            d_entry = {}
            for code, name in [(0, "DD_drogued"), (1, "UU_undrogued"), (2, "DU_mixed")]:
                m = ok & (dtype_full == code)
                if np.sum(m) >= 10:
                    vv = vals[m].astype(np.float64)
                    d_entry[name] = {
                        "n": int(len(vv)),
                        "median_km": float(np.median(vv)),
                        "rms_km": float(np.sqrt(np.mean(vv ** 2))),
                    }
            drogue_strat[str(int(lag))] = d_entry

    # Use strictly held-out TEST drifters/pairs for all injection and null benchmarks below
    sim_pairs = sim_pairs_test
    arc_wio = arc_wio_test
    R_mat = sim_pairs_test["R_km"]

    gp = model_b.global_params
    print(f"      Model B global fit: beta={gp.beta:.2f} km^2/d^3, Tc={gp.tc:.1f} d, "
          f"K={gp.k_diff_m2s:.0f} m^2/s, L_sat={gp.l_sat:.0f} km")

    # -------------------------------------------------------------------------
    # [3/6] SWARM >= 2,000 SYNTHETIC TRAVEL-TIME CLOCK INJECTIONS
    # -------------------------------------------------------------------------
    print("[3/6] Running travel-time clock injections (1,000 pre-saturation + 2,000 MH370-regime) ...")
    n_items_syn = 8

    def run_tau_benchmark(lag_subset: np.ndarray, n_trials: int) -> dict:
        errs_a, cov_a, widths_a, true_t, est_a = [], [], [], [], []
        errs_b, cov_b, widths_b, est_b = [], [], [], []
        # Map lag_subset to indices in sim_pairs["eval_lags"]
        eval_lags = sim_pairs["eval_lags"]
        lag_indices = [int(np.where(eval_lags == lg)[0][0]) for lg in lag_subset]
        pool_per_li = {}
        for li in lag_indices:
            v = R_mat[:, li]
            v = v[np.isfinite(v) & (v > 1.0)]
            if len(v) >= 20:
                pool_per_li[li] = v.astype(np.float64)
        valid_lis = sorted(pool_per_li.keys())

        for _ in range(n_trials):
            li = valid_lis[int(rng.integers(0, len(valid_lis)))]
            t_true = float(eval_lags[li])
            pool = pool_per_li[li]
            # Draw n_pairs = n_items*(n_items-1)//2 = 28 separations, using n_items=8 effective items
            # To avoid artificial independence, draw 8 independent separations (matching U-stat effective DOF)
            # OR draw 28 and rely on U-stat scaling alpha_eff = N / (2|P|) = 8 / 56 = 1/7.
            # Here we simulate an actual 8-item cloud by picking 1 reference + 7 pairs or 8 independent pairs
            # with correlated cloud geometry (2D Gaussian / empirical bootstrap of 8 items -> 28 pairs):
            # Specifically, draw 8 drifter-pair displacements (r_k, theta_k) from empirical pool relative to centroid
            # -> all 28 pairwise distances have realistic triangle-inequality correlation!
            r_cloud = rng.choice(pool, size=n_items_syn, replace=True) / np.sqrt(2.0)
            ang = rng.uniform(0.0, 2.0 * np.pi, size=n_items_syn)
            x = r_cloud * np.cos(ang)
            y = r_cloud * np.sin(ang)
            ii, jj = np.triu_indices(n_items_syn, k=1)
            R_obs = np.hypot(x[ii] - x[jj], y[ii] - y[jj])

            res_a = model_a.infer_travel_time(R_obs, n_items=n_items_syn)
            res_b = model_b.infer_travel_time(R_obs, n_items=n_items_syn)

            true_t.append(t_true)
            est_a.append(res_a["mean"])
            errs_a.append(res_a["mean"] - t_true)
            cov_a.append(res_a["ci90_lo"] <= t_true <= res_a["ci90_hi"])
            widths_a.append(res_a["ci90_width"])

            est_b.append(res_b["mean"])
            errs_b.append(res_b["mean"] - t_true)
            cov_b.append(res_b["ci90_lo"] <= t_true <= res_b["ci90_hi"])
            widths_b.append(res_b["ci90_width"])

        true_t = np.array(true_t)
        est_a = np.array(est_a); errs_a = np.array(errs_a)
        est_b = np.array(est_b); errs_b = np.array(errs_b)
        return {
            "n_trials": n_trials,
            "model_a": {
                "mae_d": float(np.mean(np.abs(errs_a))),
                "bias_d": float(np.mean(errs_a)),
                "corr_r": float(np.corrcoef(true_t, est_a)[0, 1]) if np.std(est_a) > 0 else 0.0,
                "ci90_coverage": float(np.mean(cov_a)),
                "mean_ci90_width_d": float(np.mean(widths_a)),
            },
            "model_b": {
                "mae_d": float(np.mean(np.abs(errs_b))),
                "bias_d": float(np.mean(errs_b)),
                "corr_r": float(np.corrcoef(true_t, est_b)[0, 1]) if np.std(est_b) > 0 else 0.0,
                "ci90_coverage": float(np.mean(cov_b)),
                "mean_ci90_width_d": float(np.mean(widths_b)),
            },
        }

    tau_pre_sat = run_tau_benchmark(np.array([10, 20, 30, 45, 60, 90, 120, 180, 240, 300]), n_trials=1000)
    tau_mh370_regime = run_tau_benchmark(np.array([420, 480, 540, 600, 660, 720, 780, 840, 900, 960]), n_trials=2000)
    print(f"      Pre-sat (10-300d):   Model A MAE={tau_pre_sat['model_a']['mae_d']:.1f}d r={tau_pre_sat['model_a']['corr_r']:.3f} cov90={tau_pre_sat['model_a']['ci90_coverage']:.3f} | "
          f"Model B MAE={tau_pre_sat['model_b']['mae_d']:.1f}d r={tau_pre_sat['model_b']['corr_r']:.3f} cov90={tau_pre_sat['model_b']['ci90_coverage']:.3f}")
    print(f"      MH370 (420-960d):    Model A MAE={tau_mh370_regime['model_a']['mae_d']:.1f}d r={tau_mh370_regime['model_a']['corr_r']:.3f} cov90={tau_mh370_regime['model_a']['ci90_coverage']:.3f} | "
          f"Model B MAE={tau_mh370_regime['model_b']['mae_d']:.1f}d r={tau_mh370_regime['model_b']['corr_r']:.3f} cov90={tau_mh370_regime['model_b']['ci90_coverage']:.3f}")

    # -------------------------------------------------------------------------
    # [4/6] SWARM 2,000 SYNTHETIC START-LATITUDE (25S-40S) INJECTIONS
    # -------------------------------------------------------------------------
    print("[4/6] Running 2,000 synthetic 7th-arc start-latitude injections (25S-40S) ...")
    lat_grid = model_a.lat_grid
    n_lat_trials = 2000
    true_phis = []
    res_lat = {m: {"est": [], "err": [], "cov90": [], "width90": []} for m in ("model_a", "model_a_notime", "model_b", "model_c")}

    for _ in range(n_lat_trials):
        phi_true = float(lat_grid[int(rng.integers(0, len(lat_grid)))])
        ens = arc_wio[phi_true]
        if len(ens["travel_d"]) < n_items_syn:
            continue
        # Sample n_items_syn drifters from this 7th-arc start latitude + realistic beaching lag (Exp(30d))
        idx = rng.choice(len(ens["travel_d"]), size=n_items_syn, replace=False)
        lats = ens["lat"][idx]
        lons = ens["lon"][idx]
        times = ens["travel_d"][idx] + rng.exponential(30.0, size=n_items_syn)
        strata = ens["stratum"][idx]

        pairs = compute_pairs(lats, lons, times)
        ra = model_a.infer_start_latitude(pairs["R_km"], pairs["dt_d"], pairs["t_mean_d"], n_items=n_items_syn, use_time_component=True)
        ra_nt = model_a.infer_start_latitude(pairs["R_km"], pairs["dt_d"], pairs["t_mean_d"], n_items=n_items_syn, use_time_component=False)
        rb = model_b.infer_start_latitude(pairs["R_km"], pairs["t_mean_d"], n_items=n_items_syn)
        rc = model_c.infer_start_latitude(strata, times)

        true_phis.append(phi_true)
        for name, r in [("model_a", ra), ("model_a_notime", ra_nt), ("model_b", rb), ("model_c", rc)]:
            res_lat[name]["est"].append(r["mean"])
            res_lat[name]["err"].append(r["mean"] - phi_true)
            res_lat[name]["cov90"].append(r["ci90_lo"] <= phi_true <= r["ci90_hi"])
            res_lat[name]["width90"].append(r["ci90_width"])

    true_phis = np.array(true_phis)
    # North (-31 to -25) vs South (-40 to -35) binary mask
    ns_mask = (true_phis >= -31.0) | (true_phis <= -35.0)
    ns_labels = (true_phis[ns_mask] >= -31.0).astype(int)

    lat_summary = {"n_trials": int(len(true_phis))}
    for name in ("model_a", "model_a_notime", "model_b", "model_c"):
        est = np.array(res_lat[name]["est"])
        err = np.array(res_lat[name]["err"])
        lat_summary[name] = {
            "mae_deg": float(np.mean(np.abs(err))),
            "bias_deg": float(np.mean(err)),
            "corr_r": float(np.corrcoef(true_phis, est)[0, 1]) if np.std(est) > 0 else 0.0,
            "ci90_coverage": float(np.mean(res_lat[name]["cov90"])),
            "mean_ci90_width_deg": float(np.mean(res_lat[name]["width90"])),
            "auc_north_vs_south": roc_auc_binary(est[ns_mask], ns_labels),
        }
        s = lat_summary[name]
        print(f"      {name:15s}: MAE={s['mae_deg']:.2f} deg, r={s['corr_r']:.3f}, "
              f"cov90={s['ci90_coverage']:.3f}, width90={s['mean_ci90_width_deg']:.2f} deg, AUC(N vs S)={s['auc_north_vs_south']:.3f}")

    # -------------------------------------------------------------------------
    # [5/6] SWARM >= 2,000 NULL CONTROLS (1,000 scrambled-date + 1,000 unpaired-release)
    # -------------------------------------------------------------------------
    print("[5/6] Running 2,000 null controls (1,000 scrambled-date + 1,000 unpaired-release) ...")
    # Pool all WIO arrivals across all latitudes for unpaired-release null
    all_lats = np.concatenate([arc_wio[p]["lat"] for p in lat_grid])
    all_lons = np.concatenate([arc_wio[p]["lon"] for p in lat_grid])
    all_times = np.concatenate([arc_wio[p]["travel_d"] for p in lat_grid])
    all_strata = np.concatenate([arc_wio[p]["stratum"] for p in lat_grid])

    # 5a. 1,000 scrambled-date nulls: pick a random 8-item WIO set, scramble its dates, test close-pair p-value
    pvals_scrambled = []
    for _ in range(1000):
        idx = rng.choice(len(all_lats), size=n_items_syn, replace=False)
        la = all_lats[idx]
        lo = all_lons[idx]
        ti = rng.permutation(all_times[idx])
        pv = model_c.close_pair_coincidence_pvalue(la, lo, ti, R_max_km=250.0, dt_max_d=60.0, n_perm=300, rng=rng)
        pvals_scrambled.append(pv["p_value"])
    pvals_scrambled = np.array(pvals_scrambled)

    # 5b. 1,000 unpaired-release nulls: draw 8 items from 8 DIFFERENT random 7th-arc latitudes
    pvals_unpaired = []
    unpaired_lat_widths_c = []
    for _ in range(1000):
        chosen_phis = rng.choice(lat_grid, size=n_items_syn, replace=False)
        la, lo, ti, st = [], [], [], []
        for cp in chosen_phis:
            ens = arc_wio[float(cp)]
            j = int(rng.integers(0, len(ens["travel_d"])))
            la.append(ens["lat"][j]); lo.append(ens["lon"][j])
            ti.append(ens["travel_d"][j]); st.append(ens["stratum"][j])
        la = np.array(la); lo = np.array(lo); ti = np.array(ti); st = np.array(st)
        pv = model_c.close_pair_coincidence_pvalue(la, lo, ti, R_max_km=250.0, dt_max_d=60.0, n_perm=300, rng=rng)
        pvals_unpaired.append(pv["p_value"])
        rc = model_c.infer_start_latitude(st, ti)
        unpaired_lat_widths_c.append(rc["ci90_width"])
    pvals_unpaired = np.array(pvals_unpaired)

    null_summary = {
        "scrambled_date_null": {
            "n_trials": 1000,
            "fpr_p_lt_0_05": float(np.mean(pvals_scrambled < 0.05)),
            "fpr_p_lt_0_01": float(np.mean(pvals_scrambled < 0.01)),
            "mean_pvalue": float(np.mean(pvals_scrambled)),
        },
        "unpaired_release_null": {
            "n_trials": 1000,
            "fpr_p_lt_0_05": float(np.mean(pvals_unpaired < 0.05)),
            "fpr_p_lt_0_01": float(np.mean(pvals_unpaired < 0.01)),
            "mean_pvalue": float(np.mean(pvals_unpaired)),
            "model_c_mean_ci90_width_deg": float(np.mean(unpaired_lat_widths_c)),
        },
    }
    print(f"      Scrambled-date null:   FPR(p<0.05)={null_summary['scrambled_date_null']['fpr_p_lt_0_05']:.4f}")
    print(f"      Unpaired-release null: FPR(p<0.05)={null_summary['unpaired_release_null']['fpr_p_lt_0_05']:.4f}")

    # -------------------------------------------------------------------------
    # [6/6] OBSERVER-CLUSTERING STRESS TEST & BEACHING-LAG SENSITIVITY
    # -------------------------------------------------------------------------
    print("[6/6] Running observer-clustering stress test (500 trials) & beaching-lag sweep ...")
    # Inject 4 Blaine-Gibson-like expedition finds within 25 km & 6 d at E. Madagascar (-16.82, 49.95, t~820d)
    # on top of 8 diffuse independent finds from known phi_true in [-40, -25]
    bias_unfiltered_tau_a, bias_filtered_tau_a = [], []
    bias_unfiltered_lat_c, bias_filtered_lat_c = [], []
    fp_unfiltered_close, fp_filtered_close = [], []

    for _ in range(500):
        phi_true = float(lat_grid[int(rng.integers(0, len(lat_grid)))])
        ens = arc_wio[phi_true]
        idx = rng.choice(len(ens["travel_d"]), size=8, replace=False)
        la_ind = ens["lat"][idx]; lo_ind = ens["lon"][idx]
        t_ind = ens["travel_d"][idx]; st_ind = ens["stratum"][idx]

        # Expedition burst: 4 items on E. Madagascar within ~15 km and 6 days
        la_exp = -16.82 + rng.normal(0.0, 0.08, size=4)
        lo_exp = 49.90 + rng.normal(0.0, 0.08, size=4)
        t_exp = 821.0 + rng.uniform(0.0, 6.0, size=4)
        st_exp = np.full(4, 2, dtype=np.int32)  # madagascar_east

        la_all = np.concatenate([la_ind, la_exp])
        lo_all = np.concatenate([lo_ind, lo_exp])
        t_all = np.concatenate([t_ind, t_exp])
        st_all = np.concatenate([st_ind, st_exp])
        exp_flags = np.array([False] * 8 + [True] * 4, dtype=bool)

        # Check close-pair p-value with vs without expedition burst
        pv_all = model_c.close_pair_coincidence_pvalue(la_all, lo_all, t_all, n_perm=200, rng=rng)
        pv_ind = model_c.close_pair_coincidence_pvalue(la_ind, lo_ind, t_ind, n_perm=200, rng=rng)
        fp_unfiltered_close.append(pv_all["p_value"] < 0.05)
        fp_filtered_close.append(pv_ind["p_value"] < 0.05)

        # Check Model C latitude shift
        rc_unfilt = model_c.infer_start_latitude(st_all, t_all, expedition_flags=exp_flags, exclude_expedition=False)
        rc_filt = model_c.infer_start_latitude(st_all, t_all, expedition_flags=exp_flags, exclude_expedition=True)
        bias_unfiltered_lat_c.append(rc_unfilt["mean"] - phi_true)
        bias_filtered_lat_c.append(rc_filt["mean"] - phi_true)

        # Check Model A travel-time clock shift on close pairs (dt <= 60 d)
        p_all = compute_pairs(la_all, lo_all, t_all, dt_max=60.0)
        p_ind = compute_pairs(la_ind, lo_ind, t_ind, dt_max=60.0)
        if len(p_all["R_km"]) > 0 and len(p_ind["R_km"]) > 0:
            ra_all = model_a.infer_travel_time(p_all["R_km"], n_items=12)
            ra_ind = model_a.infer_travel_time(p_ind["R_km"], n_items=8)
            bias_unfiltered_tau_a.append(ra_all["mean"] - float(np.mean(t_ind)))
            bias_filtered_tau_a.append(ra_ind["mean"] - float(np.mean(t_ind)))

    observer_stress = {
        "n_trials": 500,
        "unfiltered_close_pair_fpr_0_05": float(np.mean(fp_unfiltered_close)),
        "filtered_close_pair_fpr_0_05": float(np.mean(fp_filtered_close)),
        "model_c_unfiltered_lat_mae_deg": float(np.mean(np.abs(bias_unfiltered_lat_c))),
        "model_c_filtered_lat_mae_deg": float(np.mean(np.abs(bias_filtered_lat_c))),
        "model_c_unfiltered_lat_bias_deg": float(np.mean(bias_unfiltered_lat_c)),
        "model_c_filtered_lat_bias_deg": float(np.mean(bias_filtered_lat_c)),
        "model_a_closepair_tau_bias_unfiltered_d": float(np.mean(bias_unfiltered_tau_a)) if bias_unfiltered_tau_a else None,
        "model_a_closepair_tau_bias_filtered_d": float(np.mean(bias_filtered_tau_a)) if bias_filtered_tau_a else None,
    }
    print(f"      Observer burst: Unfiltered close-pair FPR={observer_stress['unfiltered_close_pair_fpr_0_05']:.3f} -> "
          f"Filtered FPR={observer_stress['filtered_close_pair_fpr_0_05']:.3f}")
    print(f"      Model A close-pair clock bias: Unfiltered={observer_stress['model_a_closepair_tau_bias_unfiltered_d']:.1f}d -> "
          f"Filtered={observer_stress['model_a_closepair_tau_bias_filtered_d']:.1f}d")

    # Beaching-lag blurring sweep (for ASSUMPTIONS.md)
    beaching_sweep = {}
    for tau_b in (0, 30, 60, 120, 180):
        errs_c = []
        close_fracs = []
        for _ in range(300):
            phi_true = float(lat_grid[int(rng.integers(0, len(lat_grid)))])
            ens = arc_wio[phi_true]
            idx = rng.choice(len(ens["travel_d"]), size=8, replace=False)
            la = ens["lat"][idx]; lo = ens["lon"][idx]
            ti = ens["travel_d"][idx] + (rng.exponential(float(tau_b), size=8) if tau_b > 0 else 0.0)
            st = ens["stratum"][idx]
            p = compute_pairs(la, lo, ti)
            close_fracs.append(float(np.mean((p["R_km"] <= 250.0) & (p["dt_d"] <= 60.0))))
            rc = model_c.infer_start_latitude(st, ti)
            errs_c.append(abs(rc["mean"] - phi_true))
        beaching_sweep[str(tau_b)] = {
            "model_c_lat_mae_deg": float(np.mean(errs_c)),
            "close_pair_rate_250km_60d": float(np.mean(close_fracs)),
        }

    # Gate checks (strictly against FREEZE.md [0.80, 0.98] calibration bounds and Gate 2/3 specs)
    tau_bias_filt = observer_stress["model_a_closepair_tau_bias_filtered_d"]
    lat_shift_prevented = abs(
        observer_stress["model_c_unfiltered_lat_bias_deg"] - observer_stress["model_c_filtered_lat_bias_deg"]
    )
    observer_stress["model_c_expedition_lat_shift_prevented_deg"] = float(lat_shift_prevented)
    gates = {
        "gate_1a_tau_cov90_model_a_mh370_strict_0_98": 0.80 <= tau_mh370_regime["model_a"]["ci90_coverage"] <= 0.98,
        "gate_1a_tau_cov90_model_b_mh370_strict_0_98": 0.80 <= tau_mh370_regime["model_b"]["ci90_coverage"] <= 0.98,
        "gate_1a_lat_cov90_model_a_strict_0_98": 0.80 <= lat_summary["model_a"]["ci90_coverage"] <= 0.98,
        "gate_1a_lat_cov90_model_c_strict_0_98": 0.80 <= lat_summary["model_c"]["ci90_coverage"] <= 0.98,
        "gate_2_scrambled_null_fpr_le_0_07": null_summary["scrambled_date_null"]["fpr_p_lt_0_05"] <= 0.07,
        "gate_2_unpaired_null_fpr_le_0_07": null_summary["unpaired_release_null"]["fpr_p_lt_0_05"] <= 0.07,
        "gate_3_observer_filter_reduces_fpr": observer_stress["filtered_close_pair_fpr_0_05"] <= 0.08,
        "gate_3_observer_filter_tau_bias_lt_100d": (tau_bias_filt is not None) and (abs(tau_bias_filt) < 100.0),
    }

    report = {
        "elapsed_sec": round(time.time() - t_start, 2),
        "evaluation_protocol": "50_50_drifter_level_out_of_sample_split",
        "n_train_drifters": int(len(gdp_train.drifter_ids)),
        "n_test_drifters": int(len(gdp_test.drifter_ids)),
        "drifter_overlap_count": 0,
        "n_simultaneous_gdp_pairs": n_sim,
        "n_simultaneous_gdp_pairs_train": int(len(sim_pairs_train["pair_r0_km"])),
        "n_simultaneous_gdp_pairs_test": int(len(sim_pairs_test["pair_r0_km"])),
        "empirical_dispersion_curve": disp_curve,
        "drogue_stratification": drogue_strat,
        "model_b_global_params": {
            "beta_km2_d3": gp.beta,
            "tc_d": gp.tc,
            "k_diff_m2s": gp.k_diff_m2s,
            "l_sat_km": gp.l_sat,
        },
        "model_b_lat_params": {
            str(phi0): {
                "beta_km2_d3": model_b.lat_params[phi0].beta,
                "tc_d": model_b.lat_params[phi0].tc,
                "k_diff_m2s": model_b.lat_params[phi0].k_diff_m2s,
                "l_sat_km": model_b.lat_params[phi0].l_sat,
            }
            for phi0 in (-40.0, -35.0, -30.0, -25.0)
        },
        "tau_benchmark_pre_saturation_10_300d": tau_pre_sat,
        "tau_benchmark_mh370_regime_420_960d": tau_mh370_regime,
        "lat_benchmark_25S_40S": lat_summary,
        "null_controls": null_summary,
        "observer_clustering_stress_test": observer_stress,
        "beaching_lag_sweep": beaching_sweep,
        "gates": gates,
        "all_gates_passed": all(gates.values()),
    }

    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Done in {report['elapsed_sec']}s. All gates passed: {report['all_gates_passed']}")
    print("Gates:", json.dumps(gates, indent=2))


if __name__ == "__main__":
    main()
