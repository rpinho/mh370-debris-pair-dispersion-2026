"""Unblinded MH370 debris pair-dispersion clock analysis across Models A, B, and C.

Executed ONLY after FREEZE.md commit and all >=2,000 injection + >=2,000 null gates passed.
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.debris_catalog import load_debris_subset
from src.gdp_loader import load_gdp_npz, extract_simultaneous_pairs, extract_seventh_arc_wio_arrivals
from src.geometry import compute_pairs
from src.models import EmpiricalGDPPairModel, RichardsonDiffusiveModel, EffortStratifiedCoastalModel


def _strip_arrays(d: dict) -> dict:
    return {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in d.items()}


def analyze_subset(
    name: str,
    model_a: EmpiricalGDPPairModel,
    model_b: RichardsonDiffusiveModel,
    model_c: EffortStratifiedCoastalModel,
    rng: np.random.Generator,
) -> dict:
    sub = load_debris_subset(name)
    n = len(sub["times_d"])
    p_all = compute_pairs(sub["lats"], sub["lons"], sub["times_d"])
    p_60 = compute_pairs(sub["lats"], sub["lons"], sub["times_d"], dt_max=60.0)
    p_30 = compute_pairs(sub["lats"], sub["lons"], sub["times_d"], dt_max=30.0)

    # List the closest pairs (R <= 300 km and dt <= 120 d)
    close_list = []
    for k in range(len(p_all["R_km"])):
        if p_all["R_km"][k] <= 300.0 and p_all["dt_d"][k] <= 120.0:
            i, j = int(p_all["i"][k]), int(p_all["j"][k])
            close_list.append({
                "pair": f"{sub['item_ids'][i]} ({sub['locations'][i]}) <-> {sub['item_ids'][j]} ({sub['locations'][j]})",
                "R_km": round(float(p_all["R_km"][k]), 1),
                "dt_d": round(float(p_all["dt_d"][k]), 1),
                "t_mean_d": round(float(p_all["t_mean_d"][k]), 1),
                "either_expedition": bool(sub["expedition"][i] or sub["expedition"][j]),
            })

    # Travel-time clock inference (all pairs vs close-in-time pairs dt <= 60 d)
    tau_a_all = model_a.infer_travel_time(p_all["R_km"], n_items=n)
    tau_b_all = model_b.infer_travel_time(p_all["R_km"], n_items=n)
    tau_a_60 = model_a.infer_travel_time(p_60["R_km"], n_items=n) if len(p_60["R_km"]) > 0 else None
    tau_b_60 = model_b.infer_travel_time(p_60["R_km"], n_items=n) if len(p_60["R_km"]) > 0 else None

    # Start-latitude inference (25S-40S) across all 3 models
    lat_a = model_a.infer_start_latitude(p_all["R_km"], p_all["dt_d"], p_all["t_mean_d"], n_items=n, use_time_component=True)
    lat_a_notime = model_a.infer_start_latitude(p_all["R_km"], p_all["dt_d"], p_all["t_mean_d"], n_items=n, use_time_component=False)
    lat_b = model_b.infer_start_latitude(p_all["R_km"], p_all["t_mean_d"], n_items=n)
    lat_c = model_c.infer_start_latitude(sub["strata"], sub["times_d"], expedition_flags=sub["expedition"], exclude_expedition=(name == "independent_local"))

    # Close-pair coincidence permutation test (R <= 250 km, dt <= 60 d)
    coinc_250_60 = model_c.close_pair_coincidence_pvalue(
        sub["lats"], sub["lons"], sub["times_d"], R_max_km=250.0, dt_max_d=60.0, n_perm=5000, rng=rng
    )
    coinc_200_30 = model_c.close_pair_coincidence_pvalue(
        sub["lats"], sub["lons"], sub["times_d"], R_max_km=200.0, dt_max_d=30.0, n_perm=5000, rng=rng
    )

    # Leave-one-item-out jackknife for Model A and Model C latitude estimates
    jack_a, jack_c = [], []
    for drop_idx in range(n):
        keep = np.arange(n) != drop_idx
        pk = compute_pairs(sub["lats"][keep], sub["lons"][keep], sub["times_d"][keep])
        ra = model_a.infer_start_latitude(pk["R_km"], pk["dt_d"], pk["t_mean_d"], n_items=n - 1, use_time_component=True)
        rc = model_c.infer_start_latitude(sub["strata"][keep], sub["times_d"][keep], expedition_flags=sub["expedition"][keep], exclude_expedition=(name == "independent_local"))
        jack_a.append(ra["mean"])
        jack_c.append(rc["mean"])

    return {
        "subset": name,
        "n_items": n,
        "n_pairs_all": int(len(p_all["R_km"])),
        "n_pairs_dt60": int(len(p_60["R_km"])),
        "n_pairs_dt30": int(len(p_30["R_km"])),
        "median_R_all_km": float(np.median(p_all["R_km"])),
        "rms_R_all_km": float(np.sqrt(np.mean(p_all["R_km"] ** 2))),
        "median_R_dt60_km": float(np.median(p_60["R_km"])) if len(p_60["R_km"]) > 0 else None,
        "mean_observed_t_d": float(np.mean(sub["times_d"])),
        "close_pairs_300km_120d": close_list,
        "close_pair_coincidence_250km_60d": coinc_250_60,
        "close_pair_coincidence_200km_30d": coinc_200_30,
        "travel_time_clock": {
            "model_a_all_pairs": {k: v for k, v in tau_a_all.items() if k not in ("tau_grid", "log_lik")},
            "model_b_all_pairs": {k: v for k, v in tau_b_all.items() if k not in ("tau_grid", "log_lik")},
            "model_a_dt60_pairs": {k: v for k, v in tau_a_60.items() if k not in ("tau_grid", "log_lik")} if tau_a_60 else None,
            "model_b_dt60_pairs": {k: v for k, v in tau_b_60.items() if k not in ("tau_grid", "log_lik")} if tau_b_60 else None,
        },
        "start_latitude_25S_40S": {
            "model_a_joint": {k: v for k, v in lat_a.items() if k not in ("lat_grid", "log_lik")},
            "model_a_R_only": {k: v for k, v in lat_a_notime.items() if k not in ("lat_grid", "log_lik")},
            "model_b_richardson": {k: v for k, v in lat_b.items() if k not in ("lat_grid", "log_lik")},
            "model_c_effort_coastal": {k: v for k, v in lat_c.items() if k not in ("lat_grid", "log_lik")},
            "jackknife_model_a_range": [round(float(min(jack_a)), 2), round(float(max(jack_a)), 2)],
            "jackknife_model_c_range": [round(float(min(jack_c)), 2), round(float(max(jack_c)), 2)],
        },
    }


def main() -> None:
    rng = np.random.default_rng(20261213)
    gdp_path = os.environ.get("GDP_NPZ_PATH", "data/gdp_tracks_io_2005_2024.npz")
    out_path = os.environ.get("UNBLIND_OUT_JSON", "results/unblinded_mh370.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    gdp = load_gdp_npz(gdp_path)
    sim_pairs = extract_simultaneous_pairs(gdp, r0_max_km=100.0, sample_stride_days=5)
    arc_wio = extract_seventh_arc_wio_arrivals(gdp)

    model_a = EmpiricalGDPPairModel(sim_pairs, arc_wio)
    model_b = RichardsonDiffusiveModel(sim_pairs)
    model_c = EffortStratifiedCoastalModel(arc_wio)

    results = {}
    for subset_name in ("independent_local", "confirmed_almost_certain", "all_catalog"):
        res = analyze_subset(subset_name, model_a, model_b, model_c, rng)
        results[subset_name] = res
        print(f"\n=== UNBLINDED SUBSET: {subset_name} (n={res['n_items']}, mean_t={res['mean_observed_t_d']:.1f}d) ===")
        print(f"  All pairs (n={res['n_pairs_all']}): med_R={res['median_R_all_km']:.0f} km, rms_R={res['rms_R_all_km']:.0f} km")
        print(f"  Close pairs (dt<=60d, n={res['n_pairs_dt60']}): med_R={res['median_R_dt60_km']:.0f} km")
        c250 = res["close_pair_coincidence_250km_60d"]
        print(f"  Coincidence (R<=250km, dt<=60d): obs={c250['obs_count']:.0f}, null={c250['null_mean']:.2f}±{c250['null_std']:.2f}, p={c250['p_value']:.4f}")
        ta = res["travel_time_clock"]["model_a_all_pairs"]
        tb = res["travel_time_clock"]["model_b_all_pairs"]
        ta60 = res["travel_time_clock"]["model_a_dt60_pairs"]
        print(f"  Clock (all pairs):  Model A={ta['mean']:.0f}d [{ta['ci90_lo']:.0f}, {ta['ci90_hi']:.0f}] | Model B={tb['mean']:.0f}d [{tb['ci90_lo']:.0f}, {tb['ci90_hi']:.0f}]")
        if ta60:
            print(f"  Clock (dt<=60d):    Model A={ta60['mean']:.0f}d [{ta60['ci90_lo']:.0f}, {ta60['ci90_hi']:.0f}]")
        la = res["start_latitude_25S_40S"]["model_a_joint"]
        la_nt = res["start_latitude_25S_40S"]["model_a_R_only"]
        lb = res["start_latitude_25S_40S"]["model_b_richardson"]
        lc = res["start_latitude_25S_40S"]["model_c_effort_coastal"]
        print(f"  Start Lat (25S-40S):")
        print(f"    Model A (joint R,dt,t): {la['mean']:.2f} deg (MAP {la['map']:.1f}) 90% CI [{la['ci90_lo']:.2f}, {la['ci90_hi']:.2f}] | jack={res['start_latitude_25S_40S']['jackknife_model_a_range']}")
        print(f"    Model A (R only):       {la_nt['mean']:.2f} deg (MAP {la_nt['map']:.1f}) 90% CI [{la_nt['ci90_lo']:.2f}, {la_nt['ci90_hi']:.2f}]")
        print(f"    Model B (Richardson):   {lb['mean']:.2f} deg (MAP {lb['map']:.1f}) 90% CI [{lb['ci90_lo']:.2f}, {lb['ci90_hi']:.2f}]")
        print(f"    Model C (Coastal+Eff):  {lc['mean']:.2f} deg (MAP {lc['map']:.1f}) 90% CI [{lc['ci90_lo']:.2f}, {lc['ci90_hi']:.2f}] | jack={res['start_latitude_25S_40S']['jackknife_model_c_range']}")

    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved unblinded results to {out_path}")


if __name__ == "__main__":
    main()
