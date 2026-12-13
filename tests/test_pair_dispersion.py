"""Permanent pytest regression suite for MH370 pair-dispersion clock (SWARM_IT_RULES.md)."""
from __future__ import annotations

import os
import sys
import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.geometry import (
    COASTAL_STRATA,
    assign_coastal_stratum,
    compute_pairs,
    haversine_km,
    seventh_arc_lon,
    u_stat_scale,
)
from src.models import (
    _rayleigh_2d_pdf,
    _richardson_2d_pdf,
    _richardson_ms_curve,
    _posterior_summary,
)


def test_haversine_known_distances():
    # Equator 1 degree longitude ~ 111.195 km
    d_eq = haversine_km(0.0, 0.0, 0.0, 1.0)
    assert np.isclose(d_eq, 111.195, atol=0.1)
    # Zero distance
    assert haversine_km(-20.96, 55.66, -20.96, 55.66) == 0.0
    # Reunion to Mauritius ~ 225 km
    d_rm = haversine_km(-20.96, 55.66, -20.16, 57.50)
    assert 200.0 < d_rm < 230.0


def test_seventh_arc_monotone_longitude():
    lats = np.linspace(-40.0, -25.0, 16)
    lons = seventh_arc_lon(lats)
    assert np.all(np.diff(lons) > 0.0), "7th-arc longitude must increase northward from 40S to 25S"
    assert 82.0 < lons[0] < 85.0
    assert 107.0 < lons[-1] < 110.0


def test_u_stat_scale_prevents_pair_overcounting():
    # For N=10 items, |P| = 45 pairs -> alpha_eff = 10 / 90 = 1/9
    assert np.isclose(u_stat_scale(10, 45), 1.0 / 9.0)
    # Never exceeds 1.0 even for sparse close-pair subsets
    assert u_stat_scale(10, 2) == 1.0
    assert u_stat_scale(2, 1) == 1.0


def test_richardson_2d_pdf_normalization_and_second_moment():
    """Regression test: exact 2D Richardson stretched-exponential PDF must integrate to 1
    and have exact second moment E[R^2] = ms_r2 (bug prevention for r_s = sqrt(ms_r2 / 60)).
    """
    ms_r2 = 1500.0 ** 2
    r = np.linspace(0.0, 40000.0, 200000)
    p = _richardson_2d_pdf(r, ms_r2)
    integ = np.trapezoid(p, r)
    e_r2 = np.trapezoid((r ** 2) * p, r)
    assert np.isclose(integ, 1.0, rtol=1e-3), f"PDF integral={integ}"
    assert np.isclose(e_r2, ms_r2, rtol=2e-3), f"E[R^2]={e_r2} vs {ms_r2}"


def test_rayleigh_2d_pdf_normalization_and_second_moment():
    ms_r2 = 1800.0 ** 2
    r = np.linspace(0.0, 20000.0, 100000)
    p = _rayleigh_2d_pdf(r, ms_r2)
    integ = np.trapezoid(p, r)
    e_r2 = np.trapezoid((r ** 2) * p, r)
    assert np.isclose(integ, 1.0, rtol=1e-4)
    assert np.isclose(e_r2, ms_r2, rtol=1e-4)


def test_richardson_ms_curve_asymptotics():
    taus = np.array([0.0, 10.0, 100.0, 1000.0, 1e6])
    ms = _richardson_ms_curve(taus, beta=50.0, tc=30.0, l_sat=2500.0, r0=50.0)
    assert np.all(np.diff(ms) >= 0.0), "Mean-square separation must be monotonically non-decreasing"
    assert np.isclose(ms[-1], 2500.0 ** 2, rtol=1e-6), "Must saturate at L_sat^2"


def test_compute_pairs_dt_filter():
    lats = np.array([-20.0, -20.5, -34.0])
    lons = np.array([57.5, 57.6, 22.1])
    times = np.array([794.0, 808.0, 745.0])
    p_all = compute_pairs(lats, lons, times)
    assert len(p_all["R_km"]) == 3
    p_close = compute_pairs(lats, lons, times, dt_max=20.0)
    assert len(p_close["R_km"]) == 1
    assert np.isclose(p_close["dt_d"][0], 14.0)


def test_assign_coastal_stratum_known_sites():
    assert COASTAL_STRATA[assign_coastal_stratum(-20.96, 55.66)]["name"] == "reunion"
    assert COASTAL_STRATA[assign_coastal_stratum(-20.03, 57.69)]["name"] == "mauritius_rodrigues"
    assert COASTAL_STRATA[assign_coastal_stratum(-16.82, 49.95)]["name"] == "madagascar_east"
    assert COASTAL_STRATA[assign_coastal_stratum(-24.64, 35.12)]["name"] == "mozambique"
    assert COASTAL_STRATA[assign_coastal_stratum(-34.18, 22.15)]["name"] == "south_africa"
    assert COASTAL_STRATA[assign_coastal_stratum(-5.03, 39.85)]["name"] == "tanzania_pemba"


def test_posterior_summary_uniform_prior():
    grid = np.linspace(-40.0, -25.0, 16)
    s = _posterior_summary(grid, np.zeros_like(grid))
    assert np.isclose(s["mean"], -32.5, atol=1e-6)
    assert s["ci90_width"] > 12.0


def test_debris_catalog_subsets_and_expedition_filter():
    from src.debris_catalog import load_debris_subset
    ind = load_debris_subset("independent_local")
    all_c = load_debris_subset("all_catalog")
    assert len(ind["times_d"]) == 9
    assert len(all_c["times_d"]) == 14
    assert not np.any(ind["expedition"]), "independent_local must exclude all expedition finds"
    assert np.sum(all_c["expedition"]) == 5
    assert np.all(ind["times_d"] > 500.0)


def test_observer_burst_inflates_close_pair_count():
    """Regression test: 4-item expedition burst within 25 km & 6 d creates >=6 artificial close pairs."""
    lats = np.array([-20.96, -24.64, -34.18, -19.72, -16.82, -16.82, -16.83, -16.83])
    lons = np.array([55.66, 35.12, 22.15, 63.43, 49.95, 49.95, 49.72, 49.72])
    times = np.array([508.0, 659.0, 745.0, 753.0, 821.0, 821.0, 827.0, 827.0])
    p_ind = compute_pairs(lats[:4], lons[:4], times[:4], dt_max=60.0)
    p_all = compute_pairs(lats, lons, times, dt_max=60.0)
    c_ind = int(np.sum(p_ind["R_km"] <= 250.0))
    c_all = int(np.sum(p_all["R_km"] <= 250.0))
    assert c_ind == 0
    assert c_all >= 6


def test_model_c_single_particle_algebraic_equivalence():
    """R1 regression test: U-stat weighted pair sum telescopes identically to single-particle Poisson sum."""
    from src.models import EffortStratifiedCoastalModel
    rng = np.random.default_rng(7)
    arc_dummy = {}
    for phi0 in (-40.0, -35.0, -30.0, -25.0):
        arc_dummy[phi0] = {
            "travel_d": rng.uniform(300.0, 900.0, size=30),
            "lat": rng.uniform(-34.0, -10.0, size=30),
            "lon": rng.uniform(22.0, 60.0, size=30),
            "stratum": rng.integers(0, 6, size=30, dtype=np.int32),
            "undrogued": np.ones(30, dtype=bool),
            "drifter_idx": np.arange(30, dtype=np.int32),
            "t0_day": np.zeros(30, dtype=np.int32),
        }
    mc = EffortStratifiedCoastalModel(arc_dummy)
    assert not hasattr(mc, "stratum_dist_km"), "Dead stratum_dist_km must be removed"
    strata = np.array([0, 1, 2, 3, 4, 5, 3, 1, 0], dtype=np.int32)
    times = np.array([508.0, 659.0, 721.0, 745.0, 753.0, 778.0, 784.0, 794.0, 835.0])
    res = mc.infer_start_latitude(strata, times)

    # Compute U-stat weighted pair sum explicitly and verify machine-precision equivalence
    n = len(strata)
    ii, jj = np.triu_indices(n, k=1)
    alpha = u_stat_scale(n, len(ii))
    t_idx = np.clip(np.searchsorted(mc.t_bins, times) - 1, 0, len(mc.t_centers) - 1)
    ll_pair = np.zeros(len(mc.lat_grid))
    for k, phi0 in enumerate(mc.lat_grid):
        P = mc.det_prob_indep[float(phi0)]
        ll_pair[k] = alpha * float(np.sum(
            np.log(np.maximum(P[strata[ii], t_idx[ii]], 1e-12)) +
            np.log(np.maximum(P[strata[jj], t_idx[jj]], 1e-12))
        ))
    assert np.max(np.abs(res["log_lik"] - ll_pair)) < 1e-12


def test_gdp_drifter_train_test_split_disjoint():
    """R1 regression test: drifter-level train/test split must have zero drifter-ID overlap."""
    from src.gdp_loader import GDPDataset, split_gdp_drifters
    n_drifters = 40
    counts = np.full(n_drifters, 10, dtype=np.int64)
    starts = np.arange(0, n_drifters * 10, 10, dtype=np.int64)
    ends = starts + counts
    gdp = GDPDataset(
        drifter_ids=np.arange(1000, 1000 + n_drifters, dtype=np.uint64),
        starts=starts,
        ends=ends,
        t_day=np.tile(np.arange(10, dtype=np.int32), n_drifters),
        lat=np.full(n_drifters * 10, -30.0, dtype=np.float32),
        lon=np.full(n_drifters * 10, 95.0, dtype=np.float32),
        undrogued=np.ones(n_drifters * 10, dtype=bool),
    )
    tr, te = split_gdp_drifters(gdp, train_frac=0.5, seed=123)
    assert len(tr.drifter_ids) == 20
    assert len(te.drifter_ids) == 20
    assert len(np.intersect1d(tr.drifter_ids, te.drifter_ids)) == 0
    assert len(tr.t_day) + len(te.t_day) == len(gdp.t_day)


def test_alpha_eff_consistent_with_zero_distance_pairs():
    """R1 regression test: alpha_eff must use total pair count even when R=0 pairs exist."""
    from src.models import RichardsonDiffusiveModel, RichardsonParams
    # Build minimal dummy Richardson model
    dummy_sim = {
        "eval_lags": np.array([10, 30, 90, 180, 360, 720], dtype=np.int32),
        "pair_lat0": np.full(40, -32.0, dtype=np.float32),
        "R_km": np.tile(np.array([150.0, 300.0, 600.0, 1000.0, 1500.0, 2000.0], dtype=np.float32), (40, 1)),
    }
    mb = RichardsonDiffusiveModel(dummy_sim)
    R_with_zeros = np.array([0.0, 0.0, 500.0, 1200.0, 1800.0, 2200.0])
    t_mean = np.full(6, 750.0)
    res_tau = mb.infer_travel_time(R_with_zeros, n_items=4)
    res_lat = mb.infer_start_latitude(R_with_zeros, t_mean, n_items=4)
    assert np.isclose(res_tau["alpha_eff"], res_lat["alpha_eff"], atol=1e-12)


