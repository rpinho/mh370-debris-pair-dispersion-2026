"""Geometry, 7th-arc parameterization, coastal strata, and pair statistics."""
from __future__ import annotations

import numpy as np

EARTH_RADIUS_KM = 6371.0

# Published BTO 7th-arc control points (lat_deg, lon_deg) spanning 40S to 25S
SEVENTH_ARC_LATS = np.array([-40.0, -37.5, -35.0, -32.5, -30.0, -27.5, -25.0], dtype=np.float64)
SEVENTH_ARC_LONS = np.array([83.2, 88.6, 93.2, 97.6, 101.6, 105.2, 108.5], dtype=np.float64)

# 6 Western Indian Ocean coastal strata: (name, lat_center, lon_center, lat_min, lat_max, lon_min, lon_max, baseline_effort)
COASTAL_STRATA = [
    {"name": "reunion",            "lat": -21.1, "lon": 55.5, "lat_min": -22.0, "lat_max": -20.2, "lon_min": 54.5, "lon_max": 56.5, "effort": 1.8},
    {"name": "mauritius_rodrigues","lat": -20.1, "lon": 58.8, "lat_min": -21.0, "lat_max": -19.0, "lon_min": 56.6, "lon_max": 64.5, "effort": 1.6},
    {"name": "madagascar_east",    "lat": -18.5, "lon": 49.0, "lat_min": -26.0, "lat_max": -12.0, "lon_min": 46.5, "lon_max": 51.5, "effort": 0.7},
    {"name": "mozambique",         "lat": -22.5, "lon": 35.0, "lat_min": -27.0, "lat_max": -11.0, "lon_min": 32.0, "lon_max": 41.5, "effort": 0.9},
    {"name": "south_africa",       "lat": -33.0, "lon": 26.0, "lat_min": -36.5, "lat_max": -27.0, "lon_min": 18.0, "lon_max": 33.0, "effort": 1.4},
    {"name": "tanzania_pemba",     "lat":  -6.5, "lon": 39.5, "lat_min": -11.0, "lat_max":  -3.0, "lon_min": 38.0, "lon_max": 42.0, "effort": 0.8},
]


def seventh_arc_lon(lat_deg: np.ndarray | float) -> np.ndarray | float:
    """Piecewise-linear interpolation of published 7th-arc longitude for latitude in [-40, -25].

    Note: Differs from a cubic spline across the 7 control points by <0.05 deg longitude.
    """
    return np.interp(lat_deg, SEVENTH_ARC_LATS, SEVENTH_ARC_LONS)


def haversine_km(lat1: np.ndarray | float, lon1: np.ndarray | float,
                 lat2: np.ndarray | float, lon2: np.ndarray | float) -> np.ndarray | float:
    """Great-circle distance in km using the Haversine formula."""
    phi1 = np.radians(lat1)
    phi2 = np.radians(lat2)
    dphi = phi2 - phi1
    dlam = np.radians(lon2 - lon1)
    a = np.sin(0.5 * dphi) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(0.5 * dlam) ** 2
    a = np.clip(a, 0.0, 1.0)
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(a))


def assign_coastal_stratum(lat: float, lon: float) -> int:
    """Assign a WIO coordinate to the nearest coastal stratum index (0..5)."""
    best_idx = 0
    best_d = 1e18
    for idx, s in enumerate(COASTAL_STRATA):
        d = float(haversine_km(lat, lon, s["lat"], s["lon"]))
        if d < best_d:
            best_d = d
            best_idx = idx
    return best_idx


def compute_pairs(lats: np.ndarray, lons: np.ndarray, times_d: np.ndarray,
                  dt_max: float | None = None) -> dict[str, np.ndarray]:
    """Compute all unordered pairs (i < j) with separation R_km, dt_d, and t_mean_d."""
    lats = np.asarray(lats, dtype=np.float64)
    lons = np.asarray(lons, dtype=np.float64)
    times_d = np.asarray(times_d, dtype=np.float64)
    n = len(lats)
    if n < 2:
        empty = np.array([], dtype=np.float64)
        return {"i": np.array([], dtype=np.int64), "j": np.array([], dtype=np.int64),
                "R_km": empty, "dt_d": empty, "t_mean_d": empty}
    ii, jj = np.triu_indices(n, k=1)
    R = haversine_km(lats[ii], lons[ii], lats[jj], lons[jj])
    dt = np.abs(times_d[ii] - times_d[jj])
    tm = 0.5 * (times_d[ii] + times_d[jj])
    if dt_max is not None:
        m = dt <= dt_max
        ii, jj, R, dt, tm = ii[m], jj[m], R[m], dt[m], tm[m]
    return {"i": ii, "j": jj, "R_km": R, "dt_d": dt, "t_mean_d": tm}


def u_stat_scale(n_items: int, n_pairs: int) -> float:
    """Effective independent pair weight alpha_eff = N / (2 * |P|) capped at 1.0."""
    if n_pairs <= 0 or n_items < 2:
        return 1.0
    return min(1.0, float(n_items) / (2.0 * float(n_pairs)))
