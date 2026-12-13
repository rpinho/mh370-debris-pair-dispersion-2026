"""NOAA GDP drifter trajectory loader, simultaneous pair extractor, and 7th-arc ensemble builder."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .geometry import haversine_km, seventh_arc_lon, assign_coastal_stratum


@dataclass
class GDPDataset:
    """Indexed per-drifter trajectories from NOAA GDP NPZ."""
    drifter_ids: np.ndarray
    starts: np.ndarray
    ends: np.ndarray
    t_day: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    undrogued: np.ndarray


def load_gdp_npz(path: str) -> GDPDataset:
    """Load gdp_tracks_io_2005_2024.npz and sort by (drifter_id, time_sec)."""
    d = np.load(path, allow_pickle=False)
    ids = d["drifter_id"]
    t_day = (d["time_sec"] // 86400).astype(np.int32)
    lat = d["lat"].astype(np.float32)
    lon = d["lon"].astype(np.float32)
    und = d["undrogued"].astype(bool)

    order = np.lexsort((t_day, ids))
    ids = ids[order]
    t_day = t_day[order]
    lat = lat[order]
    lon = lon[order]
    und = und[order]

    u_ids, starts, counts = np.unique(ids, return_index=True, return_counts=True)
    ends = starts + counts
    return GDPDataset(
        drifter_ids=u_ids,
        starts=starts,
        ends=ends,
        t_day=t_day,
        lat=lat,
        lon=lon,
        undrogued=und,
    )


def split_gdp_drifters(
    gdp: GDPDataset,
    train_frac: float = 0.5,
    seed: int = 20261213,
) -> tuple[GDPDataset, GDPDataset]:
    """Split GDPDataset into strictly disjoint train/test subsets at the drifter-ID level."""
    rng = np.random.default_rng(seed)
    n_drifters = len(gdp.drifter_ids)
    perm = rng.permutation(n_drifters)
    n_train = int(round(train_frac * n_drifters))
    train_idx = np.sort(perm[:n_train])
    test_idx = np.sort(perm[n_train:])

    def _subset(idxs: np.ndarray) -> GDPDataset:
        counts = gdp.ends[idxs] - gdp.starts[idxs]
        new_starts = np.zeros(len(idxs), dtype=np.int64)
        if len(idxs) > 1:
            new_starts[1:] = np.cumsum(counts[:-1])
        new_ends = new_starts + counts
        total = int(np.sum(counts))
        t_out = np.empty(total, dtype=gdp.t_day.dtype)
        lat_out = np.empty(total, dtype=gdp.lat.dtype)
        lon_out = np.empty(total, dtype=gdp.lon.dtype)
        und_out = np.empty(total, dtype=gdp.undrogued.dtype)
        for k, d_i in enumerate(idxs):
            s0, e0 = int(gdp.starts[d_i]), int(gdp.ends[d_i])
            s1, e1 = int(new_starts[k]), int(new_ends[k])
            t_out[s1:e1] = gdp.t_day[s0:e0]
            lat_out[s1:e1] = gdp.lat[s0:e0]
            lon_out[s1:e1] = gdp.lon[s0:e0]
            und_out[s1:e1] = gdp.undrogued[s0:e0]
        return GDPDataset(
            drifter_ids=gdp.drifter_ids[idxs].copy(),
            starts=new_starts,
            ends=new_ends,
            t_day=t_out,
            lat=lat_out,
            lon=lon_out,
            undrogued=und_out,
        )

    return _subset(train_idx), _subset(test_idx)


def extract_simultaneous_pairs(
    gdp: GDPDataset,
    r0_max_km: float = 100.0,
    lat_bounds: tuple[float, float] = (-42.0, -15.0),
    lon_bounds: tuple[float, float] = (40.0, 115.0),
    sample_stride_days: int = 5,
    eval_lags: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Extract unique simultaneous co-located drifter pairs (R0 <= r0_max_km) and track R(tau).

    Returns dict with:
      - pair_lat0: (M,) mean starting latitude
      - pair_lon0: (M,) mean starting longitude
      - pair_r0_km: (M,) initial separation in km
      - pair_drogue_type: (M,) int8: 0=DD (both drogued), 1=UU (both undrogued), 2=DU (mixed)
      - eval_lags: (L,) lag days
      - R_km: (M, L) float32 separation at each lag (NaN if either drifter ended)
    """
    if eval_lags is None:
        eval_lags = np.array(
            [1, 3, 5, 10, 15, 20, 30, 45, 60, 90, 120, 150, 180, 240, 300,
             360, 420, 480, 540, 600, 660, 720, 780, 840, 900, 960, 1020],
            dtype=np.int32,
        )

    # Build fast per-drifter index lookup (drifter_idx -> (t_arr, lat_arr, lon_arr, und_arr))
    n_drifters = len(gdp.drifter_ids)
    # Map each observation to its drifter index 0..n_drifters-1
    drifter_idx_per_obs = np.repeat(np.arange(n_drifters, dtype=np.int32), gdp.ends - gdp.starts)

    in_box = (
        (gdp.lat >= lat_bounds[0]) & (gdp.lat <= lat_bounds[1]) &
        (gdp.lon >= lon_bounds[0]) & (gdp.lon <= lon_bounds[1])
    )
    box_obs = np.where(in_box)[0]
    t_box = gdp.t_day[box_obs]
    # Sort box observations by day for fast slicing
    day_order = np.argsort(t_box)
    box_obs = box_obs[day_order]
    t_box = t_box[day_order]

    u_days, day_starts, day_counts = np.unique(t_box, return_index=True, return_counts=True)

    # Find first encounter < r0_max_km for each unordered drifter pair
    seen_pairs: dict[tuple[int, int], tuple[int, float, float, float, int]] = {}
    for k in range(0, len(u_days), sample_stride_days):
        cnt = day_counts[k]
        if cnt < 2:
            continue
        s = day_starts[k]
        obs_slice = box_obs[s:s + cnt]
        d_idxs = drifter_idx_per_obs[obs_slice]
        lats = gdp.lat[obs_slice].astype(np.float64)
        lons = gdp.lon[obs_slice].astype(np.float64)
        unds = gdp.undrogued[obs_slice]
        day = int(u_days[k])

        dlat = lats[:, None] - lats[None, :]
        dlon = (lons[:, None] - lons[None, :]) * np.cos(np.radians(0.5 * (lats[:, None] + lats[None, :])))
        approx_km = 111.32 * np.hypot(dlat, dlon)
        aa, bb = np.where((approx_km <= r0_max_km) & (d_idxs[:, None] < d_idxs[None, :]))
        for a, b in zip(aa, bb):
            di, dj = int(d_idxs[a]), int(d_idxs[b])
            key = (di, dj)
            if key in seen_pairs:
                continue
            r0 = float(haversine_km(lats[a], lons[a], lats[b], lons[b]))
            if r0 <= r0_max_km:
                lat0 = 0.5 * (lats[a] + lats[b])
                lon0 = 0.5 * (lons[a] + lons[b])
                ui, uj = bool(unds[a]), bool(unds[b])
                dtype = 0 if (not ui and not uj) else (1 if (ui and uj) else 2)
                seen_pairs[key] = (day, lat0, lon0, r0, dtype)

    m = len(seen_pairs)
    L = len(eval_lags)
    pair_lat0 = np.empty(m, dtype=np.float32)
    pair_lon0 = np.empty(m, dtype=np.float32)
    pair_r0 = np.empty(m, dtype=np.float32)
    pair_dtype = np.empty(m, dtype=np.int8)
    pair_ids = np.empty((m, 2), dtype=np.int32)
    pair_t0 = np.empty(m, dtype=np.int32)
    R_mat = np.full((m, L), np.nan, dtype=np.float32)

    for idx, ((di, dj), (t0, lat0, lon0, r0, dtype)) in enumerate(seen_pairs.items()):
        pair_ids[idx, 0] = di
        pair_ids[idx, 1] = dj
        pair_t0[idx] = t0
        pair_lat0[idx] = lat0
        pair_lon0[idx] = lon0
        pair_r0[idx] = r0
        pair_dtype[idx] = dtype

        si, ei = gdp.starts[di], gdp.ends[di]
        sj, ej = gdp.starts[dj], gdp.ends[dj]
        ti = gdp.t_day[si:ei]
        tj = gdp.t_day[sj:ej]
        target_t = t0 + eval_lags

        pos_i = np.searchsorted(ti, target_t)
        pos_j = np.searchsorted(tj, target_t)
        valid_i = (pos_i < len(ti))
        valid_j = (pos_j < len(tj))
        pos_i_c = np.minimum(pos_i, len(ti) - 1)
        pos_j_c = np.minimum(pos_j, len(tj) - 1)
        ok = valid_i & valid_j & (np.abs(ti[pos_i_c] - target_t) <= 2) & (np.abs(tj[pos_j_c] - target_t) <= 2)
        if np.any(ok):
            R_mat[idx, ok] = haversine_km(
                gdp.lat[si + pos_i_c[ok]], gdp.lon[si + pos_i_c[ok]],
                gdp.lat[sj + pos_j_c[ok]], gdp.lon[sj + pos_j_c[ok]],
            ).astype(np.float32)

    return {
        "pair_ids": pair_ids,
        "pair_t0": pair_t0,
        "pair_lat0": pair_lat0,
        "pair_lon0": pair_lon0,
        "pair_r0_km": pair_r0,
        "pair_drogue_type": pair_dtype,
        "eval_lags": eval_lags,
        "R_km": R_mat,
    }


def extract_seventh_arc_wio_arrivals(
    gdp: GDPDataset,
    lat_grid: np.ndarray | None = None,
    lat_half_width: float = 2.5,
    lon_half_width: float = 6.0,
    wio_lon_thresh: float = 65.0,
    min_travel_d: int = 120,
    max_travel_d: int = 1200,
) -> dict[float, dict[str, np.ndarray]]:
    """For each 7th-arc start latitude phi0, find all GDP drifters crossing near (phi0, lon0(phi0))
    and record their first Western Indian Ocean arrival (lon < wio_lon_thresh) within [min_travel_d, max_travel_d].
    """
    if lat_grid is None:
        lat_grid = np.arange(-40.0, -24.5, 1.0)

    out: dict[float, dict[str, np.ndarray]] = {}
    n_drifters = len(gdp.drifter_ids)

    # Pre-extract per-drifter arrays for speed
    for phi0 in lat_grid:
        lam0 = float(seventh_arc_lon(phi0))
        arr_t = []
        arr_lat = []
        arr_lon = []
        arr_stratum = []
        arr_und = []
        arr_did = []
        arr_t0 = []

        for d_idx in range(n_drifters):
            s, e = gdp.starts[d_idx], gdp.ends[d_idx]
            la = gdp.lat[s:e]
            lo = gdp.lon[s:e]
            td = gdp.t_day[s:e]
            un = gdp.undrogued[s:e]

            m0 = (np.abs(la - phi0) <= lat_half_width) & (np.abs(lo - lam0) <= lon_half_width)
            if not np.any(m0):
                continue
            i0 = int(np.argmax(m0))
            t0 = int(td[i0])

            # Look for subsequent WIO arrival (lon < wio_lon_thresh, lat in [-38, -2])
            dt_after = td[i0:] - t0
            m_wio = (
                (dt_after >= min_travel_d) & (dt_after <= max_travel_d) &
                (lo[i0:] < wio_lon_thresh) & (la[i0:] >= -38.0) & (la[i0:] <= -2.0)
            )
            if not np.any(m_wio):
                continue
            # Use first coastal-zone entry (or closest-to-coast within WIO window: min lon)
            wio_indices = np.where(m_wio)[0]
            # Pick the point with minimum longitude (deepest westward coastal penetration) within WIO
            best_rel = wio_indices[int(np.argmin(lo[i0 + wio_indices]))]
            ia = i0 + best_rel

            arr_t.append(float(td[ia] - t0))
            arr_lat.append(float(la[ia]))
            arr_lon.append(float(lo[ia]))
            arr_stratum.append(assign_coastal_stratum(float(la[ia]), float(lo[ia])))
            arr_und.append(bool(un[ia]))
            arr_did.append(int(d_idx))
            arr_t0.append(t0)

        out[float(phi0)] = {
            "travel_d": np.array(arr_t, dtype=np.float64),
            "lat": np.array(arr_lat, dtype=np.float64),
            "lon": np.array(arr_lon, dtype=np.float64),
            "stratum": np.array(arr_stratum, dtype=np.int32),
            "undrogued": np.array(arr_und, dtype=bool),
            "drifter_idx": np.array(arr_did, dtype=np.int32),
            "t0_day": np.array(arr_t0, dtype=np.int32),
        }
    return out
