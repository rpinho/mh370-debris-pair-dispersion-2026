"""Three genuinely independent pair-dispersion models (Models A, B, C)."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import gamma as gamma_fn, logsumexp
from scipy.stats import gaussian_kde

from .geometry import COASTAL_STRATA, compute_pairs, haversine_km, u_stat_scale


def _posterior_summary(grid: np.ndarray, log_lik: np.ndarray) -> dict[str, float]:
    """Convert log-likelihood on uniform grid to posterior mean, MAP, and 90% CI."""
    ll = np.asarray(log_lik, dtype=np.float64)
    ll = ll - np.max(ll)
    w = np.exp(ll)
    w_sum = np.sum(w)
    if not np.isfinite(w_sum) or w_sum <= 0:
        w = np.ones_like(grid) / len(grid)
    else:
        w = w / w_sum
    cdf = np.cumsum(w)
    # Center-bin CDF for cleaner quantile interpolation
    cdf_mid = cdf - 0.5 * w
    q05 = float(np.interp(0.05, cdf_mid, grid))
    q50 = float(np.interp(0.50, cdf_mid, grid))
    q95 = float(np.interp(0.95, cdf_mid, grid))
    mean = float(np.sum(w * grid))
    map_val = float(grid[int(np.argmax(ll))])
    return {
        "mean": mean,
        "median": q50,
        "map": map_val,
        "ci90_lo": q05,
        "ci90_hi": q95,
        "ci90_width": q95 - q05,
        "entropy_nats": float(-np.sum(w * np.log(np.maximum(w, 1e-300)))),
    }


# =============================================================================
# MODEL A: Empirical NOAA GDP Co-Released Drifter Pair Dispersion Model
# =============================================================================

class EmpiricalGDPPairModel:
    """Non-parametric empirical pair-dispersion model built strictly from NOAA GDP drifters."""

    def __init__(self, sim_pairs: dict[str, np.ndarray], arc_wio: dict[float, dict[str, np.ndarray]]):
        self.sim_pairs = sim_pairs
        self.arc_wio = arc_wio
        self.eval_lags = sim_pairs["eval_lags"].astype(np.float64)
        self.lat_grid = np.array(sorted(arc_wio.keys()), dtype=np.float64)

        # Build log(R) empirical Gaussian KDEs at each lag for simultaneous co-released pairs
        self.lag_kdes: dict[int, tuple[float, float, int]] = {}
        self.lag_logR_samples: dict[int, np.ndarray] = {}
        R_mat = sim_pairs["R_km"]
        for li, lag in enumerate(self.eval_lags):
            vals = R_mat[:, li]
            vals = vals[np.isfinite(vals) & (vals > 1.0)]
            if len(vals) >= 15:
                lr = np.log(vals.astype(np.float64))
                self.lag_logR_samples[li] = lr
                self.lag_kdes[li] = (float(np.mean(lr)), float(np.std(lr, ddof=1)), len(lr))

        # Precompute empirical WIO-arrival pair distributions (log R_ij, dt_ij, t_mean_ij) per 7th-arc lat
        self.wio_pair_stats: dict[float, dict[str, np.ndarray]] = {}
        for phi0 in self.lat_grid:
            ens = arc_wio[phi0]
            n = len(ens["travel_d"])
            if n < 3:
                continue
            pairs = compute_pairs(ens["lat"], ens["lon"], ens["travel_d"])
            # Also track whether the pair was simultaneously co-released (|dt0| <= 30 d)
            t0 = ens["t0_day"]
            sim_mask = np.abs(t0[pairs["i"]] - t0[pairs["j"]]) <= 30
            self.wio_pair_stats[float(phi0)] = {
                "R_km": pairs["R_km"],
                "log_R": np.log(np.maximum(pairs["R_km"], 5.0)),
                "dt_d": pairs["dt_d"],
                "t_mean_d": pairs["t_mean_d"],
                "sim_mask": sim_mask,
                "n_drifters": n,
            }

    def _logpdf_logR_at_lag(self, log_r: np.ndarray, lag_idx: int) -> np.ndarray:
        """Evaluate smoothed empirical density p(log R | tau) at lag index."""
        samples = self.lag_logR_samples[lag_idx]
        # Silverman bandwidth on log(R) with floor to prevent singular spikes
        std = float(np.std(samples, ddof=1))
        bw = max(0.18, 1.06 * std * (len(samples) ** (-0.2)))
        diff = (log_r[:, None] - samples[None, :]) / bw
        return logsumexp(-0.5 * diff * diff, axis=1) - np.log(len(samples) * bw * np.sqrt(2.0 * np.pi))

    def infer_travel_time(
        self,
        R_km: np.ndarray,
        n_items: int,
        tau_grid: np.ndarray | None = None,
    ) -> dict:
        """Infer drift travel time tau from observed pair separations R_km using simultaneous GDP pairs."""
        R_raw = np.asarray(R_km, dtype=np.float64)
        n_pairs_total = int(np.sum(np.isfinite(R_raw)))
        R_km = R_raw[np.isfinite(R_raw) & (R_raw > 0.5)]
        if tau_grid is None:
            tau_grid = np.array([self.eval_lags[li] for li in sorted(self.lag_logR_samples.keys())])
        valid_lis = [int(np.argmin(np.abs(self.eval_lags - tg))) for tg in tau_grid]

        alpha = u_stat_scale(n_items, n_pairs_total)
        log_r = np.log(np.maximum(R_km, 1.0))
        ll = np.zeros(len(valid_lis), dtype=np.float64)
        for k, li in enumerate(valid_lis):
            if len(log_r) > 0:
                # p(R) = p(log R) / R -> log p(R) = log p(log R) - log R
                ll[k] = alpha * float(np.sum(self._logpdf_logR_at_lag(log_r, li) - log_r))
        summary = _posterior_summary(tau_grid, ll)
        summary["tau_grid"] = tau_grid
        summary["log_lik"] = ll
        summary["alpha_eff"] = alpha
        return summary

    def infer_start_latitude(
        self,
        R_km: np.ndarray,
        dt_d: np.ndarray,
        t_mean_d: np.ndarray,
        n_items: int,
        use_time_component: bool = True,
    ) -> dict:
        """Infer 7th-arc start latitude phi0 from observed WIO pair (R_ij, dt_ij, t_mean_ij)."""
        R_km = np.asarray(R_km, dtype=np.float64)
        dt_d = np.asarray(dt_d, dtype=np.float64)
        t_mean_d = np.asarray(t_mean_d, dtype=np.float64)
        alpha = u_stat_scale(n_items, len(R_km))
        log_r = np.log(np.maximum(R_km, 5.0))

        ll = np.zeros(len(self.lat_grid), dtype=np.float64)
        for k, phi0 in enumerate(self.lat_grid):
            st = self.wio_pair_stats.get(float(phi0))
            if st is None or len(st["log_R"]) < 10 or len(R_km) == 0:
                ll[k] = -1e9
                continue
            # Subsample up to 4000 reference pairs deterministically for speed
            m_ref = len(st["log_R"])
            if m_ref > 4000:
                step = max(1, m_ref // 4000)
                ref_lr = st["log_R"][::step]
                ref_dt = st["dt_d"][::step]
                ref_tm = st["t_mean_d"][::step]
            else:
                ref_lr = st["log_R"]
                ref_dt = st["dt_d"]
                ref_tm = st["t_mean_d"]

            bw_lr = max(0.25, 1.06 * float(np.std(ref_lr)) * (len(ref_lr) ** (-0.2)))
            diff_lr = (log_r[:, None] - ref_lr[None, :]) / bw_lr
            if use_time_component:
                bw_tm = max(80.0, 1.06 * float(np.std(ref_tm)) * (len(ref_tm) ** (-0.2)))
                bw_dt = max(60.0, 1.06 * float(np.std(ref_dt)) * (len(ref_dt) ** (-0.2)))
                diff_tm = (t_mean_d[:, None] - ref_tm[None, :]) / bw_tm
                diff_dt = (dt_d[:, None] - ref_dt[None, :]) / bw_dt
                quad = -0.5 * (diff_lr ** 2 + diff_tm ** 2 + diff_dt ** 2)
                norm = np.log(len(ref_lr) * bw_lr * bw_tm * bw_dt * ((2.0 * np.pi) ** 1.5))
            else:
                quad = -0.5 * (diff_lr ** 2)
                norm = np.log(len(ref_lr) * bw_lr * np.sqrt(2.0 * np.pi))
            log_p = logsumexp(quad, axis=1) - norm - log_r
            ll[k] = alpha * float(np.sum(log_p))

        summary = _posterior_summary(self.lat_grid, ll)
        summary["lat_grid"] = self.lat_grid
        summary["log_lik"] = ll
        summary["alpha_eff"] = alpha
        return summary


# =============================================================================
# MODEL B: Richardson Super-Diffusive / Ballistic-to-Diffusive Model
# =============================================================================

def _richardson_ms_curve(tau: np.ndarray, beta: float, tc: float, l_sat: float, r0: float = 50.0) -> np.ndarray:
    """Analytical <R^2(tau)> transitioning from Richardson (tau^3) to Taylor (4Kt) to saturation L_sat^2."""
    r_free_sq = (r0 ** 2) + (beta * (tau ** 3)) / (1.0 + (tau / tc) ** 2)
    ls2 = l_sat ** 2
    return ls2 * (1.0 - np.exp(-r_free_sq / ls2))


def _richardson_2d_pdf(R: np.ndarray, ms_r2: float) -> np.ndarray:
    """Exact 2D Richardson stretched-exponential PDF p_R(R) normalized to have E[R^2] = ms_r2.

    p_R(R) = c * R * exp(-(R / r_s)^(2/3)).
    Let u = (R/r_s)^(2/3), R = r_s u^(3/2), dR = (3/2) r_s u^(1/2) du.
    int_0^inf R exp(-(R/r_s)^(2/3)) dR = (3/2) r_s^2 Gamma(3) = 3 r_s^2.
    E[R^2] = [ (3/2) r_s^4 Gamma(6) ] / (3 r_s^2) = (120 / 2) r_s^2 = 60 r_s^2.
    Therefore r_s = sqrt(ms_r2 / 60).
    """
    r_s = np.sqrt(max(ms_r2, 1.0) / 60.0)
    return (R / (3.0 * r_s * r_s)) * np.exp(-np.power(R / r_s, 2.0 / 3.0))


def _rayleigh_2d_pdf(R: np.ndarray, ms_r2: float) -> np.ndarray:
    """2D diffusive Rayleigh PDF with E[R^2] = 2 * sigma^2 = ms_r2."""
    s2 = max(ms_r2, 1.0) / 2.0
    return (R / s2) * np.exp(-0.5 * (R * R) / s2)


@dataclass
class RichardsonParams:
    beta: float       # km^2 / day^3
    tc: float         # crossover time (days)
    l_sat: float      # basin saturation scale (km)
    k_diff_m2s: float # implied Taylor eddy diffusivity K = beta * tc^2 / 4 in m^2/s


class RichardsonDiffusiveModel:
    """Analytical two-particle dispersion model fitted strictly to open-ocean GDP <R^2(tau | phi0)>."""

    def __init__(self, sim_pairs: dict[str, np.ndarray], lat_grid: np.ndarray | None = None):
        self.eval_lags = sim_pairs["eval_lags"].astype(np.float64)
        self.lat_grid = np.arange(-40.0, -24.5, 1.0) if lat_grid is None else np.asarray(lat_grid, dtype=np.float64)

        # Fit global open-ocean dispersion curve
        self.global_params = self._fit_subset(sim_pairs["R_km"])

        # Fit latitude-band dispersion curves across 3 bands (southern, mid, northern) and interpolate
        band_centers = np.array([-37.5, -32.5, -27.5], dtype=np.float64)
        band_edges = [(-42.0, -35.0), (-35.0, -30.0), (-30.0, -23.0)]
        betas, tcs, lsats = [], [], []
        lat0 = sim_pairs["pair_lat0"]
        for lo, hi in band_edges:
            m = (lat0 >= lo) & (lat0 < hi)
            p = self._fit_subset(sim_pairs["R_km"][m]) if np.sum(m) >= 30 else self.global_params
            betas.append(p.beta)
            tcs.append(p.tc)
            lsats.append(p.l_sat)

        self.lat_params: dict[float, RichardsonParams] = {}
        for phi0 in self.lat_grid:
            b = float(np.interp(phi0, band_centers, betas))
            tc = float(np.interp(phi0, band_centers, tcs))
            ls = float(np.interp(phi0, band_centers, lsats))
            k_km2_d = 0.25 * b * (tc ** 2)
            k_m2_s = k_km2_d * 1e6 / 86400.0
            self.lat_params[float(phi0)] = RichardsonParams(beta=b, tc=tc, l_sat=ls, k_diff_m2s=k_m2_s)

    def _fit_subset(self, R_mat: np.ndarray) -> RichardsonParams:
        lags_ok = []
        ms_ok = []
        for li, lag in enumerate(self.eval_lags):
            vals = R_mat[:, li]
            vals = vals[np.isfinite(vals) & (vals > 0.5)]
            if len(vals) >= 15:
                lags_ok.append(float(lag))
                ms_ok.append(float(np.mean(vals.astype(np.float64) ** 2)))
        lags_arr = np.array(lags_ok, dtype=np.float64)
        ms_arr = np.array(ms_ok, dtype=np.float64)
        # Fit in log(<R^2>) space so early Richardson regime and late diffusive/saturated regime both constrain fit
        def log_model(t, log_beta, log_tc, log_lsat):
            return np.log(_richardson_ms_curve(t, np.exp(log_beta), np.exp(log_tc), np.exp(log_lsat)))

        p0 = [np.log(15.0), np.log(40.0), np.log(2500.0)]
        bounds = ([np.log(1e-3), np.log(3.0), np.log(500.0)], [np.log(1e5), np.log(300.0), np.log(8000.0)])
        popt, _ = curve_fit(log_model, lags_arr, np.log(ms_arr), p0=p0, bounds=bounds, maxfev=5000)
        beta, tc, l_sat = float(np.exp(popt[0])), float(np.exp(popt[1])), float(np.exp(popt[2]))
        k_km2_d = 0.25 * beta * (tc ** 2)
        k_m2_s = k_km2_d * 1e6 / 86400.0
        return RichardsonParams(beta=beta, tc=tc, l_sat=l_sat, k_diff_m2s=k_m2_s)

    def pair_pdf(self, R: np.ndarray, tau: float, params: RichardsonParams) -> np.ndarray:
        """Crossover 2D Richardson -> Rayleigh pair separation PDF."""
        ms_r2 = float(_richardson_ms_curve(np.array([tau]), params.beta, params.tc, params.l_sat)[0])
        w_rich = 1.0 / (1.0 + (tau / params.tc) ** 2)
        p = w_rich * _richardson_2d_pdf(R, ms_r2) + (1.0 - w_rich) * _rayleigh_2d_pdf(R, ms_r2)
        return np.maximum(p, 1e-300)

    def infer_travel_time(
        self,
        R_km: np.ndarray,
        n_items: int,
        tau_grid: np.ndarray | None = None,
        phi0: float | None = None,
    ) -> dict:
        """Infer drift travel time tau from observed pair separations R_km."""
        R_raw = np.asarray(R_km, dtype=np.float64)
        n_pairs_total = int(np.sum(np.isfinite(R_raw)))
        R_km = R_raw[np.isfinite(R_raw) & (R_raw > 0.5)]
        if tau_grid is None:
            tau_grid = np.linspace(10.0, 1000.0, 100)
        params = self.global_params if phi0 is None else self.lat_params[float(self.lat_grid[int(np.argmin(np.abs(self.lat_grid - phi0)))])]
        alpha = u_stat_scale(n_items, n_pairs_total)
        ll = np.zeros(len(tau_grid), dtype=np.float64)
        for k, tau in enumerate(tau_grid):
            if len(R_km) > 0:
                ll[k] = alpha * float(np.sum(np.log(self.pair_pdf(R_km, float(tau), params))))
        summary = _posterior_summary(tau_grid, ll)
        summary["tau_grid"] = tau_grid
        summary["log_lik"] = ll
        summary["alpha_eff"] = alpha
        return summary

    def infer_start_latitude(
        self,
        R_km: np.ndarray,
        t_mean_d: np.ndarray,
        n_items: int,
    ) -> dict:
        """Infer 7th-arc start latitude phi0 purely from open-ocean dispersion R(t_mean; phi0)."""
        R_km = np.asarray(R_km, dtype=np.float64)
        t_mean_d = np.asarray(t_mean_d, dtype=np.float64)
        alpha = u_stat_scale(n_items, len(R_km))
        ll = np.zeros(len(self.lat_grid), dtype=np.float64)
        for k, phi0 in enumerate(self.lat_grid):
            params = self.lat_params[float(phi0)]
            if len(R_km) > 0:
                total = 0.0
                for r, tm in zip(R_km, t_mean_d):
                    total += float(np.log(self.pair_pdf(np.array([max(r, 1.0)]), max(float(tm), 1.0), params)[0]))
                ll[k] = alpha * total
        summary = _posterior_summary(self.lat_grid, ll)
        summary["lat_grid"] = self.lat_grid
        summary["log_lik"] = ll
        summary["alpha_eff"] = alpha
        return summary


# =============================================================================
# MODEL C: Effort-Stratified Coastal Pair-Arrival Coincidence Likelihood
# =============================================================================

class EffortStratifiedCoastalModel:
    """Thinned inhomogeneous Poisson coastal-arrival & pair-coincidence model with beaching lag
    and explicit observer-effort stratification (independent_local vs targeted_expedition).
    """

    def __init__(
        self,
        arc_wio: dict[float, dict[str, np.ndarray]],
        beaching_lag_grid: np.ndarray | None = None,
        t_bins: np.ndarray | None = None,
    ):
        self.arc_wio = arc_wio
        self.lat_grid = np.array(sorted(arc_wio.keys()), dtype=np.float64)
        self.n_strata = len(COASTAL_STRATA)
        self.base_effort = np.array([s["effort"] for s in COASTAL_STRATA], dtype=np.float64)
        self.beaching_lag_grid = np.array([0.0, 30.0, 60.0, 120.0, 180.0]) if beaching_lag_grid is None else beaching_lag_grid
        self.t_bins = np.arange(100.0, 1250.0, 50.0) if t_bins is None else t_bins
        self.t_centers = 0.5 * (self.t_bins[:-1] + self.t_bins[1:])
        self.dt_bin = float(self.t_bins[1] - self.t_bins[0])

        # Build physical arrival density lambda_GDP(stratum, t_bin | phi0) and beaching-lag-convolved density
        self.phys_density: dict[float, np.ndarray] = {}
        self.det_prob_indep: dict[float, np.ndarray] = {}
        for phi0 in self.lat_grid:
            ens = arc_wio[phi0]
            # Smooth histogram over (stratum, t_bin) with Dirichlet/Laplace pseudocount to avoid zero likelihood
            H = np.full((self.n_strata, len(self.t_centers)), 0.15, dtype=np.float64)
            for s_idx, td in zip(ens["stratum"], ens["travel_d"]):
                # Gaussian kernel smoothing in time (sigma = 60 d)
                w_t = np.exp(-0.5 * ((self.t_centers - td) / 60.0) ** 2)
                w_t /= np.sum(w_t)
                H[int(s_idx)] += w_t

            # Marginalize over exponential beaching lag tau_beach in [0, 180] d
            H_marg = np.zeros_like(H)
            for tau_b in self.beaching_lag_grid:
                if tau_b <= 1.0:
                    H_marg += H
                else:
                    # Causal discrete exponential convolution along time axis
                    lags = np.arange(len(self.t_centers)) * self.dt_bin
                    kern = np.exp(-lags / tau_b)
                    kern /= np.sum(kern)
                    for s_idx in range(self.n_strata):
                        conv = np.convolve(H[s_idx], kern, mode="full")[:len(self.t_centers)]
                        H_marg[s_idx] += conv
            H_marg /= len(self.beaching_lag_grid)
            self.phys_density[float(phi0)] = H_marg / np.sum(H_marg)

            # Multiply by baseline independent-local effort E_base(s)
            det = H_marg * self.base_effort[:, None]
            self.det_prob_indep[float(phi0)] = det / np.sum(det)

    def infer_start_latitude(
        self,
        strata: np.ndarray,
        times_d: np.ndarray,
        expedition_flags: np.ndarray | None = None,
        exclude_expedition: bool = True,
    ) -> dict:
        """Infer 7th-arc start latitude phi0 from effort-stratified coastal arrivals.

        Under an independent thinned inhomogeneous Poisson point process with normalized
        detection probability P(s, t | phi0), the U-statistic-weighted pair log-likelihood
        (n / (2 * C(n,2))) * sum_{i<j} [log P(s_i, t_i | phi0) + log P(s_j, t_j | phi0)]
        telescopes algebraically to the exact single-particle Poisson log-likelihood
        sum_{i=1}^n log P(s_i, t_i | phi0). Pairwise space-time clustering is tested
        separately via close_pair_coincidence_pvalue().

        When exclude_expedition=True, targeted-expedition finds (e.g. Blaine Gibson trips)
        are excluded so observer-clustering bursts do not bias the latitude posterior.
        """
        strata = np.asarray(strata, dtype=np.int32)
        times_d = np.asarray(times_d, dtype=np.float64)
        if expedition_flags is None:
            expedition_flags = np.zeros(len(strata), dtype=bool)
        else:
            expedition_flags = np.asarray(expedition_flags, dtype=bool)

        if exclude_expedition:
            keep = ~expedition_flags
            strata = strata[keep]
            times_d = times_d[keep]

        n = len(strata)
        ll = np.zeros(len(self.lat_grid), dtype=np.float64)
        if n == 0:
            s = _posterior_summary(self.lat_grid, ll)
            s["lat_grid"] = self.lat_grid
            s["log_lik"] = ll
            return s

        # Map each arrival time to nearest time bin
        t_idx = np.clip(np.searchsorted(self.t_bins, times_d) - 1, 0, len(self.t_centers) - 1)

        for k, phi0 in enumerate(self.lat_grid):
            P = self.det_prob_indep[float(phi0)]
            ll[k] = float(np.sum(np.log(np.maximum(P[strata, t_idx], 1e-12))))

        summary = _posterior_summary(self.lat_grid, ll)
        summary["lat_grid"] = self.lat_grid
        summary["log_lik"] = ll
        summary["n_used"] = n
        return summary

    def close_pair_coincidence_pvalue(
        self,
        lats: np.ndarray,
        lons: np.ndarray,
        times_d: np.ndarray,
        R_max_km: float = 250.0,
        dt_max_d: float = 60.0,
        n_perm: int = 2000,
        rng: np.random.Generator | None = None,
    ) -> dict[str, float]:
        """Test whether observed close-in-space-and-time pairs C(R_max, dt_max) exceed the
        scrambled-date coastal-effort null (holding coastal sites fixed, permuting arrival dates).
        """
        if rng is None:
            rng = np.random.default_rng(42)
        lats = np.asarray(lats, dtype=np.float64)
        lons = np.asarray(lons, dtype=np.float64)
        times_d = np.asarray(times_d, dtype=np.float64)
        n = len(lats)
        if n < 2:
            return {"obs_count": 0.0, "null_mean": 0.0, "null_std": 0.0, "p_value": 1.0}

        ii, jj = np.triu_indices(n, k=1)
        R = haversine_km(lats[ii], lons[ii], lats[jj], lons[jj])
        close_space = R <= R_max_km
        obs_dt = np.abs(times_d[ii] - times_d[jj])
        obs_c = int(np.sum(close_space & (obs_dt <= dt_max_d)))

        null_c = np.empty(n_perm, dtype=np.int32)
        for p in range(n_perm):
            perm_t = rng.permutation(times_d)
            dt_p = np.abs(perm_t[ii] - perm_t[jj])
            null_c[p] = int(np.sum(close_space & (dt_p <= dt_max_d)))

        # Exact permutation p-value with +1 continuity correction
        p_val = float((1 + np.sum(null_c >= obs_c)) / (n_perm + 1))
        return {
            "obs_count": float(obs_c),
            "null_mean": float(np.mean(null_c)),
            "null_std": float(np.std(null_c, ddof=1)),
            "p_value": p_val,
        }
