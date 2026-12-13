"""Three independent Cassini INMS mass-spectrum deconvolution solvers."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize, nnls

from src.fragmentation import FragmentationLibrary, build_velocity_adjusted_matrix


@dataclass
class SolverResult:
    solver_name: str
    species: List[str]
    x_hat: np.ndarray              # estimated densities in H2O-equiv counts/IP, shape (n_sp,)
    mixing_ratios: np.ndarray      # x_hat / x_H2O, shape (n_sp,)
    z_scores: np.ndarray           # detection significance Z_j, shape (n_sp,)
    ci_low: np.ndarray             # 95% lower CI on mixing ratio, shape (n_sp,)
    ci_high: np.ndarray            # 95% upper CI (or 95% UL) on mixing ratio, shape (n_sp,)
    chi2_red: float                # reduced chi-squared / deviance per dof
    wall_h2_alpha: float = 0.0     # estimated Ti-wall H2O->H2 coefficient (Solver C)
    extra: Optional[Dict] = None


def _compute_rate_and_sigma(
    plume_counts: np.ndarray,
    plume_n_ip: np.ndarray,
    bg_counts: np.ndarray,
    bg_n_ip: np.ndarray,
    valid_mask: np.ndarray,
    eps_sys: float = 0.03,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute plume rate, bg rate, net rate, and 1-sigma uncertainty per channel."""
    n_p = np.maximum(plume_n_ip, 1.0)
    n_b = np.maximum(bg_n_ip, 1.0)
    y_p = np.where(plume_n_ip > 0, plume_counts / n_p, 0.0)
    y_b = np.where(bg_n_ip > 0, bg_counts / n_b, 0.0)
    y_net = y_p - y_b

    # Poisson variance of rate = max(counts, 1) / n_ip^2, plus fractional systematic floor
    var_p = np.maximum(plume_counts, 1.0) / (n_p ** 2)
    var_b = np.where(bg_n_ip > 0, np.maximum(bg_counts, 1.0) / (n_b ** 2), 0.0)
    var_sys = (eps_sys * np.maximum(y_p, 0.0)) ** 2
    sigma = np.sqrt(var_p + var_b + var_sys)
    sigma = np.where(valid_mask, np.maximum(sigma, 1e-9), 1e12)
    return y_p, y_b, y_net, sigma


def _observable_species_mask(lib: FragmentationLibrary, valid_mask: np.ndarray) -> np.ndarray:
    """Return bool mask of species whose base peak (m/z of max cracking intensity) is in valid_mask."""
    base_mz_idx = np.argmax(lib.A_cracking, axis=0)
    return valid_mask[base_mz_idx]


def solve_nnls(
    plume_counts: np.ndarray,
    plume_n_ip: np.ndarray,
    bg_counts: np.ndarray,
    bg_n_ip: np.ndarray,
    valid_mask: np.ndarray,
    lib: FragmentationLibrary,
    eps_sys: float = 0.03,
) -> SolverResult:
    """
    Solver A: Weighted Constrained Non-Negative Least Squares (NNLS).
    Uses active-set covariance / leave-one-out delta-chi2 for Z-scores and CIs.
    """
    _, _, y_net, sigma = _compute_rate_and_sigma(
        plume_counts, plume_n_ip, bg_counts, bg_n_ip, valid_mask, eps_sys=eps_sys
    )
    mask = valid_mask
    obs_sp = _observable_species_mask(lib, mask)
    w = 1.0 / sigma[mask]
    Aw = lib.A_density[mask, :] * w[:, None]
    Aw[:, ~obs_sp] = 0.0
    yw = y_net[mask] * w

    x_hat, _ = nnls(Aw, yw)
    resid = Aw @ x_hat - yw
    chi2_full = float(np.dot(resid, resid))
    n_sp = len(lib.species)
    dof = max(1, int(mask.sum()) - int((x_hat > 0).sum()))
    chi2_red = chi2_full / dof

    # Leave-one-out delta-chi2 for Z-scores
    z_scores = np.zeros(n_sp, dtype=float)
    ci_low = np.zeros(n_sp, dtype=float)
    ci_high = np.zeros(n_sp, dtype=float)

    x_h2o = max(float(x_hat[0]), 1e-12)
    mixing = x_hat / x_h2o

    # Active-set Fisher approximation for standard errors
    # Plus exact leave-one-out delta-chi2 for each active species
    for j in range(n_sp):
        if x_hat[j] > 0.0:
            Aw_minus = np.delete(Aw, j, axis=1)
            x_m, _ = nnls(Aw_minus, yw)
            r_m = Aw_minus @ x_m - yw
            dchi2 = max(0.0, float(np.dot(r_m, r_m)) - chi2_full)
            z_scores[j] = float(np.sqrt(dchi2))
            se_j = x_hat[j] / max(z_scores[j], 1e-6) if z_scores[j] > 0.1 else x_hat[j]
            ci_low[j] = max(0.0, (x_hat[j] - 1.96 * se_j) / x_h2o)
            ci_high[j] = (x_hat[j] + 1.96 * se_j) / x_h2o
        else:
            # Estimate 1-sigma sensitivity from column norm
            col_norm = float(np.linalg.norm(Aw[:, j]))
            se_j = 1.0 / max(col_norm, 1e-12)
            ci_low[j] = 0.0
            ci_high[j] = (1.96 * se_j) / x_h2o

    return SolverResult(
        solver_name="SolverA_NNLS",
        species=lib.species,
        x_hat=x_hat,
        mixing_ratios=mixing,
        z_scores=z_scores,
        ci_low=ci_low,
        ci_high=ci_high,
        chi2_red=chi2_red,
    )


def _nn_lasso_cd(
    Aw: np.ndarray,
    yw: np.ndarray,
    lam: float,
    col_norms: np.ndarray,
    col_sq: np.ndarray,
    x_init: Optional[np.ndarray] = None,
    max_iter: int = 300,
    tol: float = 1e-7,
) -> np.ndarray:
    """Fast exact cyclic coordinate descent for non-negative weighted LASSO:
       min_{x >= 0} 0.5 ||Aw x - yw||_2^2 + lam * sum_j col_norms[j] * x_j
    """
    n_sp = Aw.shape[1]
    x = np.zeros(n_sp, dtype=float) if x_init is None else x_init.copy()
    r = yw - Aw @ x  # residual
    pen = lam * col_norms

    for _ in range(max_iter):
        max_diff = 0.0
        for j in range(n_sp):
            if col_sq[j] <= 1e-18:
                continue
            old_x = x[j]
            aj = Aw[:, j]
            rho = float(np.dot(aj, r)) + col_sq[j] * old_x
            new_x = max(0.0, (rho - pen[j]) / col_sq[j])
            if new_x != old_x:
                r -= aj * (new_x - old_x)
                x[j] = new_x
                diff = abs(new_x - old_x)
                if diff > max_diff:
                    max_diff = diff
        if max_diff < tol:
            break
    return x


def solve_lasso_bootstrap(
    plume_counts: np.ndarray,
    plume_n_ip: np.ndarray,
    bg_counts: np.ndarray,
    bg_n_ip: np.ndarray,
    valid_mask: np.ndarray,
    lib: FragmentationLibrary,
    eps_sys: float = 0.03,
    n_boot: int = 100,
    rng: Optional[np.random.Generator] = None,
) -> SolverResult:
    """
    Solver B: L1-Regularized Non-Negative Sparse Solver with BIC lambda selection
    and Parametric Poisson+Background Bootstrap uncertainties.
    """
    if rng is None:
        rng = np.random.default_rng(42)

    y_p, y_b, y_net, sigma = _compute_rate_and_sigma(
        plume_counts, plume_n_ip, bg_counts, bg_n_ip, valid_mask, eps_sys=eps_sys
    )
    mask = valid_mask
    obs_sp = _observable_species_mask(lib, mask)
    w = 1.0 / sigma[mask]
    Aw = lib.A_density[mask, :] * w[:, None]
    Aw[:, ~obs_sp] = 0.0
    yw = y_net[mask] * w

    col_sq = np.sum(Aw * Aw, axis=0)
    col_norms = np.sqrt(np.maximum(col_sq, 1e-18))
    n_obs = int(mask.sum())

    # BIC selection over a grid of L1 penalties (normalized by column norms so lam is in sigma units)
    lam_grid = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]
    best_bic = float("inf")
    best_lam = 1.0
    best_x = np.zeros(len(lib.species), dtype=float)
    x_warm = None

    for lam in lam_grid:
        x_cand = _nn_lasso_cd(Aw, yw, lam, col_norms, col_sq, x_init=x_warm)
        x_warm = x_cand
        r = Aw @ x_cand - yw
        rss = float(np.dot(r, r))
        k_act = int(np.sum(x_cand > 1e-12))
        bic = rss + k_act * float(np.log(max(n_obs, 2)))
        if bic < best_bic:
            best_bic = bic
            best_lam = lam
            best_x = x_cand

    r_best = Aw @ best_x - yw
    chi2_red = float(np.dot(r_best, r_best)) / max(1, n_obs - int(np.sum(best_x > 1e-12)))

    # Parametric Poisson + systematic bootstrap
    n_sp = len(lib.species)
    boot_mixing = np.zeros((n_boot, n_sp), dtype=float)
    n_p_m = np.maximum(plume_n_ip[mask], 1.0)
    n_b_m = np.maximum(bg_n_ip[mask], 1.0)
    lam_p = np.maximum(plume_counts[mask], 0.0)
    lam_b = np.maximum(bg_counts[mask], 0.0)
    has_bg = bg_n_ip[mask] > 0

    for b in range(n_boot):
        c_p_b = rng.poisson(lam_p).astype(float)
        c_b_b = np.where(has_bg, rng.poisson(lam_b).astype(float), 0.0)
        # Include fractional calibration jitter
        sys_jit = rng.normal(0.0, eps_sys * np.maximum(y_p[mask], 0.0))
        y_net_b = (c_p_b / n_p_m) - np.where(has_bg, c_b_b / n_b_m, 0.0) + sys_jit
        x_b = _nn_lasso_cd(Aw, y_net_b * w, best_lam, col_norms, col_sq, x_init=best_x, max_iter=150)
        h2o_b = max(float(x_b[0]), 1e-12)
        boot_mixing[b, :] = x_b / h2o_b

    x_h2o = max(float(best_x[0]), 1e-12)
    mixing = best_x / x_h2o
    ci_low = np.percentile(boot_mixing, 2.5, axis=0)
    ci_high = np.percentile(boot_mixing, 97.5, axis=0)
    boot_std = np.std(boot_mixing, axis=0)
    boot_nonzero = np.mean(boot_mixing > 1e-12, axis=0)

    # Effective Z-score from bootstrap mean/std gated by nonzero frequency
    z_scores = np.where(
        (best_x > 0) & (boot_std > 1e-15),
        mixing / np.maximum(boot_std, 1e-15),
        0.0,
    )
    # Cap Z when bootstrap frequently zeros out a species
    z_scores = np.where(boot_nonzero < 0.5, np.minimum(z_scores, 1.5), z_scores)

    return SolverResult(
        solver_name="SolverB_LASSO_Bootstrap",
        species=lib.species,
        x_hat=best_x,
        mixing_ratios=mixing,
        z_scores=z_scores,
        ci_low=ci_low,
        ci_high=ci_high,
        chi2_red=chi2_red,
        extra={"best_lambda": best_lam, "boot_nonzero_frac": boot_nonzero.tolist()},
    )


def solve_bayesian_physics(
    plume_counts: np.ndarray,
    plume_n_ip: np.ndarray,
    bg_counts: np.ndarray,
    bg_n_ip: np.ndarray,
    valid_mask: np.ndarray,
    lib: FragmentationLibrary,
    v_kms: float = 8.0,
    source_mode: str = "CSN",
    eps_sys: float = 0.03,
    compute_profile_ul: bool = True,
    alpha_wall_fixed: Optional[float] = None,
) -> SolverResult:
    """
    Solver C: Quasi-Poisson Profile-Likelihood / MAP Solver with Explicit Physical Systematics:
      1. Flyby-velocity impact-fragmentation matrix A(v)
      2. Titanium-wall H2O -> H2 heterogeneous production alpha_wall(v) * x_H2O (CSN mode only)
      3. Exact Quasi-Poisson dispersion phi_m = 1 + (eps_sys^2 * plume_counts_m) + bg_var_ratio_m
         so low-count trace channels use exact Poisson statistics while high-count channels
         respect the 3% calibration uncertainty floor.
      4. Exact profile-likelihood deviance Delta D_j = 2 (ell_full - ell_{-j}) and 95% upper limits.
    """
    mask = valid_mask.copy()
    idx_valid = np.where(mask)[0]
    mz2_pos_arr = np.where(idx_valid == 1)[0]  # index of m/z 2 inside masked arrays
    has_mz2 = len(mz2_pos_arr) == 1
    mz2_pos = int(mz2_pos_arr[0]) if has_mz2 else -1

    A_v = build_velocity_adjusted_matrix(lib, v_kms=v_kms, source_mode=source_mode)
    obs_sp = _observable_species_mask(lib, mask)
    A_m = A_v[mask, :].copy()
    A_m[:, ~obs_sp] = 0.0
    n_p = np.maximum(plume_n_ip[mask], 1.0)
    c_p = np.maximum(plume_counts[mask], 0.0)
    n_b = np.maximum(bg_n_ip[mask], 1.0)
    has_bg = bg_n_ip[mask] > 0
    b_rate = np.where(has_bg, np.maximum(bg_counts[mask], 0.0) / n_b, 0.0)

    # Quasi-Poisson variance inflation factor per channel:
    # Var(c_p) = c_p (Poisson) + (eps_sys * c_p)^2 (calibration) + (n_p/n_b)^2 * c_b (bg uncertainty)
    var_bg_in_plume = np.where(has_bg, ((n_p / n_b) ** 2) * np.maximum(bg_counts[mask], 1.0), 0.0)
    var_tot = np.maximum(c_p, 1.0) + (eps_sys * c_p) ** 2 + var_bg_in_plume
    phi = np.maximum(1.0, var_tot / np.maximum(c_p, 1.0))

    # Effective Poisson counts & exposure so that exact Poisson deviance has variance var_tot!
    c_eff = c_p / phi
    n_eff = n_p / phi

    # Wall H2O -> H2 model in CSN mode
    is_csn = source_mode.upper() == "CSN"
    if alpha_wall_fixed is not None:
        alpha_fixed = float(alpha_wall_fixed) if is_csn else 0.0
        free_alpha = False
    else:
        # Physically motivated velocity-dependent prior mean for Ti-wall H2O -> H2 in CSN mode
        # (zero in OSNB mode where molecules do not thermalize on Ti walls)
        alpha_fixed = 0.0
        free_alpha = is_csn and has_mz2
        alpha_prior_mean = 0.002 + 0.0015 * max(0.0, v_kms - 7.0)
        alpha_prior_std = 0.0025 + 0.0005 * max(0.0, v_kms - 7.0)

    n_sp = len(lib.species)
    mu_floor = 1e-12

    def make_obj_and_grad(active_indices: np.ndarray, fixed_x_val: Optional[Tuple[int, float]] = None):
        A_sub = A_m[:, active_indices]
        n_sub = len(active_indices)
        h2o_sub_pos = int(np.where(active_indices == 0)[0][0]) if 0 in active_indices else -1
        b_plus_fixed = b_rate.copy()
        fixed_h2o_val = 0.0
        if fixed_x_val is not None:
            fj, fval = fixed_x_val
            b_plus_fixed = b_plus_fixed + A_m[:, fj] * fval
            if fj == 0:
                fixed_h2o_val = fval

        def obj_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
            x_sub = theta[:n_sub]
            alpha = theta[n_sub] if free_alpha else alpha_fixed

            mu = b_plus_fixed + A_sub @ x_sub
            x_h2o_val = x_sub[h2o_sub_pos] if h2o_sub_pos >= 0 else fixed_h2o_val
            if has_mz2 and (free_alpha or alpha_fixed > 0.0):
                mu[mz2_pos] += alpha * x_h2o_val

            mu_safe = np.maximum(mu, mu_floor)
            lam = n_eff * mu_safe
            # Poisson deviance / 2 = sum(lam - c_eff - c_eff * log(lam / max(c_eff, 1e-30)))
            # Up to constant in data: sum(lam - c_eff * log(lam))
            nll = float(np.sum(lam - np.where(c_eff > 0, c_eff * np.log(lam), 0.0)))

            # Gradient wrt mu: d(nll)/d(mu) = n_eff - c_eff / mu_safe
            d_mu = n_eff - (c_eff / mu_safe)
            grad = np.zeros_like(theta)
            grad[:n_sub] = A_sub.T @ d_mu
            if has_mz2 and (free_alpha or alpha_fixed > 0.0):
                if h2o_sub_pos >= 0:
                    grad[h2o_sub_pos] += d_mu[mz2_pos] * alpha
                if free_alpha:
                    grad[n_sub] = d_mu[mz2_pos] * x_h2o_val
                    # Gaussian prior on alpha
                    nll += 0.5 * ((alpha - alpha_prior_mean) / alpha_prior_std) ** 2
                    grad[n_sub] += (alpha - alpha_prior_mean) / (alpha_prior_std ** 2)

            return nll, grad

        return obj_and_grad

    # Initialize from weighted NNLS for fast, rock-solid convergence
    nnls_init = solve_nnls(plume_counts, plume_n_ip, bg_counts, bg_n_ip, valid_mask, lib, eps_sys=eps_sys)
    x0 = np.maximum(nnls_init.x_hat, 1e-9)
    x0[~obs_sp] = 0.0

    # Characteristic variable scales to eliminate L-BFGS-B Hessian ill-conditioning
    # (prevents x_H2O ~ 1e4 vs x_trace ~ 0.1 vs alpha ~ 1e-3 spanning 10^14 in curvature)
    h2o_ref = max(float(x0[0]), 1.0)
    x_scales = np.maximum(x0, 1e-4 * h2o_ref)
    x_scales = np.maximum(x_scales, 1e-4)
    alpha_scale = 0.01

    def solve_scaled(active_indices: np.ndarray, theta_init: np.ndarray, bounds_raw: List[Tuple[float, Optional[float]]],
                     fixed_x_val: Optional[Tuple[int, float]] = None, maxiter: int = 1000):
        n_sub = len(active_indices)
        sc = x_scales[active_indices].copy()
        if free_alpha:
            sc = np.append(sc, alpha_scale)
        obj_raw = make_obj_and_grad(active_indices, fixed_x_val=fixed_x_val)

        def obj_scaled(u: np.ndarray) -> Tuple[float, np.ndarray]:
            th = u * sc
            val, g = obj_raw(th)
            return val, g * sc

        u0 = theta_init / sc
        bnds_u = [(lo / s, None if hi is None else hi / s) for (lo, hi), s in zip(bounds_raw, sc)]
        res = minimize(
            obj_scaled,
            u0,
            method="L-BFGS-B",
            jac=True,
            bounds=bnds_u,
            options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": maxiter, "maxls": 40},
        )
        if not res.success:
            # Polish restart from best point found
            res = minimize(
                obj_scaled,
                res.x,
                method="L-BFGS-B",
                jac=True,
                bounds=bnds_u,
                options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": maxiter, "maxls": 50},
            )
        return res.x * sc, float(res.fun), bool(res.success)

    all_idx = np.arange(n_sp)
    if free_alpha:
        theta0 = np.append(x0, alpha_prior_mean)
        bounds_full = [(0.0, None) if obs_sp[k] else (0.0, 0.0) for k in range(n_sp)] + [(0.0, 0.25)]
    else:
        theta0 = x0
        bounds_full = [(0.0, None) if obs_sp[k] else (0.0, 0.0) for k in range(n_sp)]

    th_full, nll_full, opt_success = solve_scaled(all_idx, theta0, bounds_full, maxiter=1000)
    x_hat = np.maximum(th_full[:n_sp], 0.0)
    alpha_hat = float(th_full[n_sp]) if free_alpha else alpha_fixed

    # Compute reduced Quasi-Poisson deviance
    mu_hat = b_rate + A_m @ x_hat
    if has_mz2 and alpha_hat > 0.0:
        mu_hat[mz2_pos] += alpha_hat * x_hat[0]
    lam_hat = n_eff * np.maximum(mu_hat, mu_floor)
    dev_terms = np.where(c_eff > 0, c_eff * np.log(np.maximum(c_eff, 1e-30) / lam_hat) - (c_eff - lam_hat), lam_hat)
    deviance = 2.0 * float(np.sum(dev_terms))
    dof = max(1, int(mask.sum()) - int(np.sum(x_hat > 1e-9)) - (1 if free_alpha else 0))
    chi2_red = deviance / dof

    # Exact profile-likelihood deviance Delta D_j = 2 (nll_{-j} - nll_full)
    z_scores = np.zeros(n_sp, dtype=float)
    ci_low = np.zeros(n_sp, dtype=float)
    ci_high = np.zeros(n_sp, dtype=float)
    x_h2o = max(float(x_hat[0]), 1e-12)
    mixing = x_hat / x_h2o

    # Hessian diagonal / Fisher information approximation for fast step sizing
    inv_var_mu = n_eff / np.maximum(mu_hat, 1e-6)
    fisher_diag = np.sum((A_m ** 2) * inv_var_mu[:, None], axis=0)

    for j in range(n_sp):
        if not obs_sp[j]:
            z_scores[j] = 0.0
            ci_low[j] = 0.0
            ci_high[j] = float("nan")
            continue
        sub_idx = np.delete(all_idx, j)
        bnds_sub = [(0.0, None) if obs_sp[k] else (0.0, 0.0) for k in sub_idx]
        if free_alpha:
            th0_m = np.append(np.delete(x_hat, j), alpha_hat)
            bnds_m = bnds_sub + [(0.0, 0.25)]
        else:
            th0_m = np.delete(x_hat, j)
            bnds_m = bnds_sub

        if x_hat[j] > 1e-12:
            _, nll_m, _ = solve_scaled(sub_idx, th0_m, bnds_m, fixed_x_val=(j, 0.0), maxiter=500)
            delta_d = max(0.0, 2.0 * (nll_m - nll_full))
            # Cracking-pattern consistency checks (rejects single-channel spikes / unmodeled interferents):
            # Uses EXACT total-count Poisson deviance (S_tot_obs vs S_tot_pred) so that overlapping
            # high-count species (e.g. CO at m/z 28 overlapping CO2's 6.8% fragment) never falsely
            # zero out a genuine detection, while empty base/secondary channels are rejected cleanly.
            col_j = A_m[:, j]
            base_pos = int(np.argmax(col_j))
            base_val = float(col_j[base_pos])
            if base_val > 0.0:
                # (1) Base-peak total-count consistency check (requires >25% fractional deficit)
                b_j_pred = float(n_eff[base_pos] * base_val * x_hat[j])
                b_tot_pred = float(n_eff[base_pos] * mu_hat[base_pos])
                b_tot_obs = float(c_eff[base_pos])
                if b_j_pred >= 3.0 and b_tot_obs < 0.75 * b_tot_pred:
                    d_miss_b = 2.0 * (
                        (b_tot_obs * np.log(max(b_tot_obs, 1e-12) / b_tot_pred) if b_tot_obs > 0 else 0.0)
                        - (b_tot_obs - b_tot_pred)
                    )
                    if d_miss_b > 6.63:
                        delta_d = 0.0

                # (2) Secondary-fragment total-count consistency check (requires >25% fractional deficit)
                sec_mask = (np.arange(len(col_j)) != base_pos) & (col_j >= 0.05 * base_val)
                if delta_d > 0.0 and np.any(sec_mask):
                    s_j_pred = float(np.sum(n_eff[sec_mask] * col_j[sec_mask] * x_hat[j]))
                    s_tot_pred = float(np.sum(n_eff[sec_mask] * mu_hat[sec_mask]))
                    s_tot_obs = float(np.sum(c_eff[sec_mask]))
                    if s_j_pred >= 3.0 and s_tot_obs < 0.75 * s_tot_pred:
                        d_miss = 2.0 * (
                            (s_tot_obs * np.log(max(s_tot_obs, 1e-12) / s_tot_pred) if s_tot_obs > 0 else 0.0)
                            - (s_tot_obs - s_tot_pred)
                        )
                        if d_miss > 4.5:
                            delta_d = 0.0
                        elif d_miss > 2.5:
                            delta_d = max(0.0, delta_d - 3.0 * d_miss)
            z_scores[j] = float(np.sqrt(delta_d))
            se_j = x_hat[j] / max(z_scores[j], 1e-4) if z_scores[j] > 0.2 else 1.0 / np.sqrt(max(fisher_diag[j], 1e-12))
            ci_low[j] = max(0.0, (x_hat[j] - 1.96 * se_j) / x_h2o)
            ci_high[j] = (x_hat[j] + 1.96 * se_j) / x_h2o
        else:
            z_scores[j] = 0.0
            ci_low[j] = 0.0
            se_j = 1.0 / np.sqrt(max(fisher_diag[j], 1e-12))
            ci_high[j] = (1.96 * se_j) / x_h2o

        # Refine 95% profile-likelihood upper limit for trace non-detections when requested
        if compute_profile_ul and z_scores[j] < 4.0 and j != 0:
            # Find x_ul where 2*(nll(x_ul) - nll_full) = 3.841 (95% chi2_1)
            step = max(se_j, x_hat[j] * 0.5, 1e-6 * x_h2o)
            lo = x_hat[j]
            hi = lo + 2.0 * step
            for _ in range(10):
                _, nll_hi, _ = solve_scaled(sub_idx, th0_m, bnds_m, fixed_x_val=(j, hi), maxiter=300)
                d_hi = 2.0 * (nll_hi - nll_full)
                if d_hi >= 3.841:
                    break
                lo = hi
                hi *= 2.0
            # Bisection (6 steps -> ~1.5% precision on UL)
            for _ in range(6):
                mid = 0.5 * (lo + hi)
                _, nll_mid, _ = solve_scaled(sub_idx, th0_m, bnds_m, fixed_x_val=(j, mid), maxiter=250)
                d_mid = 2.0 * (nll_mid - nll_full)
                if d_mid >= 3.841:
                    hi = mid
                else:
                    lo = mid
            ci_high[j] = hi / x_h2o

    return SolverResult(
        solver_name="SolverC_Bayesian_Physics",
        species=lib.species,
        x_hat=x_hat,
        mixing_ratios=mixing,
        z_scores=z_scores,
        ci_low=ci_low,
        ci_high=ci_high,
        chi2_red=chi2_red,
        wall_h2_alpha=alpha_hat,
        extra={"nll_full": nll_full, "opt_success": opt_success, "v_kms": v_kms, "source_mode": source_mode},
    )


def fit_multi_flyby_h2_wall(
    velocities_kms: np.ndarray,
    apparent_h2_h2o: np.ndarray,
    sigma_h2_h2o: np.ndarray,
    v_ref: float = 7.0,
) -> Dict[str, float]:
    """
    Regress apparent CSN H2/H2O against flyby speed excess (v - v_ref) to separate
    velocity-independent native plume H2 (intercept at v -> 0 or v_ref) from
    velocity-dependent Ti-wall H2O -> H2 heterogeneous production:
        (H2 / H2O)_app(v) = f_native + slope * max(0, v - v_ref)
    Note: At v = 0, wall impact energy -> 0, so intercept at v = 0 is the strict
    linear extrapolation; we report both intercept at v = 0 and slope per (km/s).
    """
    v = np.asarray(velocities_kms, dtype=float)
    y = np.asarray(apparent_h2_h2o, dtype=float)
    s = np.maximum(np.asarray(sigma_h2_h2o, dtype=float), 1e-6)
    w = 1.0 / (s ** 2)

    # Linear weighted least squares: y = a + b * v
    X = np.column_stack([np.ones_like(v), v])
    XtW = X.T * w[None, :]
    cov = np.linalg.pinv(XtW @ X)
    beta = cov @ (XtW @ y)
    a_v0, b_slope = float(beta[0]), float(beta[1])
    se_a = float(np.sqrt(max(cov[0, 0], 1e-18)))
    se_b = float(np.sqrt(max(cov[1, 1], 1e-18)))

    # Also compute excess-velocity model y = a_vref + b_ex * max(0, v - v_ref)
    v_ex = np.maximum(0.0, v - v_ref)
    X_ex = np.column_stack([np.ones_like(v), v_ex])
    XtW_ex = X_ex.T * w[None, :]
    cov_ex = np.linalg.pinv(XtW_ex @ X_ex)
    beta_ex = cov_ex @ (XtW_ex @ y)
    a_vref, b_ex = float(beta_ex[0]), float(beta_ex[1])
    se_a_vref = float(np.sqrt(max(cov_ex[0, 0], 1e-18)))
    se_b_ex = float(np.sqrt(max(cov_ex[1, 1], 1e-18)))

    # Chi2 of linear fit
    resid = y - (a_v0 + b_slope * v)
    chi2 = float(np.sum((resid / s) ** 2))
    dof = max(1, len(v) - 2)

    return {
        "native_h2_v0": a_v0,
        "native_h2_v0_se": se_a,
        "slope_per_kms": b_slope,
        "slope_per_kms_se": se_b,
        "slope_z": b_slope / max(se_b, 1e-12),
        "native_h2_vref": a_vref,
        "native_h2_vref_se": se_a_vref,
        "slope_ex_per_kms": b_ex,
        "slope_ex_se": se_b_ex,
        "chi2_red": chi2 / dof,
    }
