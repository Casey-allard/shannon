#!/usr/bin/env python3
"""
Stage 41 Move 1 — Shared Zero-Trust Certification Utilities (`m1_cert_utils.py`).

Implements mathematically rigorous IEEE-754 float64 Certified Cholesky PSD verification
(Higham Lemma 3.5 / Rump 2006) — NEVER relying on eigen-clipping alone:
  1. `certify_psd_shift(M)`: proves `M + eps_cert * I >= 0` in exact real arithmetic.
  2. `certify_strict_pd(M)`: shifts `M -> M_cert = M + shift * I` and verifies via
     Cholesky of `M_cert - margin * I` that `lambda_min(M_cert) >= margin - err_spec > 0`
     in exact real arithmetic!
  3. Exact dual UB calculators for BOTH:
     - `#17` PSD-first l1-slack bound (valid for Las_2^+ and Las_2^signed), AND
     - `Opus §2.4` affine-first trace bound (using the exact D_ell Lovasz trace bound!).
"""
import math
import numpy as np

UNIT_ROUNDOFF = 2.0 ** (-53)  # IEEE-754 float64 u = 1.1102230246251565e-16


def _cholesky_error_bound(M_s: np.ndarray, L: np.ndarray, extra_diag_err: np.ndarray | None = None) -> float:
    """
    Rigorous upper bound on ||(M_s - L @ L.T)_exact||_2 via Higham Lemma 3.5.
    M_s and L are exact float64 matrices; (L @ L.T)_exact is the exact real matrix product.
    """
    d = M_s.shape[0]
    u = UNIT_ROUNDOFF
    gamma_d = (d * u) / (1.0 - d * u)
    P = L @ L.T
    absL = np.abs(L)
    absP = absL @ absL.T
    # Entrywise exact bound: |(M_s - L L^T)_exact| <= |fl(M_s - P)| + u|M_s| + (1+u) gamma_d |L||L|^T
    E = np.abs(M_s - P) + u * np.abs(M_s) + ((1.0 + u) * gamma_d) * absP
    if extra_diag_err is not None:
        E[np.diag_indices(d)] += extra_diag_err
    # Safety factor 1.02 covers rounding inside evaluating E, Fro, and row sums itself (d*u << 1e-11)
    frob_b = float(np.linalg.norm(E, "fro"))
    inf_b = float(np.max(np.sum(E, axis=1)))
    return 1.02 * min(frob_b, inf_b)


def certify_psd_shift(M: np.ndarray) -> dict:
    """
    Given an exact float64 symmetric matrix M, find and prove by IEEE-754 Certified Cholesky
    an explicit non-negative `eps_cert >= 0` such that the EXACT real matrix satisfies:
        M + eps_cert * I >= 0.
    """
    M = np.asarray(M, dtype=np.float64)
    M = 0.5 * (M + M.T)
    d = M.shape[0]
    if d == 0:
        return {"eps_cert": 0.0, "raw_min_eig": 0.0, "err_spec": 0.0, "delta_tried": 0.0, "ok": True}
    raw_me = float(np.linalg.eigvalsh(M)[0])
    frob = max(float(np.linalg.norm(M, "fro")), 1.0)
    u = UNIT_ROUNDOFF

    # Try zero shift first if strictly PD!
    if raw_me > 1e-12 * frob:
        try:
            L = np.linalg.cholesky(M)
            err = _cholesky_error_bound(M, L)
            if raw_me > 2.0 * err:
                # Re-verify strict PD: M - margin*I = L L^T + E => M >= (margin - err)*I > 0!
                margin = 0.5 * raw_me
                M_sub = M.copy()
                M_sub[np.diag_indices(d)] -= margin
                try:
                    Ls = np.linalg.cholesky(M_sub)
                    diag_r = u * (np.abs(np.diag(M)) + margin)
                    errs = _cholesky_error_bound(M_sub, Ls, extra_diag_err=diag_r)
                    if margin > errs:
                        return {
                            "eps_cert": 0.0,
                            "certified_min_eig_lb": margin - errs,
                            "raw_min_eig": raw_me,
                            "err_spec": errs,
                            "delta_tried": 0.0,
                            "ok": True,
                        }
                except np.linalg.LinAlgError:
                    pass
            return {
                "eps_cert": err,
                "certified_min_eig_lb": -err,
                "raw_min_eig": raw_me,
                "err_spec": err,
                "delta_tried": 0.0,
                "ok": True,
            }
        except np.linalg.LinAlgError:
            pass

    delta = max(0.0, -raw_me) + max(1e-13 * frob, 1e-15)
    for _ in range(25):
        M_s = M.copy()
        M_s[np.diag_indices(d)] += delta
        try:
            L = np.linalg.cholesky(M_s)
            diag_r = u * (np.abs(np.diag(M)) + delta)
            err = _cholesky_error_bound(M_s, L, extra_diag_err=diag_r)
            eps_cert = delta + err
            return {
                "eps_cert": eps_cert,
                "certified_min_eig_lb": -eps_cert,
                "raw_min_eig": raw_me,
                "err_spec": err,
                "delta_tried": delta,
                "ok": True,
            }
        except np.linalg.LinAlgError:
            delta = max(delta * 4.0, 1e-12 * frob)
    raise RuntimeError(f"Certified Cholesky failed to converge for dim={d}, raw_me={raw_me}")


def make_strictly_pd_certified(Z: np.ndarray) -> tuple[np.ndarray, dict]:
    """
    Take a candidate dual block Z (symmetric float64), project + shift slightly so that
    the returned exact float64 matrix Z_cert is MATHEMATICALLY PROVED strictly PSD
    (`lambda_min(Z_cert) > 0`) via zero-shift Certified Cholesky of `Z_cert - margin*I`!
    Never relies on eigen-clipping alone.
    """
    Z = 0.5 * (Z + Z.T)
    d = Z.shape[0]
    if d == 0:
        return Z.copy(), {"certified_min_eig_lb": 0.0, "shift_added": 0.0, "ok": True}
    ev, V = np.linalg.eigh(Z)
    frob = max(float(np.linalg.norm(Z, "fro")), 1e-15)
    # Clip negative eigenvalues, then add tiny strict safety floor and PROVE PD via Cholesky!
    ev_pos = np.maximum(ev, 0.0)
    Z_pos = (V * ev_pos) @ V.T
    Z_pos = 0.5 * (Z_pos + Z_pos.T)

    # If Z_pos is identically zero (e.g., inactive/dropped block), exact 0 matrix is trivially PSD!
    if float(np.max(np.abs(Z_pos))) == 0.0:
        return np.zeros_like(Z), {"certified_min_eig_lb": 0.0, "shift_added": 0.0, "zero_block": True, "ok": True}

    u = UNIT_ROUNDOFF
    shift = max(1e-12 * frob, 1e-15)
    for _ in range(25):
        Z_c = Z_pos.copy()
        Z_c[np.diag_indices(d)] += shift
        margin = 0.5 * shift
        M_sub = Z_c.copy()
        M_sub[np.diag_indices(d)] -= margin
        try:
            Ls = np.linalg.cholesky(M_sub)
            diag_r = u * (np.abs(np.diag(Z_c)) + margin)
            errs = _cholesky_error_bound(M_sub, Ls, extra_diag_err=diag_r)
            if margin > errs:
                return Z_c, {
                    "certified_min_eig_lb": margin - errs,
                    "shift_added": shift,
                    "err_spec": errs,
                    "zero_block": False,
                    "ok": True,
                }
        except np.linalg.LinAlgError:
            pass
        shift *= 4.0
    raise RuntimeError(f"make_strictly_pd_certified failed for dim={d}, frob={frob}")


def certify_dual_psd_first_l1(
    N: int,
    Z00: float,
    g_all: np.ndarray,
    k_of_orb: np.ndarray,
    signed: bool = False,
    g_round_err: float = 0.0,
) -> dict:
    """
    Zero-solver-trust `#17` PSD-first l1-slack dual upper bound.
    Requires Z_cert >= 0 already proved by `make_strictly_pd_certified`!
    g_all[o] = <Z_cert, A_o>, with orbit 0 being singleton y_1 (k=1).
    g_round_err >= sum_o |round_err(g_o)| accounts rigorously for float64 backward-pass rounding.
    """
    g0 = float(g_all[0])
    if not signed:
        pos_other = float(np.sum(np.maximum(g_all[1:], 0.0)))
        l1_ratio = pos_other / abs(g0) if abs(g0) > 1e-30 else float("inf")
        max_viol = float(np.max(g_all[1:])) if len(g_all) > 1 else 0.0
    else:
        mask_k2 = (k_of_orb == 2)
        mask_k34 = (k_of_orb >= 3)
        pos_k2 = float(np.sum(np.maximum(g_all[mask_k2], 0.0)))
        abs_k34 = float(np.sum(np.abs(g_all[mask_k34])))
        pos_other = pos_k2 + abs_k34
        l1_ratio = pos_other / abs(g0) if abs(g0) > 1e-30 else float("inf")
        max_viol = max(
            float(np.max(np.maximum(g_all[mask_k2], 0.0))) if np.any(mask_k2) else 0.0,
            float(np.max(np.abs(g_all[mask_k34]))) if np.any(mask_k34) else 0.0,
        )
    denom = -(g0 + pos_other + g_round_err)
    ub_cert = (float(N) * Z00 / denom) if denom > 1e-15 else float("inf")
    ub_raw = (float(N) * Z00 / (-g0)) if -g0 > 1e-15 else float("inf")
    return {
        "ub_psd_l1_cert": ub_cert,
        "ub_raw": ub_raw,
        "Z00": Z00,
        "g0": g0,
        "slack_l1": pos_other,
        "slack_l1_ratio": l1_ratio,
        "max_slack_viol": max_viol,
        "g_round_err": g_round_err,
        "passes_1e4_guardrail": bool(l1_ratio < 1e-4),
    }


def certify_dual_affine_trace(
    N: int,
    vartheta: float,
    Z00_aff: float,
    eps_max_scaled: float,
    gamma1: float,
    gamma2: float,
    pair_trace_coeff: float,
    g_res_all: np.ndarray,
    k_of_orb: np.ndarray,
    signed: bool = False,
) -> dict:
    """
    Zero-solver-trust `Opus §2.4` affine-first trace bound in D_ell-preconditioned coordinates!
    Exact trace bound on D_ell M_2(y) D_ell:
        Tr(D_ell M_2(y) D_ell) <= 1 + (gamma1^2 + pair_trace_coeff * (vartheta - 1) * gamma2^2) * (N y_1),
    where pair_trace_coeff = 1.0 for ordered swap-even (G_27) and 0.5 for unordered (C_7).
    Also absorbs any residual float64 affine error `g_res_all` via 0 <= y_2 <= y_1, |y_{3,4}| <= y_1!
    """
    g0 = float(g_res_all[0])  # target is -N
    if not signed:
        slack_res = float(np.sum(np.maximum(g_res_all[1:], 0.0)))
    else:
        mask_k2 = (k_of_orb == 2)
        mask_k34 = (k_of_orb >= 3)
        slack_res = float(np.sum(np.maximum(g_res_all[mask_k2], 0.0))) + float(np.sum(np.abs(g_res_all[mask_k34])))
    tr_slope = (gamma1 ** 2) + pair_trace_coeff * (vartheta - 1.0) * (gamma2 ** 2)
    # 0 <= Z00_aff + eps_max + y_1 * (g0 + slack_res + N * eps_max * tr_slope)
    # => N y_1 <= (Z00_aff + eps_max) / ( -(g0 + slack_res)/N - eps_max * tr_slope )
    denom = -(g0 + slack_res) / float(N) - eps_max_scaled * tr_slope
    ub_trace = ((Z00_aff + eps_max_scaled) / denom) if denom > 1e-15 else float("inf")
    return {
        "ub_affine_trace_cert": ub_trace,
        "Z00_aff": Z00_aff,
        "eps_max_scaled": eps_max_scaled,
        "trace_slope": tr_slope,
        "affine_res_l1_over_N": slack_res / float(N),
        "g0_over_N": g0 / float(N),
    }
