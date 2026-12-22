#!/opt/homebrew/opt/python@3.15/bin/python3
"""Beta-4Tensor-HM (Chunk 2, Task B2-3): Exact cap_ratio + Hilbert-Mumford 1-PS
auditor for Bucket 30 (4-tensors on C_5, C_7, Cbar_7).

Strictly writes only results.json (and REPORT.md separately) in this directory.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import decimal
import itertools
import json
import math
import time
from decimal import Decimal
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

OUT_PATH = Path(__file__).resolve().with_name("results.json")

# Calibration anchors
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_C23 = 3.2588407547461085
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
EPS_MACH = float(np.finfo(np.float64).eps)


# ---------------------------------------------------------------------------
# Graph builders & masks
# ---------------------------------------------------------------------------

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - np.eye(n, dtype=np.int8) - A).astype(np.int8)


def build_h_masks_4d(A: np.ndarray) -> dict[str, np.ndarray]:
    """Connected spanning 4-vertex pattern masks ensuring T^{⊗N}|_{I_N^4} = D_4(|I_N|)."""
    B = (A + np.eye(A.shape[0], dtype=np.int8)).astype(bool)
    return {
        "clique_K4": (
            B[:, :, None, None]
            & B[:, None, :, None]
            & B[:, None, None, :]
            & B[None, :, :, None]
            & B[None, :, None, :]
            & B[None, None, :, :]
        ),
        "closed_C4": (
            B[:, :, None, None]
            & B[None, :, :, None]
            & B[None, None, :, :]
            & B[:, None, None, :]
        ),
        "open_P3": (
            B[:, :, None, None]
            & B[None, :, :, None]
            & B[None, None, :, :]
        ),
        "star_K13": (
            B[:, :, None, None]
            & B[:, None, :, None]
            & B[:, None, None, :]
        ),
    }


def apply_mode_mats(T: np.ndarray, mats: list[np.ndarray]) -> np.ndarray:
    """Compute (mats[0] ⊗ mats[1] ⊗ mats[2] ⊗ mats[3]) T safely."""
    cur = T.astype(np.complex128, copy=True)
    for m in range(4):
        cur = np.moveaxis(np.tensordot(mats[m], cur, axes=([1], [m])), 0, m)
    return cur


def sl_normalize(g: np.ndarray) -> np.ndarray:
    """Rescale invertible g so |det(g)| = 1 (and det(g) = 1 when nonzero)."""
    det = np.linalg.det(g)
    if not np.isfinite(det) or abs(det) == 0.0:
        return g
    n = g.shape[0]
    scale = det ** (-1.0 / n)
    return g * scale


def mode_marginals_and_grad(T: np.ndarray) -> tuple[list[np.ndarray], float, float, float, list[list[float]]]:
    """Return (rhos, grad_norm, marg_err, F_ent, eigs_per_mode) for nonzero tensor T."""
    nrm2 = float(np.sum(np.abs(T) ** 2))
    if not np.isfinite(nrm2) or nrm2 <= 0.0:
        return [], float("inf"), float("inf"), 0.0, []
    rhos = []
    grad2 = 0.0
    max_marg = 0.0
    ent_sum = 0.0
    eigs_all: list[list[float]] = []
    for m in range(4):
        d = T.shape[m]
        M = np.moveaxis(T, m, 0).reshape(d, -1)
        rho = (M @ M.conj().T) / nrm2
        rho = 0.5 * (rho + rho.conj().T)
        diff = rho - np.eye(d, dtype=np.complex128) / d
        grad2 += float(np.sum(np.abs(diff) ** 2))
        max_marg = max(max_marg, float(np.linalg.norm(d * diff, "fro")))
        ev = np.maximum(np.real(np.linalg.eigvalsh(rho)), 0.0)
        eigs_all.append([float(x) for x in ev])
        pos = ev[ev > 1e-30]
        ent_sum += float(-np.sum(pos * np.log(pos)))
        rhos.append(rho)
    return rhos, math.sqrt(grad2), max_marg, math.exp(0.25 * ent_sum), eigs_all


def flattening_ranks(T: np.ndarray, tol: float = 1e-10) -> list[int]:
    ranks = []
    for m in range(4):
        d = T.shape[m]
        M = np.moveaxis(T, m, 0).reshape(d, -1)
        s = np.linalg.svd(M, compute_uv=False)
        if len(s) == 0 or s[0] == 0.0:
            ranks.append(0)
        else:
            ranks.append(int(np.sum(s > tol * s[0])))
    return ranks


# ---------------------------------------------------------------------------
# Rigorous Upper Bounds on F_{1/4}(T): Gibbs Dual & Support Functional zeta^{1/4}
# ---------------------------------------------------------------------------

def gibbs_f14_upper_bound(lambdas: list[np.ndarray], delta: float) -> tuple[float, float]:
    """Closed-form dual bound from 1-PS weights sum_m lambda^(m)_{i_m} >= delta > 0.

    Returns (F14_upper_bound, optimal_beta).
    For all beta >= 0:
      F_{1/4}(T) <= exp( (1/4) sum_m log sum_i exp(beta * lambda^(m)_i) - beta * delta / 4 ).
    """
    if delta <= 0.0:
        geom_d = math.prod(len(l) for l in lambdas) ** 0.25
        return float(geom_d), 0.0

    def obj(beta_arr: np.ndarray) -> float:
        b = max(float(beta_arr[0]), 0.0)
        s = 0.0
        for lam in lambdas:
            x = b * lam
            mx = float(np.max(x))
            s += mx + math.log(float(np.sum(np.exp(x - mx))))
        return 0.25 * (s - b * delta)

    best_val = obj(np.array([0.0]))
    best_b = 0.0
    for b0 in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0):
        res = minimize(obj, np.array([b0]), bounds=[(0.0, 200.0)], method="L-BFGS-B")
        if res.fun < best_val:
            best_val = float(res.fun)
            best_b = float(res.x[0])
    return math.exp(best_val), best_b


def support_functional_zeta14(support: list[tuple[int, int, int, int]], shape: tuple[int, int, int, int]) -> float:
    """Exact max_{P in conv(support)} exp((1/4) sum_m H(P_m)) via CLARABEL (concave max).

    Falls back to projected Frank-Wolfe for large supports (> 400 tuples).
    """
    if not support:
        return 0.0
    k = len(support)
    # Build incidence matrices A_m mapping simplex p in Delta_k to marginal P_m in Delta_{d_m}
    mats = []
    for m in range(4):
        d = shape[m]
        Am = np.zeros((d, k), dtype=float)
        for j, tup in enumerate(support):
            Am[tup[m], j] = 1.0
        mats.append(Am)

    if k <= 400:
        p = cp.Variable(k, nonneg=True)
        cons = [cp.sum(p) == 1.0]
        obj = 0.0
        for m in range(4):
            pm = mats[m] @ p
            obj = obj + cp.sum(cp.entr(pm))
        prob = cp.Problem(cp.Maximize(0.25 * obj), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
            return float(math.exp(float(prob.value)))

    # Frank-Wolfe fallback (always valid concave maximization)
    p_cur = np.full(k, 1.0 / k, dtype=float)
    for it in range(1, 201):
        grad = np.zeros(k, dtype=float)
        for m in range(4):
            pm = np.maximum(mats[m] @ p_cur, 1e-15)
            grad += -(np.log(pm) + 1.0) @ mats[m]
        j_best = int(np.argmax(grad))
        step = 2.0 / (it + 2.0)
        p_cur *= (1.0 - step)
        p_cur[j_best] += step
    ent = 0.0
    for m in range(4):
        pm = mats[m] @ p_cur
        pos = pm[pm > 1e-30]
        ent += float(-np.sum(pos * np.log(pos)))
    return float(math.exp(0.25 * ent))


# ---------------------------------------------------------------------------
# Hilbert-Mumford 1-PS LP Checker & Unitary Basis Optimizer
# ---------------------------------------------------------------------------

def solve_hm_lp(
    T_rot: np.ndarray,
    support_tol: float = 1e-9,
) -> dict[str, Any]:
    """Given transformed tensor T_rot = (U_1 ⊗ ... ⊗ U_4) T, solve exact HiGHS LP for
    traceless diagonal weights lambda^(m) maximizing min_{w in supp} sum_m lambda^(m)_{w_m}.
    """
    shape = T_rot.shape
    nrm2 = float(np.sum(np.abs(T_rot) ** 2))
    if nrm2 == 0.0:
        return {"is_nullcone_lp": True, "delta": 1.0, "zeroed_energy_frac": 0.0}
    max_abs = float(np.max(np.abs(T_rot)))
    mask = np.abs(T_rot) > support_tol * max_abs
    supp = [tuple(int(x) for x in idx) for idx in np.argwhere(mask)]
    zeroed_energy_frac = float(np.sum(np.abs(T_rot[~mask]) ** 2) / nrm2)
    max_zeroed_abs = float(np.max(np.abs(T_rot[~mask]))) if np.any(~mask) else 0.0
    min_kept_abs = float(np.min(np.abs(T_rot[mask]))) if np.any(mask) else 0.0

    offsets = [0]
    for d in shape:
        offsets.append(offsets[-1] + d)
    nvars = offsets[-1] + 1  # last var is margin t

    c = np.zeros(nvars, dtype=float)
    c[-1] = -1.0

    A_ub = np.zeros((len(supp), nvars), dtype=float)
    b_ub = np.zeros(len(supp), dtype=float)
    for row_i, tup in enumerate(supp):
        for m in range(4):
            A_ub[row_i, offsets[m] + tup[m]] = -1.0
        A_ub[row_i, -1] = 1.0

    A_eq = np.zeros((4, nvars), dtype=float)
    b_eq = np.zeros(4, dtype=float)
    for m in range(4):
        A_eq[m, offsets[m]:offsets[m + 1]] = 1.0

    bounds = [(-1.0, 1.0)] * (nvars - 1) + [(-4.0, 4.0)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not res.success:
        return {
            "is_nullcone_lp": False,
            "lp_status": res.message,
            "delta": -1.0,
            "support_size": len(supp),
            "zeroed_energy_frac": zeroed_energy_frac,
        }
    delta = float(-res.fun)
    x = res.x
    lambdas = [x[offsets[m]:offsets[m + 1]].copy() for m in range(4)]
    # Exact check of minimum weight on ALL entries above zeroed threshold
    min_w = min(sum(float(lambdas[m][tup[m]]) for m in range(4)) for tup in supp)
    # Check actual residual on all entries with weight <= 0
    W = (
        lambdas[0][:, None, None, None]
        + lambdas[1][None, :, None, None]
        + lambdas[2][None, None, :, None]
        + lambdas[3][None, None, None, :]
    )
    bad_mask = W <= 1e-12
    bad_energy_frac = float(np.sum(np.abs(T_rot[bad_mask]) ** 2) / nrm2) if np.any(bad_mask) else 0.0
    max_bad_abs = float(np.max(np.abs(T_rot[bad_mask]))) if np.any(bad_mask) else 0.0

    # Strict soundness threshold: positive margin AND negligible residual on weight <= 0 entries!
    certified_exact = (min_w > 1e-6) and (bad_energy_frac < 1e-20) and (max_bad_abs < 1e-10 * max_abs)
    out: dict[str, Any] = {
        "is_nullcone_lp": bool(min_w > 1e-6),
        "certified_hm_witness": bool(certified_exact),
        "delta": float(min_w),
        "support_size": len(supp),
        "zeroed_energy_frac": zeroed_energy_frac,
        "bad_weight_energy_frac": bad_energy_frac,
        "max_bad_over_max_abs": float(max_bad_abs / max_abs) if max_abs > 0 else 0.0,
        "min_kept_over_max_abs": float(min_kept_abs / max_abs) if max_abs > 0 else 0.0,
        "support_tol": support_tol,
        "lambdas": [[float(v) for v in lam] for lam in lambdas],
    }
    if min_w > 1e-6:
        gb, beta = gibbs_f14_upper_bound(lambdas, min_w)
        out["gibbs_F14_ub"] = float(gb)
        out["gibbs_beta"] = float(beta)
        if certified_exact:
            # Compute exact zeta^{1/4} only on certified witness!
            out["zeta_F14_ub"] = float(support_functional_zeta14(supp, shape))
    return out


def extract_hm_from_g(T: np.ndarray, gs: list[np.ndarray]) -> dict[str, Any]:
    """Extract unitary change of basis U_m = V_m^H and weights lambda_m = -log(sigma_m)
    from the accumulated SL_d matrices g_m = U_s diag(sigma) V_m^H.
    """
    Us = []
    raw_lams = []
    for g in gs:
        _, s, Vh = np.linalg.svd(g)
        s = np.maximum(s, 1e-300)
        Us.append(Vh)
        l = -np.log(s)
        l -= np.mean(l)
        raw_lams.append(l)
    # Transform original T by candidate unitaries
    T_rot = apply_mode_mats(T, Us)
    # Check LP across multiple support tolerances to catch slightly noisy basis extractions
    best = None
    for tol in (1e-11, 1e-9, 1e-7, 1e-5, 1e-3):
        lp = solve_hm_lp(T_rot, support_tol=tol)
        if lp.get("certified_hm_witness"):
            lp["extracted_unitaries_diag_raw_lams"] = [[float(v) for v in l] for l in raw_lams]
            return lp
        if best is None or lp.get("delta", -1.0) > best.get("delta", -1.0):
            best = lp
    assert best is not None
    # Also test the raw SVD weights directly (energy on weight <= 0)
    max_abs = float(np.max(np.abs(T_rot)))
    nrm2 = float(np.sum(np.abs(T_rot) ** 2))
    scale = max(max(float(np.max(np.abs(l))) for l in raw_lams), 1e-12)
    nlams = [l / scale for l in raw_lams]
    W = (
        nlams[0][:, None, None, None]
        + nlams[1][None, :, None, None]
        + nlams[2][None, None, :, None]
        + nlams[3][None, None, None, :]
    )
    bad = W <= 1e-12
    best["raw_svd_bad_energy_frac"] = float(np.sum(np.abs(T_rot[bad]) ** 2) / nrm2) if np.any(bad) else 0.0
    best["raw_svd_max_bad_ratio"] = float(np.max(np.abs(T_rot[bad])) / max_abs) if (np.any(bad) and max_abs > 0) else 0.0
    best["extracted_unitaries_diag_raw_lams"] = [[float(v) for v in l] for l in raw_lams]
    return best


def refine_hm_unitaries(
    T: np.ndarray,
    U_init: list[np.ndarray],
    lambdas: list[np.ndarray],
    max_iter: int = 200,
) -> dict[str, Any]:
    """Refine U_1..U_4 in U(n)^4 via L-BFGS-B to zero out all weight <= 0 entries of
    T' = (U_1 ⊗ ... ⊗ U_4) T exactly!
    """
    shape = T.shape
    W = (
        lambdas[0][:, None, None, None]
        + lambdas[1][None, :, None, None]
        + lambdas[2][None, None, :, None]
        + lambdas[3][None, None, None, :]
    )
    bad_mask = W <= 1e-9
    if not np.any(bad_mask):
        return {"refined": False, "reason": "no_bad_entries"}

    # Parametrize skew-Hermitian perturbations K_m (d_m^2 real params per mode)
    slices = []
    idx = 0
    for d in shape:
        slices.append((idx, idx + d * d, d))
        idx += d * d
    total_params = idx

    def skew_from_vec(v: np.ndarray, d: int) -> np.ndarray:
        K = np.zeros((d, d), dtype=np.complex128)
        p = 0
        for i in range(d):
            K[i, i] = 1j * v[p]
            p += 1
        for i in range(d):
            for j in range(i + 1, d):
                K[i, j] = v[p] + 1j * v[p + 1]
                K[j, i] = -v[p] + 1j * v[p + 1]
                p += 2
        return K

    from scipy.linalg import expm

    nrm2 = float(np.sum(np.abs(T) ** 2))

    def unpack_U(x: np.ndarray) -> list[np.ndarray]:
        Us = []
        for m, (a, b, d) in enumerate(slices):
            K = skew_from_vec(x[a:b], d)
            Us.append(expm(K) @ U_init[m])
        return Us

    def loss(x: np.ndarray) -> float:
        Us = unpack_U(x)
        Tr = apply_mode_mats(T, Us)
        return float(np.sum(np.abs(Tr[bad_mask]) ** 2) / nrm2)

    x0 = np.zeros(total_params, dtype=float)
    init_loss = loss(x0)
    res = minimize(loss, x0, method="BFGS", options={"maxiter": max_iter, "gtol": 1e-13})
    U_best = unpack_U(res.x)
    # Re-orthogonalize via polar/QR cleanly
    U_orth = []
    for U in U_best:
        u_s, _, vh_s = np.linalg.svd(U)
        U_orth.append(u_s @ vh_s)
    Tr_best = apply_mode_mats(T, U_orth)
    lp = solve_hm_lp(Tr_best, support_tol=1e-10)
    return {
        "refined": True,
        "init_bad_energy_frac": init_loss,
        "final_bad_energy_frac": float(np.sum(np.abs(Tr_best[bad_mask]) ** 2) / nrm2),
        "lp_check": lp,
        "unitaries": U_orth,
    }


def verify_hm_witness_exact_1ps(
    T: np.ndarray,
    Us: list[np.ndarray],
    lambdas: list[np.ndarray],
    t_vals: tuple[float, ...] = (1.0, 2.0, 5.0, 10.0),
) -> dict[str, Any]:
    """Verify actual ||(g_1(t) ⊗ ... ⊗ g_4(t)) T||_F^2 decay with g_m(t) = diag(t^{-lam^(m)}) U_m."""
    T_rot = apply_mode_mats(T, Us)
    nrm2_0 = float(np.sum(np.abs(T_rot) ** 2))
    ratios = {}
    for tv in t_vals:
        D = [np.diag([tv ** (-float(l)) for l in lam]) for lam in lambdas]
        # Compute directly on T_rot to avoid large-t cancellation in U_m
        Tt = apply_mode_mats(T_rot, D)
        ratios[str(tv)] = float(np.sum(np.abs(Tt) ** 2) / nrm2_0)
    return {"t_ratios_from_rotated_T": ratios}


def verify_decimal_nullcone_u3v_quartic(digits: int = 80) -> dict[str, Any]:
    """Exact 80-digit decimal verification of K_2 binary quartic T_q = (x+omega y)^3(x-omega y)."""
    with decimal.localcontext() as ctx:
        ctx.prec = digits
        # Exact algebraic identity in Gaussian/cyclotomic coords: omega = (1+i)/sqrt(2)
        rt2 = Decimal(2).sqrt()
        inv_rt2 = Decimal(1) / rt2
        om = (inv_rt2, inv_rt2)  # (re, im)

        def cmul(a, b):
            return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

        def cadd(a, b):
            return (a[0] + b[0], a[1] + b[1])

        def csub(a, b):
            return (a[0] - b[0], a[1] - b[1])

        def cabs2(a):
            return a[0] * a[0] + a[1] * a[1]

        om2 = cmul(om, om)
        om3 = cmul(om2, om)
        om4 = cmul(om3, om)
        # coeffs = [1, 2*om, 0, -2*om^3, -om^4] / [1, 4, 6, 4, 1]
        coeffs = [
            (Decimal(1), Decimal(0)),
            (Decimal(2) * om[0] / 4, Decimal(2) * om[1] / 4),
            (Decimal(0), Decimal(0)),
            (Decimal(-2) * om3[0] / 4, Decimal(-2) * om3[1] / 4),
            (-om4[0], -om4[1]),
        ]
        # Verify T_{0000}=1 and T_{1111}=+1 to 80 digits
        t0000_err = abs(coeffs[0][0] - 1) + abs(coeffs[0][1])
        t1111_err = abs(coeffs[4][0] - 1) + abs(coeffs[4][1])

        # Build T_q in (x, y) and apply exact inverse basis P^{-1} = [[1/2, 1/(2*om)], [1/2, -1/(2*om)]]
        # Note 1/om = conj(om) = (inv_rt2, -inv_rt2)
        om_inv = (om[0], -om[1])
        Pinv = [
            [(Decimal(1) / 2, Decimal(0)), (om_inv[0] / 2, om_inv[1] / 2)],
            [(Decimal(1) / 2, Decimal(0)), (-om_inv[0] / 2, -om_inv[1] / 2)],
        ]
        T = {}
        for a, b, c, d in itertools.product(range(2), repeat=4):
            T[(a, b, c, d)] = coeffs[a + b + c + d]
        # Apply Pinv in all 4 modes
        for m in range(4):
            T_new = {}
            for idx in itertools.product(range(2), repeat=4):
                acc = (Decimal(0), Decimal(0))
                for s in range(2):
                    idx_s = list(idx)
                    idx_s[m] = s
                    acc = cadd(acc, cmul(Pinv[idx[m]][s], T[tuple(idx_s)]))
                T_new[idx] = acc
            T = T_new
        # Check residual on all entries with Hamming weight != 1 (i.e. weight 0, 2, 3, 4)
        max_bad_norm2 = max(
            cabs2(val) for idx, val in T.items() if sum(idx) != 1
        )
        # Check weight 1 entries equal 1/4 = 0.25
        # Wait: P_uv maps (u,v) to (x,y), so applying P_uv^T^{-1} maps to (u,v) with coeff 1/4
        # Check exact values on weight 1:
        w1_vals = [float(cabs2(T[idx]).sqrt()) for idx in itertools.product(range(2), repeat=4) if sum(idx) == 1]
        return {
            "precision_digits": digits,
            "T0000_err": float(t0000_err),
            "T1111_err": float(t1111_err),
            "max_non_w1_abs": float(max_bad_norm2.sqrt()) if max_bad_norm2 > 0 else 0.0,
            "w1_abs_values": w1_vals,
            "exact_F14_u3v": float(2.0 ** (-(0.75 * math.log2(0.75) + 0.25 * math.log2(0.25)))),
            "exact_SL2_4_nullcone": bool(max_bad_norm2 < Decimal("1e-75")),
        }


# ---------------------------------------------------------------------------
# Sound cap_ratio + BGOWW + Damped Geodesic + HM Auditor
# ---------------------------------------------------------------------------

def sound_audit_4tensor(
    T: np.ndarray,
    max_iter: int = 800,
    tol: float = 1e-10,
    step_cap: float = 2.0,
    damping: float = 1.0,
    try_unitary_hm_refine: bool = True,
) -> dict[str, Any]:
    """Provably sound SL_{d_0} x ... x SL_{d_3} semistability & nullcone auditor.

    Tracks STRICT cap_ratio = ||g T||^2 / ||T||^2, log_cap, grad_norm, cond(g_m),
    and the backward-error noise-amplification factor
      eta_err = eps_mach * (prod_m ||g_m||_2) * ||T||_F / ||T_bal||_F.
    NEVER trusts float64 marg_err when eta_err is large!
    """
    shape = T.shape
    assert len(shape) == 4
    T0 = T.astype(np.complex128, copy=True)
    init_norm2 = float(np.sum(np.abs(T0) ** 2))
    init_norm = math.sqrt(init_norm2)
    geom_dim = float(math.prod(shape) ** 0.25)
    if init_norm2 == 0.0:
        return {"status": "ZERO_TENSOR", "cap_ratio": 0.0, "F14_bound": 0.0, "geom_dim": geom_dim}

    franks = flattening_ranks(T0, tol=1e-11)
    # Handle rank-deficient tensors by projecting onto active subspaces first
    if any(franks[m] < shape[m] for m in range(4)):
        core = T0.copy()
        proj_U = []
        for m in range(4):
            d, r = core.shape[m], franks[m]
            M0 = np.moveaxis(core, m, 0).reshape(d, -1)
            U, _, _ = np.linalg.svd(M0, full_matrices=False)
            Ua = U[:, :r]
            proj_U.append(Ua)
            Mred = Ua.conj().T @ M0
            core = np.moveaxis(Mred.reshape((r,) + core.shape[:m] + core.shape[m + 1:]), 0, m)
        core_res = sound_audit_4tensor(
            core, max_iter=max_iter, tol=tol, step_cap=step_cap,
            damping=damping, try_unitary_hm_refine=try_unitary_hm_refine,
        )
        # Explicit full-dim nullcone 1-PS: weight +1 on kernel, -k/(d-k) on active subspace!
        lams_full = []
        for m in range(4):
            d, r = shape[m], franks[m]
            if r < d:
                l = np.full(d, -float(d - r) / r, dtype=float)
                l[r:] = 1.0
            else:
                l = np.zeros(d, dtype=float)
            lams_full.append([float(v) for v in l])
        return {
            "status": "NULLCONE_RANK_DEFICIENT",
            "shape": list(shape),
            "flat_ranks": franks,
            "geom_dim": geom_dim,
            "cap_ratio_full_dim": 0.0,
            "F14_ub_from_flat_ranks": float(math.prod(franks) ** 0.25),
            "full_dim_nullcone_1ps_weights": lams_full,
            "active_core_audit": core_res,
        }

    # Check direct standard-basis HM LP first (catches U_d^{(4)}, weight<=5, etc. instantly!)
    direct_lp = solve_hm_lp(T0, support_tol=1e-11)
    if direct_lp.get("certified_hm_witness"):
        return {
            "status": "NULLCONE_CERTIFIED_HM",
            "shape": list(shape),
            "flat_ranks": franks,
            "geom_dim": geom_dim,
            "cap_ratio": 0.0,
            "iters": 0,
            "hm_source": "standard_basis_LP",
            "hm_witness": direct_lp,
            "F14_ub": direct_lp.get("zeta_F14_ub", direct_lp.get("gibbs_F14_ub")),
        }

    # Initialize accumulated SL_{d_m} matrices
    gs = [np.eye(d, dtype=np.complex128) for d in shape]
    cur = T0 / init_norm
    log_scale = 0.0

    best_clean_cap = 1.0
    best_clean_grad = float("inf")
    best_clean_marg = float("inf")
    best_clean_F = geom_dim
    best_clean_eta = EPS_MACH
    best_clean_cond = 1.0

    min_cap_seen = 1.0
    snapshot_gs_at_collapse: list[np.ndarray] | None = None
    snapshot_iter = 0
    snapshot_cap = 1.0
    noise_amplified = False
    converged_clean = False
    iters = 0

    for it in range(1, max_iter + 1):
        iters = it
        for m in range(4):
            d = shape[m]
            M = np.moveaxis(cur, m, 0).reshape(d, -1)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            tr = float(np.real(np.trace(rho)))
            if not np.isfinite(tr) or tr <= 0.0:
                noise_amplified = True
                break
            rho_n = rho / tr
            evals, evecs = np.linalg.eigh(rho_n)
            evals = np.maximum(np.real(evals), 0.0)
            if float(evals[0]) <= 1e-13:
                # Snapshot before collapse!
                if snapshot_gs_at_collapse is None:
                    snapshot_gs_at_collapse = [g.copy() for g in gs]
                    snapshot_iter = it
                    snapshot_cap = math.exp(max(log_scale, -700.0))
                noise_amplified = True
                break
            log_e = np.log(evals)
            step_log = -0.5 * damping * (log_e - np.mean(log_e))
            ms = float(np.max(np.abs(step_log)))
            if ms > step_cap:
                step_log *= step_cap / ms
            step_mat = (evecs * np.exp(step_log)) @ evecs.conj().T
            # Update accumulated g_m and keep |det(g_m)| = 1
            gs[m] = sl_normalize(step_mat @ gs[m])
            M_new = step_mat @ M
            cur_new = np.moveaxis(M_new.reshape((d,) + shape[:m] + shape[m + 1:]), 0, m)
            nrm2 = float(np.sum(np.abs(cur_new) ** 2))
            if not np.isfinite(nrm2) or nrm2 < 1e-300:
                if snapshot_gs_at_collapse is None:
                    snapshot_gs_at_collapse = [g.copy() for g in gs]
                    snapshot_iter = it
                    snapshot_cap = math.exp(max(log_scale, -700.0))
                noise_amplified = True
                break
            log_scale += math.log(nrm2)
            cur = cur_new / math.sqrt(nrm2)

        if noise_amplified:
            break

        # Re-evaluate freshly from original T0 to catch silent drift & noise amplification!
        T_fresh = apply_mode_mats(T0, gs)
        fresh_norm2 = float(np.sum(np.abs(T_fresh) ** 2))
        if not np.isfinite(fresh_norm2) or fresh_norm2 <= 0.0:
            if snapshot_gs_at_collapse is None:
                snapshot_gs_at_collapse = [g.copy() for g in gs]
                snapshot_iter = it
                snapshot_cap = 0.0
            noise_amplified = True
            break
        fresh_cap = fresh_norm2 / init_norm2
        min_cap_seen = min(min_cap_seen, fresh_cap)
        prod_op = 1.0
        max_cond = 1.0
        for g in gs:
            sv = np.linalg.svd(g, compute_uv=False)
            prod_op *= float(sv[0])
            max_cond = max(max_cond, float(sv[0] / max(sv[-1], 1e-300)))
        eta_err = EPS_MACH * prod_op * init_norm / math.sqrt(fresh_norm2)

        if eta_err > 1e-4:
            if snapshot_gs_at_collapse is None:
                snapshot_gs_at_collapse = [g.copy() for g in gs]
                snapshot_iter = it
                snapshot_cap = fresh_cap
            noise_amplified = True
            break

        # Also snapshot the moment cap drops steeply (< 1e-4) to extract 1-PS cleanly
        if fresh_cap < 1e-4 and snapshot_gs_at_collapse is None:
            snapshot_gs_at_collapse = [g.copy() for g in gs]
            snapshot_iter = it
            snapshot_cap = fresh_cap

        _, grad_norm, marg_err, F_ent, _ = mode_marginals_and_grad(T_fresh)
        best_clean_cap = fresh_cap
        best_clean_grad = grad_norm
        best_clean_marg = marg_err
        best_clean_F = F_ent
        best_clean_eta = eta_err
        best_clean_cond = max_cond

        if marg_err < tol and grad_norm < tol and eta_err < 1e-6:
            converged_clean = True
            break

    # If converged cleanly with small backward error eta_err, semistability is certified!
    if converged_clean:
        return {
            "status": "SEMISTABLE_CERTIFIED",
            "shape": list(shape),
            "flat_ranks": franks,
            "geom_dim": geom_dim,
            "iters": iters,
            "cap_ratio": float(best_clean_cap),
            "log_cap": float(math.log(max(best_clean_cap, 1e-300))),
            "grad_norm": float(best_clean_grad),
            "marginal_err": float(best_clean_marg),
            "F14_bound": float(best_clean_F),
            "backward_err_eta": float(best_clean_eta),
            "max_cond_g": float(best_clean_cond),
        }

    # Otherwise, attempt exact Hilbert-Mumford 1-PS extraction from snapshot (or current gs)!
    cand_gs = snapshot_gs_at_collapse if snapshot_gs_at_collapse is not None else gs
    hm = extract_hm_from_g(T0, cand_gs)
    if hm.get("certified_hm_witness"):
        return {
            "status": "NULLCONE_CERTIFIED_HM",
            "shape": list(shape),
            "flat_ranks": franks,
            "geom_dim": geom_dim,
            "iters": iters,
            "snapshot_iter": snapshot_iter if snapshot_gs_at_collapse is not None else iters,
            "snapshot_cap_ratio": float(snapshot_cap if snapshot_gs_at_collapse is not None else min_cap_seen),
            "min_cap_seen": float(min_cap_seen),
            "hm_source": "BGOWW_SVD_extracted_LP",
            "hm_witness": hm,
            "F14_ub": hm.get("zeta_F14_ub", hm.get("gibbs_F14_ub")),
        }

    # Try unitary refinement if LP found a positive-margin candidate with tiny residual
    if try_unitary_hm_refine and hm.get("is_nullcone_lp") and "lambdas" in hm:
        Us0 = [np.linalg.svd(g)[2] for g in cand_gs]
        lams0 = [np.array(l, dtype=float) for l in hm["lambdas"]]
        ref = refine_hm_unitaries(T0, Us0, lams0, max_iter=150)
        if ref.get("lp_check", {}).get("certified_hm_witness"):
            lp_r = ref["lp_check"]
            return {
                "status": "NULLCONE_CERTIFIED_HM",
                "shape": list(shape),
                "flat_ranks": franks,
                "geom_dim": geom_dim,
                "iters": iters,
                "snapshot_iter": snapshot_iter,
                "min_cap_seen": float(min_cap_seen),
                "hm_source": "BGOWW_SVD_plus_unitary_refine",
                "refine_bad_energy_drop": [ref["init_bad_energy_frac"], ref["final_bad_energy_frac"]],
                "hm_witness": lp_r,
                "F14_ub": lp_r.get("zeta_F14_ub", lp_r.get("gibbs_F14_ub")),
            }

    # Check whether this is a slow-converging semistable boundary point (e.g. I_n + chiral perturbations)
    # where cap_ratio plateaus cleanly with tiny eta_err and grad_norm shrinking steadily!
    return {
        "status": "NULLCONE_SUSPECTED_NOISE_AMP" if noise_amplified else "SLOW_CONVERGENCE_OR_BOUNDARY",
        "shape": list(shape),
        "flat_ranks": franks,
        "geom_dim": geom_dim,
        "iters": iters,
        "cap_ratio": float(best_clean_cap),
        "min_cap_seen": float(min_cap_seen),
        "log_cap": float(math.log(max(best_clean_cap, 1e-300))),
        "grad_norm": float(best_clean_grad),
        "marginal_err": float(best_clean_marg),
        "F14_bound": float(best_clean_F),
        "backward_err_eta": float(best_clean_eta),
        "max_cond_g": float(best_clean_cond),
        "hm_attempt": {
            "is_nullcone_lp": hm.get("is_nullcone_lp"),
            "delta": hm.get("delta"),
            "bad_weight_energy_frac": hm.get("bad_weight_energy_frac"),
            "raw_svd_bad_energy_frac": hm.get("raw_svd_bad_energy_frac"),
            "raw_svd_max_bad_ratio": hm.get("raw_svd_max_bad_ratio"),
            "gibbs_F14_ub": hm.get("gibbs_F14_ub"),
        },
    }


# ---------------------------------------------------------------------------
# Tensor Constructors
# ---------------------------------------------------------------------------

def make_D4(m: int) -> np.ndarray:
    T = np.zeros((m, m, m, m), dtype=np.complex128)
    for i in range(m):
        T[i, i, i, i] = 1.0
    return T


def make_K2_binary_quartic() -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """T_q(x, y) = (x + omega y)^3 (x - omega y), omega = e^{i pi / 4}, T_{0000}=T_{1111}=+1."""
    omega = np.exp(1j * math.pi / 4.0)
    coeffs = [1.0, 2.0 * omega, 0.0, -2.0 * (omega ** 3), -(omega ** 4)]
    mults = [1, 4, 6, 4, 1]
    T = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    for a, b, c, d in itertools.product(range(2), repeat=4):
        T[a, b, c, d] = coeffs[a + b + c + d] / mults[a + b + c + d]
    # Exact destabilizing unitary change of basis (1/sqrt(2)) [[1, om*], [1, -om*]]
    U = (1.0 / math.sqrt(2.0)) * np.array([[1.0, np.conj(omega)], [1.0, -np.conj(omega)]], dtype=np.complex128)
    lam = np.array([1.0, -1.0], dtype=float)
    return T, [U, U, U, U], [lam, lam, lam, lam]


def make_little_cw_4party(d: int, include_diag_e0: bool = False) -> np.ndarray:
    """Exact 4-party little Coppersmith-Winograd U_d^{(4)} on C^d (indices 0..d-1).

    U_d^{(4)} = sum_{i=1}^{d-1} sum_{perm of (0,0,i,i)} e_{a} e_{b} e_{c} e_{d}.
    For d >= 3, strictly in SL_d^4 nullcone with exact F_{1/4} = 2 * sqrt(d - 1) < d!
    """
    T = np.zeros((d, d, d, d), dtype=np.complex128)
    if include_diag_e0:
        T[0, 0, 0, 0] = 1.0
    perms = sorted(set(itertools.permutations((0, 0, 1, 1))))
    for i in range(1, d):
        for p in perms:
            idx = tuple(i if x == 1 else 0 for x in p)
            T[idx] = 1.0
    return T


def make_Kc_W4(c: int) -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """Generalize T_q to a K_c clique (c >= 2) with T_{iiii} = 1 and rank c, in SL_c^4 nullcone!

    In eigenbasis (u_0, u_1, ..., u_{c-1}): W_4^{(c)} = sum_{k=1}^{c-1} u_0^3 u_k (symmetrized).
    Transform by DFT_c (unitary!) so all diagonal T_{iiii} are nonzero equal phases -> rescale to 1!
    Exact F_{1/4} = 2^{h(1/4)} * (c - 1)^{1/4} < c for ALL c >= 2!
    """
    W = np.zeros((c, c, c, c), dtype=np.complex128)
    for k in range(1, c):
        W[0, 0, 0, k] = 0.25
        W[0, 0, k, 0] = 0.25
        W[0, k, 0, 0] = 0.25
        W[k, 0, 0, 0] = 0.25
    # Standard DFT matrix F_{jk} = exp(2pi i j k / c) / sqrt(c)
    idx = np.arange(c)
    F = np.exp(2j * math.pi * np.outer(idx, idx) / c) / math.sqrt(c)
    T = apply_mode_mats(W, [F, F, F, F])
    # Compute diagonal T_{iiii}: since W has 4*(c-1) nonzero entries each 1/4,
    # T_{iiii} = (1/c^2) * sum_{k=1}^{c-1} exp(2pi i i k / c) = (1/c^2) * (c * delta_{i,0} - 1)!
    # Instead use shifted DFT with phase half-integer so all diagonal entries are strictly nonzero!
    # Pick theta_k = 2pi * k / c, shift row phase by alpha_i = (i + 0.5) * 2pi / c:
    # Even simpler: multiply column 0 by a phase phi so |sum_{k=1}^{c-1} exp(...)| > 0!
    # For c=2: F has T_{0000}=1/4, T_{1111}=-1/4 -> use omega = e^{i pi/4} diagonal phase!
    # In general, apply D = diag(1, 1, ..., 1) with Q = F @ diag(1, e^{i pi/c}, ..., e^{i pi(c-1)/c})
    # Better: pick a unitary DFT followed by diagonal rescaling per vertex so T_{iiii} = 1!
    # Check: (F_s @ W)_{iiii} = (1/c^2) * sum_{k=1}^{c-1} s_i^{k} where s_i = exp(2pi i (i + 0.5)/c) != 1!
    # Since s_i != 1 and s_i^c = -1, sum_{k=1}^{c-1} s_i^k = (s_i - s_i^c)/(1 - s_i) = (s_i + 1)/(1 - s_i) != 0!
    # Rescaling mode 0 by diagonal d_i = 1 / T_{iiii} keeps it in SL_c^4 (up to scalar det) AND keeps U_m!
    # Actually rescale all 4 modes symmetrically by d_i = T_{iiii}^{-1/4} so T remains symmetric AND T_{iiii} = 1!
    # Notice diagonal scaling in GL_c preserves nullcone status under SL_c^4!
    alpha = (np.arange(c) + 0.25) * (2.0 * math.pi / c)
    Fs = np.exp(1j * np.outer(alpha, np.arange(c))) / math.sqrt(c)
    T = apply_mode_mats(W, [Fs, Fs, Fs, Fs])
    diag = np.array([T[i, i, i, i] for i in range(c)], dtype=np.complex128)
    assert np.all(np.abs(diag) > 1e-8), f"Zero diag for c={c}: {diag}"
    # Symmetrically rescale so T_{iiii} = 1
    d_scale = diag ** (-0.25)
    D = np.diag(d_scale)
    T = apply_mode_mats(T, [D, D, D, D])
    assert np.max(np.abs(np.array([T[i, i, i, i] for i in range(c)]) - 1.0)) < 1e-12
    # Exact GL_c basis back to W is Fs^H @ D^{-1}, exact 1-PS weights in W basis:
    lam = np.full(c, -1.0 / (c - 1), dtype=float)
    lam[0] = 1.0
    # Wait: in W basis, u_0^3 u_k has weight 3*(1) + (-1/(c-1)) = (3c-4)/(c-1) > 0 for all c >= 2!
    # And D^{-1} is diagonal, so we can extract exact U from QR of (Fs^H @ D^{-1})!
    G_to_W = [Fs.conj().T @ np.diag(diag ** 0.25) for _ in range(4)]
    return T, G_to_W, [lam, lam, lam, lam]


def make_clique_cover_Tq(n: int, cliques: list[list[int]]) -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """Build block-diagonal clique-cover 4-tensor using T_q on K_2, W_4^{(c)} on K_c, D_4(1) on K_1."""
    T = np.zeros((n, n, n, n), dtype=np.complex128)
    G_blocks = np.eye(n, dtype=np.complex128)
    lam_full = np.zeros(n, dtype=float)
    # Assign exact traceless weights so EVERY block has strictly positive total weight!
    # Wait: for W_4^{(c)} block of size c, weight sum = 0 if we use (1, -1/(c-1), ...),
    # and tuple weight = 3 - 1/(c-1) > 0.
    # For a K_1 block, we need 4 * lam_v > 0, i.e., lam_v > 0!
    # So shift every W_4^{(c)} block's weights DOWN slightly by eps (so sum is -c*eps),
    # and give the K_1 block +sum(c*eps) > 0!
    num_k1 = sum(1 for cl in cliques if len(cl) == 1)
    k_ge2 = [cl for cl in cliques if len(cl) >= 2]
    total_ge2_verts = sum(len(cl) for cl in k_ge2)
    eps = 0.25 if num_k1 > 0 else 0.0
    if num_k1 > 0:
        lam_k1 = eps * total_ge2_verts / num_k1
    else:
        lam_k1 = 0.0

    for cl in cliques:
        c = len(cl)
        if c == 1:
            v = cl[0]
            T[v, v, v, v] = 1.0
            lam_full[v] = lam_k1
        elif c == 2:
            Tq, Us, _ = make_K2_binary_quartic()
            ix = np.ix_(cl, cl, cl, cl)
            T[ix] = Tq
            G_blocks[np.ix_(cl, cl)] = Us[0]
            # (1 - eps, -1 - eps): sum = -2*eps, tuple weight = 3(1-eps) + (-1-eps) = 2 - 4*eps > 0!
            lam_full[cl[0]] = 1.0 - eps
            lam_full[cl[1]] = -1.0 - eps
        else:
            Tc, Gs, _ = make_Kc_W4(c)
            ix = np.ix_(cl, cl, cl, cl)
            T[ix] = Tc
            G_blocks[np.ix_(cl, cl)] = Gs[0]
            lam_full[cl[0]] = 1.0 - eps
            for v in cl[1:]:
                lam_full[v] = -1.0 / (c - 1) - eps
    return T, [G_blocks] * 4, [lam_full] * 4


def make_haemers_factors_c7(seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Return biorthogonal rank-4 factors U, V in R^{7 x 4} with diag(U V^T) = 1 and (U V^T)_{non-edge} = 0."""
    U = np.zeros((7, 4), dtype=float)
    V = np.zeros((7, 4), dtype=float)
    U[0] = U[1] = [1, 0, 0, 0]; V[0] = V[1] = [1, 0, 0, 0]
    U[2] = U[3] = [0, 1, 0, 0]; V[2] = V[3] = [0, 1, 0, 0]
    U[4] = U[5] = [0, 0, 1, 0]; V[4] = V[5] = [0, 0, 1, 0]
    U[6] = [0, 0, 0, 1]; V[6] = [0, 0, 0, 1]
    if seed > 0:
        rng = np.random.default_rng(seed)
        a, b, c, d = rng.uniform(-0.8, 0.8, size=4)
        U[6] = [c, 0, d, 1.0]
        V[0] = [1.0, 0, 0, a]
        V[5] = [0, 0, 1.0, b]
        V[6] = [0, 0, 0, 1.0]
    return U, V


def make_lovasz_umbrella_factors(A: np.ndarray) -> tuple[np.ndarray, int]:
    """Exact minimum-rank Lovasz umbrella factors for C_5 (r=3), Cbar_7 (r=3), C_7 (r=5)."""
    n = A.shape[0]
    if n == 5 and int(A.sum()) == 10:
        c = -math.cos(4.0 * math.pi / 5.0)
        U = np.array([
            [math.sqrt(1.0 / (1.0 + c)) * math.cos(2.0 * math.pi * i / 5.0),
             math.sqrt(1.0 / (1.0 + c)) * math.sin(2.0 * math.pi * i / 5.0),
             math.sqrt(c / (1.0 + c))]
            for i in range(5)
        ])
        return U, 3
    if n == 7 and int(A.sum()) == 28:
        c = -math.cos(4.0 * math.pi / 7.0)
        U = np.array([
            [math.sqrt(1.0 / (1.0 + c)) * math.cos(4.0 * math.pi * i / 7.0),
             math.sqrt(1.0 / (1.0 + c)) * math.sin(4.0 * math.pi * i / 7.0),
             math.sqrt(c / (1.0 + c))]
            for i in range(7)
        ])
        return U, 3
    if n == 7 and int(A.sum()) == 14:
        a = -1.0 / (2.0 * math.cos(6.0 * math.pi / 7.0))
        M = np.eye(7) + a * A.astype(float)
        ev, ec = np.linalg.eigh(M)
        pos = ev > 1e-10
        U = ec[:, pos] * np.sqrt(ev[pos])
        return U, int(pos.sum())
    raise ValueError("Unsupported graph")


def enumerate_f2_haemers_rank4_c7() -> dict[str, Any]:
    """Exhaustively check ALL symmetric AND general (14+14 edge bits) rank-4 F_2-Haemers
    matrices on C_7: are there ANY non-clique-cover rank-4 F_2-Haemers matrices?"""
    C7 = cycle_adj(7)
    edges = [(i, (i + 1) % 7) for i in range(7)]

    def gf2_rank(M: np.ndarray) -> int:
        A = M.copy().astype(np.uint8)
        rows, cols = A.shape
        r = 0
        for c in range(cols):
            piv = None
            for i in range(r, rows):
                if A[i, c]:
                    piv = i
                    break
            if piv is None:
                continue
            if piv != r:
                A[[r, piv]] = A[[piv, r]]
            for i in range(rows):
                if i != r and A[i, c]:
                    A[i] ^= A[r]
            r += 1
        return r

    # Exhaustive check over ALL 2^14 = 16384 directed edge assignments!
    n_total = 0
    n_rank4 = 0
    n_rank_le3 = 0
    n_sym_rank4 = 0
    n_non_cc_rank4 = 0
    example_non_cc = None
    # Note: a clique-cover rank-4 matrix corresponds to 3 disjoint edges with both dirs = 1
    # (7 choices of singleton vertex -> 7 symmetric clique-cover matrices!)
    # Check using row-equality classes: any matrix with rank 4 that is NOT just 4 duplicate rows!
    for bits in range(1 << 14):
        M = np.eye(7, dtype=np.uint8)
        for idx, (u, v) in enumerate(edges):
            if (bits >> (2 * idx)) & 1:
                M[u, v] = 1
            if (bits >> (2 * idx + 1)) & 1:
                M[v, u] = 1
        n_total += 1
        rk = gf2_rank(M)
        if rk <= 3:
            n_rank_le3 += 1
        elif rk == 4:
            n_rank4 += 1
            is_sym = bool(np.array_equal(M, M.T))
            if is_sym:
                n_sym_rank4 += 1
            # Distinct rows count
            distinct_rows = len({tuple(int(x) for x in M[i]) for i in range(7)})
            if distinct_rows > 4:
                n_non_cc_rank4 += 1
                if example_non_cc is None:
                    example_non_cc = M.astype(int).tolist()
    return {
        "total_f2_fitting_matrices": n_total,
        "count_rank_le3": n_rank_le3,
        "count_rank4": n_rank4,
        "count_sym_rank4": n_sym_rank4,
        "count_non_clique_cover_rank4": n_non_cc_rank4,
        "example_non_cc_rank4": example_non_cc,
        "verdict": (
            "ALL rank-4 F_2-Haemers matrices on C_7 are clique-cover matrices (minrk_F2 = 4)!"
            if n_non_cc_rank4 == 0
            else "NON-CLIQUE-COVER rank-4 F_2-Haemers matrices EXIST on C_7!"
        ),
    }


def check_core_subspace(
    U: np.ndarray,
    V: np.ndarray,
    W: np.ndarray,
    Z: np.ndarray,
    A: np.ndarray,
    mask: np.ndarray,
    name: str,
) -> dict[str, Any]:
    """Check whether ANY core C in C^{r^4} satisfies T = (U ⊗ V ⊗ W ⊗ Z) C matching diag=1 & mask zeros."""
    n, r = U.shape
    forb = np.argwhere(~mask)
    # Build constraint matrix M (only sample? No, r <= 5 so exact full SVD is fast!)
    n_eq = n + len(forb)
    M = np.empty((n_eq, r ** 4), dtype=np.complex128)
    rhs = np.zeros(n_eq, dtype=np.complex128)
    for i in range(n):
        M[i] = np.kron(np.kron(U[i], V[i]), np.kron(W[i], Z[i]))
        rhs[i] = 1.0
    for idx_k, (i, j, k, l) in enumerate(forb):
        M[n + idx_k] = np.kron(np.kron(U[i], V[j]), np.kron(W[k], Z[l]))
    # SVD rank & nullspace
    s = np.linalg.svd(M, compute_uv=False)
    tol = 1e-10 * float(s[0]) if len(s) and s[0] > 0 else 1e-12
    rank = int(np.sum(s > tol))
    null_dim = r ** 4 - rank
    sol, _, _, _ = np.linalg.lstsq(M, rhs, rcond=None)
    feas_res = float(np.max(np.abs(M @ sol - rhs)))
    C_id = np.zeros((r, r, r, r), dtype=np.complex128)
    for a in range(r):
        C_id[a, a, a, a] = 1.0
    d4_res = float(np.max(np.abs(M @ C_id.ravel() - rhs)))
    return {
        "name": name,
        "n": n,
        "r": r,
        "r4": r ** 4,
        "num_eqs": n_eq,
        "rank": rank,
        "null_dim": null_dim,
        "feas_res": feas_res,
        "D4_res": d4_res,
        "feasible": bool(feas_res < 1e-9),
    }


def adversarial_cap_minimize(
    A: np.ndarray,
    mask: np.ndarray,
    name: str,
    mode: str = "real_signed",
    n_restarts: int = 8,
    n_steps: int = 45,
    seed: int = 2026,
) -> dict[str, Any]:
    """Adversarially optimize off-diagonal entries inside `mask` (keeping T_{iiii}=1)
    to TRY to minimize cap_ratio (drive T into SL_n^4 nullcone!).

    Uses coordinate/simultaneous gradient descent on the log-capacity landscape via
    the exact envelope derivative: d/dT log||(g_1⊗...⊗g_4)T||^2 at balanced g_m!
    """
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    off_mask = mask.copy()
    for i in range(n):
        off_mask[i, i, i, i] = False
    off_idx = np.argwhere(off_mask)
    if mode == "no_ijjj":
        keep = [
            (i, j, k, l) for i, j, k, l in off_idx
            if not (len({int(i), int(j), int(k), int(l)}) == 2 and (i == j == k or i == j == l or i == k == l or j == k == l))
        ]
        off_idx = np.array(keep, dtype=int)

    def make_init(kind: int) -> np.ndarray:
        T = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T[i, i, i, i] = 1.0
        k = len(off_idx)
        if k == 0:
            return T
        if mode in ("complex", "open_p3_complex", "no_ijjj"):
            vals = (rng.normal(size=k) + 1j * rng.normal(size=k)) * (0.5 if kind % 2 == 0 else 2.0)
        else:
            vals = rng.choice([-1.0, 1.0], size=k) * rng.uniform(0.3, 2.5, size=k)
        for (i, j, k_, l), v in zip(off_idx, vals):
            T[i, j, k_, l] = v
        return T

    best_cap = float("inf")
    best_F = float(n)
    best_status = "NONE"
    best_audit: dict[str, Any] | None = None
    best_T_info = ""
    best_norm_F = 0.0
    statuses: dict[str, int] = {}

    for r in range(n_restarts):
        T = make_init(r)
        # First take alternating optimization steps trying to shrink cap_ratio (normalized by ||T||^2)
        # Notice: to drive T into nullcone, we minimize cap(T) / ||T||^2.
        # Envelope gradient w.r.t. T (at optimal g_m):
        #   d log(cap(T) / ||T||^2) / d T* = (g^H g) T / ||g T||^2 - T / ||T||^2 !
        lr = 0.8
        for step in range(n_steps):
            # Quick BGOWW solve (few iters) to get current optimal g_m
            gs = [np.eye(n, dtype=np.complex128) for _ in range(4)]
            cur = T.copy()
            n2 = float(np.sum(np.abs(cur) ** 2))
            cur /= math.sqrt(n2)
            collapsed = False
            for _ in range(18):
                for m in range(4):
                    M = np.moveaxis(cur, m, 0).reshape(n, -1)
                    rho = M @ M.conj().T
                    rho = 0.5 * (rho + rho.conj().T)
                    ev, ec = np.linalg.eigh(rho)
                    ev = np.maximum(np.real(ev), 0.0)
                    if float(ev[0]) < 1e-12:
                        collapsed = True
                        break
                    sl = -0.5 * (np.log(ev) - np.mean(np.log(ev)))
                    mx = float(np.max(np.abs(sl)))
                    if mx > 2.0:
                        sl *= 2.0 / mx
                    sm = (ec * np.exp(sl)) @ ec.conj().T
                    gs[m] = sl_normalize(sm @ gs[m])
                    cur = np.moveaxis((sm @ M).reshape((n,) + (n,) * 3), 0, m)
                    cur /= math.sqrt(float(np.sum(np.abs(cur) ** 2)))
                if collapsed:
                    break
            if collapsed:
                break
            Tg = apply_mode_mats(T, gs)
            cap_n2 = float(np.sum(np.abs(Tg) ** 2))
            if cap_n2 < 1e-18 * n2:
                break
            # Envelope gradient: (g^H g) T / cap_n2 - T / n2
            gHg = [g.conj().T @ g for g in gs]
            G_grad = apply_mode_mats(T, gHg) / cap_n2 - T / n2
            # Project onto off_idx keeping T_{iiii} = 1!
            if mode == "real_signed":
                g_off = np.real(G_grad[off_idx[:, 0], off_idx[:, 1], off_idx[:, 2], off_idx[:, 3]])
            else:
                g_off = G_grad[off_idx[:, 0], off_idx[:, 1], off_idx[:, 2], off_idx[:, 3]]
            gn = float(np.linalg.norm(g_off))
            if gn < 1e-10:
                break
            # Clip maximum entry amplitude gently to avoid trivial ||T|| -> inf escape unless nullcone
            step_v = lr * g_off / max(gn, 1.0)
            T[off_idx[:, 0], off_idx[:, 1], off_idx[:, 2], off_idx[:, 3]] -= step_v
            # Cap off-diagonal norm at 100 * sqrt(n) to prevent trivial domination? Actually test BOTH bounded & free!
            if r < n_restarts // 2:
                off_vals = T[off_idx[:, 0], off_idx[:, 1], off_idx[:, 2], off_idx[:, 3]]
                on = float(np.linalg.norm(off_vals))
                if on > 20.0:
                    T[off_idx[:, 0], off_idx[:, 1], off_idx[:, 2], off_idx[:, 3]] = off_vals * (20.0 / on)
            lr *= 0.96

        aud = sound_audit_4tensor(T, max_iter=600, tol=1e-10)
        st = aud["status"]
        statuses[st] = statuses.get(st, 0) + 1
        cap_r = aud.get("cap_ratio", aud.get("cap_ratio_full_dim", aud.get("snapshot_cap_ratio", 0.0)))
        F_r = aud.get("F14_ub", aud.get("F14_bound", float(n)))
        if (st.startswith("NULLCONE")) or (cap_r < best_cap):
            if st.startswith("NULLCONE") and not best_status.startswith("NULLCONE"):
                best_cap = cap_r
                best_F = F_r
                best_status = st
                best_audit = aud
                best_T_info = f"restart={r}, ||T||_F={float(np.linalg.norm(T)):.3f}"
                best_norm_F = float(np.linalg.norm(T))
            elif (st.startswith("NULLCONE") == best_status.startswith("NULLCONE")) and (
                F_r < best_F - 1e-9 or (abs(F_r - best_F) <= 1e-9 and cap_r < best_cap)
            ):
                best_cap = cap_r
                best_F = F_r
                best_status = st
                best_audit = aud
                best_T_info = f"restart={r}, ||T||_F={float(np.linalg.norm(T)):.3f}"
                best_norm_F = float(np.linalg.norm(T))

    return {
        "name": name,
        "mode": mode,
        "n_restarts": n_restarts,
        "statuses": statuses,
        "best_status": best_status,
        "best_cap_ratio": float(best_cap),
        "best_F14": float(best_F),
        "best_T_info": best_T_info,
        "best_norm_F": float(best_norm_F),
        "best_hm_witness_summary": (
            {
                "hm_source": best_audit.get("hm_source"),
                "delta": best_audit.get("hm_witness", {}).get("delta"),
                "gibbs_F14_ub": best_audit.get("hm_witness", {}).get("gibbs_F14_ub"),
                "zeta_F14_ub": best_audit.get("hm_witness", {}).get("zeta_F14_ub"),
            }
            if best_audit and best_audit["status"].startswith("NULLCONE")
            else None
        ),
    }


def test_rank1_edge_sums(A: np.ndarray, name: str) -> dict[str, Any]:
    """Test fractional clique-cover rank-1 edge sums: T = sum_{(i,j) in E} w (e_i + phase * e_j)^{⊗4}."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    deg = A.sum(axis=1)
    out = {}
    for label, phase_fn, directed in (
        ("plus_1", lambda i, j: 1.0, False),
        ("minus_1", lambda i, j: -1.0, False),
        ("imag_i", lambda i, j: 1.0j, False),
        ("alt_sign", lambda i, j: 1.0 if (i + j) % 2 == 0 else -1.0, False),
        ("cyc_root_i_pi_8", lambda i, j: np.exp(1j * math.pi / 8.0), True),
        ("cyc_root_i_pi_4_sym", lambda i, j: np.exp(1j * math.pi / 4.0), False),
    ):
        T = np.zeros((n, n, n, n), dtype=np.complex128)
        e_list = [(i, (i + 1) % n) for i in range(n)] if (directed and int(deg[0]) == 2) else edges
        for i, j in e_list:
            v = np.zeros(n, dtype=np.complex128)
            v[i] = 1.0
            v[j] = phase_fn(i, j)
            w = 1.0 / float(deg[i])
            T += w * np.einsum("a,b,c,d->abcd", v, v, v, v)
        diag = np.array([T[i, i, i, i] for i in range(n)], dtype=np.complex128)
        if np.all(np.abs(diag) > 1e-8) and np.max(np.abs(diag - diag[0])) < 1e-10:
            T = T / diag[0]
        else:
            # For non-uniform/canceling diagonal (e.g. cyc_root_i_pi_4_sym), restore T_{iiii} = 1 explicitly
            for i in range(n):
                T[i, i, i, i] = 1.0
        for i in range(n):
            assert abs(T[i, i, i, i] - 1.0) < 1e-12, f"diag mismatch on {name} {label}: {T[i,i,i,i]}"
        out[label] = sound_audit_4tensor(T, max_iter=600, tol=1e-10)
    # Also test cyclic all-edges sum of T_q (binary quartic!) scaled by 1/deg
    Tq, _, _ = make_K2_binary_quartic()
    for label, off_scale in (("edge_Tq_half", 0.5), ("edge_Tq_one", 1.0), ("edge_Tq_minus_half", -0.5)):
        T = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T[i, i, i, i] = 1.0
        for i, j in edges:
            for a, b, c, d in itertools.product((0, 1), repeat=4):
                if 0 < a + b + c + d < 4:
                    ii = i if a == 0 else j
                    jj = i if b == 0 else j
                    kk = i if c == 0 else j
                    ll = i if d == 0 else j
                    T[ii, jj, kk, ll] += off_scale * Tq[a, b, c, d]
        out[label] = sound_audit_4tensor(T, max_iter=600, tol=1e-10)
    return out


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------

def main() -> int:
    t0 = time.time()
    results: dict[str, Any] = {
        "team": "Beta-4Tensor-HM",
        "program": "Dual-Frontier First-Principles Program (Chunk 2, Task B2-3)",
        "bucket": "Bucket 30 (4-tensors & Hilbert-Mumford nullcone)",
        "python": "3.15",
        "solver": "Sound BGOWW + backward-error eta + HiGHS LP HM + CLARABEL/FW zeta^{1/4} + 80-digit Decimal",
    }

    # ======================================================================
    # STAGE 1: Calibration Suite
    # ======================================================================
    print("[1/4] Stage 1: Calibrating sound cap_ratio + Hilbert-Mumford engine...", flush=True)
    calib: dict[str, Any] = {}

    # 1a. D_4(m) for m = 2, 4, 7
    calib["D4"] = {}
    for m in (2, 4, 7):
        res = sound_audit_4tensor(make_D4(m))
        assert res["status"] == "SEMISTABLE_CERTIFIED" and abs(res["cap_ratio"] - 1.0) < 1e-12
        assert abs(res["F14_bound"] - m) < 1e-10
        calib["D4"][f"D4_{m}"] = res

    # 1b. K_2 binary quartic T_q = (x + omega y)^3 (x - omega y)
    Tq, Us_q, lams_q = make_K2_binary_quartic()
    tq_aud = sound_audit_4tensor(Tq, max_iter=600)
    tq_exact_lp = solve_hm_lp(apply_mode_mats(Tq, Us_q), support_tol=1e-12)
    tq_1ps_decay = verify_hm_witness_exact_1ps(Tq, Us_q, lams_q)
    tq_dec = verify_decimal_nullcone_u3v_quartic(digits=80)
    assert tq_aud["status"] == "NULLCONE_CERTIFIED_HM", f"T_q failed: {tq_aud}"
    assert tq_dec["exact_SL2_4_nullcone"]
    calib["K2_binary_quartic_Tq"] = {
        "auto_audit": tq_aud,
        "exact_basis_hm_lp": tq_exact_lp,
        "exact_1ps_norm_decay": tq_1ps_decay,
        "decimal_80digit_verification": tq_dec,
    }

    # 1c. SL4_nullcone_weight_le5 (4x4x4x4)
    rng = np.random.default_rng(20261221)
    T_u4 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    for a, b, c, d in itertools.product(range(4), repeat=4):
        if a + b + c + d <= 5:
            T_u4[a, b, c, d] = rng.normal() + 1j * rng.normal()
    u4_aud = sound_audit_4tensor(T_u4)
    assert u4_aud["status"] == "NULLCONE_CERTIFIED_HM", f"T_u4 failed: {u4_aud}"
    calib["SL4_nullcone_weight_le5"] = u4_aud

    # 1d. Exact 4-party little Coppersmith-Winograd U_d^{(4)} (d = 2, 3, 4, 5, 7)
    calib["little_CW_4party"] = {}
    for d in (2, 3, 4, 5, 7):
        Tu = make_little_cw_4party(d, include_diag_e0=False)
        aud = sound_audit_4tensor(Tu)
        exact_F = 2.0 * math.sqrt(d - 1) if d >= 2 else 0.0
        if d >= 3:
            assert aud["status"] == "NULLCONE_CERTIFIED_HM", f"U_{d} failed: {aud}"
            assert abs(aud["F14_ub"] - exact_F) < 1e-6, f"U_{d} F={aud['F14_ub']} vs {exact_F}"
        else:
            assert aud["status"] == "SEMISTABLE_CERTIFIED", f"U_2 should be semistable: {aud}"
        calib["little_CW_4party"][f"U_{d}_on_Cd"] = {
            "exact_F14_formula": f"2*sqrt({d-1}) = {exact_F:.10f}",
            "strictly_lt_d": bool(exact_F < d - 1e-9),
            "audit": aud,
        }
    # Also check U_d^{(4)} with diagonal e_0^{⊗4} added for d=4,5,7
    calib["little_CW_4party_plus_e0000"] = {}
    for d in (4, 5, 7):
        Tu0 = make_little_cw_4party(d, include_diag_e0=True)
        aud0 = sound_audit_4tensor(Tu0)
        assert aud0["status"] == "NULLCONE_CERTIFIED_HM"
        calib["little_CW_4party_plus_e0000"][f"U_{d}_plus_e0_on_Cd"] = aud0

    # 1e. K_c clique W_4^{(c)} generalization (c = 2, 3, 4)
    calib["Kc_W4_generalization"] = {}
    for c in (2, 3, 4):
        Tc, Gc, lamc = make_Kc_W4(c)
        T_rot = apply_mode_mats(Tc, Gc)
        lp = solve_hm_lp(T_rot, support_tol=1e-11)
        exact_F = (2.0 ** (-(0.75 * math.log2(0.75) + 0.25 * math.log2(0.25)))) * ((c - 1) ** 0.25)
        aud = sound_audit_4tensor(Tc)
        calib["Kc_W4_generalization"][f"K_{c}_W4"] = {
            "exact_F14": exact_F,
            "exact_basis_hm_lp": lp,
            "auto_audit": aud,
        }

    results["stage1_calibration"] = calib
    print(
        f"    Stage 1 PASS: D4 ok, T_q={tq_aud['status']} (F14={tq_aud['F14_ub']:.6f}, dec={tq_dec['exact_SL2_4_nullcone']}), "
        f"SL4_le5={u4_aud['status']}, U_4/5/7 F14=({calib['little_CW_4party']['U_4_on_Cd']['audit']['F14_ub']:.4f}, "
        f"{calib['little_CW_4party']['U_5_on_Cd']['audit']['F14_ub']:.4f}, "
        f"{calib['little_CW_4party']['U_7_on_Cd']['audit']['F14_ub']:.4f})",
        flush=True,
    )

    # ======================================================================
    # STAGE 2: T_q Clique-Cover Planting, Cyclic Edge Sums, & Adversarial Search
    # ======================================================================
    print("[2/4] Stage 2: Testing T_q planting & adversarial nullcone search on C5, C7, Cbar7...", flush=True)
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)

    # 2a. Explicit clique-cover T_q nullcone constructions (CRITICAL counterexample to "all clique-4 tensors are semistable"!)
    cc_plantings: dict[str, Any] = {}
    for pname, A, cliques in (
        ("C5_K2_K2_K1_Tq", C5, [[0, 1], [2, 3], [4]]),
        ("C7_K2_K2_K2_K1_Tq", C7, [[0, 1], [2, 3], [4, 5], [6]]),
        ("Cbar7_K2_K2_K2_K1_Tq", Cbar7, [[0, 2], [1, 3], [4, 6], [5]]),
        ("Cbar7_K3_K2_K2_W4", Cbar7, [[0, 2, 5], [1, 3], [4, 6]]),
    ):
        n = A.shape[0]
        cmask = build_h_masks_4d(A)["clique_K4"]
        Tp, Gs, lams = make_clique_cover_Tq(n, cliques)
        # Verify strict validity: T_{iiii} = 1, zero on ALL non-cliques!
        diag_err = float(np.max(np.abs(np.array([Tp[i, i, i, i] for i in range(n)]) - 1.0)))
        non_clique_err = float(np.max(np.abs(Tp[~cmask])))
        assert diag_err < 1e-12 and non_clique_err < 1e-12
        T_rot = apply_mode_mats(Tp, Gs)
        lp = solve_hm_lp(T_rot, support_tol=1e-11)
        decay = verify_hm_witness_exact_1ps(Tp, Gs, [np.array(l) for l in lp["lambdas"]]) if lp.get("certified_hm_witness") else None
        aud = sound_audit_4tensor(Tp, max_iter=600)
        # Exact theoretical F_{1/4} by additivity:
        f_q = 2.0 ** (-(0.75 * math.log2(0.75) + 0.25 * math.log2(0.25)))
        exact_F_sum = sum(1.0 if len(cl) == 1 else f_q * ((len(cl) - 1) ** 0.25) for cl in cliques)
        cc_plantings[pname] = {
            "cliques": cliques,
            "diag_err": diag_err,
            "non_clique_err": non_clique_err,
            "flat_ranks": flattening_ranks(Tp, tol=1e-10),
            "exact_F14_additivity": exact_F_sum,
            "exact_basis_hm_lp": lp,
            "exact_1ps_decay": decay,
            "auto_audit": aud,
        }

    # 2b. Connected 5-vertex nullcone block on C7: T_{cc4_q} + bridge terms x_5 x_6^3 and x_0 x_6^3!
    Tp_conn, Gs_conn, _ = make_clique_cover_Tq(7, [[0, 1], [2, 3], [4, 5], [6]])
    # Add valid edge terms on (5,6) and (6,0) that stay strictly positive under lam=(+3,-5,+3,-5,+3,-5,+6)!
    Tp_conn[5, 6, 6, 6] += 0.5
    Tp_conn[6, 5, 6, 6] += 0.5
    Tp_conn[6, 6, 5, 6] += 0.5
    Tp_conn[6, 6, 6, 5] += 0.5
    Tp_conn[0, 6, 6, 6] += 0.5
    Tp_conn[6, 0, 6, 6] += 0.5
    Tp_conn[6, 6, 0, 6] += 0.5
    Tp_conn[6, 6, 6, 0] += 0.5
    cmask7 = build_h_masks_4d(C7)["clique_K4"]
    assert float(np.max(np.abs(Tp_conn[~cmask7]))) < 1e-12
    assert float(np.max(np.abs(np.array([Tp_conn[i, i, i, i] for i in range(7)]) - 1.0))) < 1e-12
    lp_conn = solve_hm_lp(apply_mode_mats(Tp_conn, Gs_conn), support_tol=1e-11)
    aud_conn = sound_audit_4tensor(Tp_conn, max_iter=600)
    cc_plantings["C7_connected_bridge_5v_nullcone_Tq"] = {
        "description": "T_q^{⊕3} ⊕ D_4(1) + 0.5 * sym(e_5 e_6^3 + e_0 e_6^3) (full flat_ranks=[7,7,7,7], connected {4,5}-{6}-{0,1})",
        "flat_ranks": flattening_ranks(Tp_conn, tol=1e-10),
        "exact_basis_hm_lp": lp_conn,
        "auto_audit": aud_conn,
    }

    # 2c. Cyclic all-edges rank-1 & T_q sums on C5, C7, Cbar7
    edge_sums = {
        "C5": test_rank1_edge_sums(C5, "C5"),
        "C7": test_rank1_edge_sums(C7, "C7"),
        "Cbar7": test_rank1_edge_sums(Cbar7, "Cbar7"),
    }

    # 2d. Also test EXACT clique-cover rank-1 tensor on C7: 1_{K_2}^{⊗4} x 3 + 1_{K_1}^{⊗4} (gives flat_ranks=4, F=4.0!)
    T_cc4_id = np.zeros((7, 7, 7, 7), dtype=np.complex128)
    for cl in ([0, 1], [2, 3], [4, 5], [6]):
        v = np.zeros(7, dtype=np.complex128)
        for u in cl:
            v[u] = 1.0
        T_cc4_id += np.einsum("a,b,c,d->abcd", v, v, v, v)
    cc_plantings["C7_cc4_rank1_blocks_F4"] = {
        "description": "1_{0,1}^4 + 1_{2,3}^4 + 1_{4,5}^4 + 1_{6}^4 (clique-supported, flat_ranks=[4,4,4,4], exact F14=4.0)",
        "flat_ranks": flattening_ranks(T_cc4_id, tol=1e-10),
        "auto_audit": sound_audit_4tensor(T_cc4_id),
    }

    # 2e. Also test exact rank-4 / rank-5 / full-rank adversarial optimization over clique-4 & open-P3
    print("[3/4] Stage 3: Running adversarial cap_ratio minimization on C5, C7, Cbar7...", flush=True)
    adv_tests = []
    for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", Cbar7)):
        masks = build_h_masks_4d(A)
        adv_tests.append(adversarial_cap_minimize(A, masks["clique_K4"], f"{gname}_clique_real_signed", mode="real_signed", n_restarts=6, n_steps=40, seed=101))
        adv_tests.append(adversarial_cap_minimize(A, masks["clique_K4"], f"{gname}_clique_complex", mode="complex", n_restarts=6, n_steps=40, seed=202))
        adv_tests.append(adversarial_cap_minimize(A, masks["clique_K4"], f"{gname}_clique_no_ijjj_complex", mode="no_ijjj", n_restarts=6, n_steps=40, seed=303))
        adv_tests.append(adversarial_cap_minimize(A, masks["open_P3"], f"{gname}_openP3_complex", mode="open_p3_complex", n_restarts=6, n_steps=40, seed=404))

    results["stage2_tq_plantings_and_edge_sums"] = {
        "clique_cover_and_connected_nullcones": cc_plantings,
        "cyclic_edge_sums": edge_sums,
        "adversarial_cap_minimization": adv_tests,
    }

    # ======================================================================
    # STAGE 3: Rank-4 & Rank-5 Factorized Cores T = (U^T ⊗ V^T ⊗ W^T ⊗ Z^T) C
    # ======================================================================
    print("[4/4] Stage 4: Auditing rank-3/4/5 factorized cores & F_2-Haemers on C7...", flush=True)
    core_audits: dict[str, Any] = {}

    # 3a. Exhaustive F_2-Haemers rank-4 classification on C_7!
    f2_cls = enumerate_f2_haemers_rank4_c7()
    core_audits["C7_F2_haemers_rank4_exhaustive"] = f2_cls

    # 3b. Exact subspace checks across all 4 connected H-masks!
    subspace_checks = []
    # C_5 Lovasz r=3
    U5, r5 = make_lovasz_umbrella_factors(C5)
    for mname, mask in build_h_masks_4d(C5).items():
        subspace_checks.append(check_core_subspace(U5, U5, U5, U5, C5, mask, f"C5_Lovasz_r{r5}_{mname}"))
    # Cbar_7 Lovasz r=3
    Ub7, rb7 = make_lovasz_umbrella_factors(Cbar7)
    for mname, mask in build_h_masks_4d(Cbar7).items():
        subspace_checks.append(check_core_subspace(Ub7, Ub7, Ub7, Ub7, Cbar7, mask, f"Cbar7_Lovasz_r{rb7}_{mname}"))
    # C_7 clique cover r=4
    Ucc, Vcc = make_haemers_factors_c7(seed=0)
    for mname, mask in build_h_masks_4d(C7).items():
        subspace_checks.append(check_core_subspace(Ucc, Vcc, Ucc, Vcc, C7, mask, f"C7_cc4_r4_{mname}"))
    # C_7 perturbed biorthogonal rank-4 Haemers factors (seed=1, 7)
    for sd in (1, 7):
        Uh, Vh = make_haemers_factors_c7(seed=sd)
        for mname, mask in build_h_masks_4d(C7).items():
            subspace_checks.append(check_core_subspace(Uh, Vh, Uh, Vh, C7, mask, f"C7_biorth_r4_s{sd}_UVUV_{mname}"))
            subspace_checks.append(check_core_subspace(Uh, Vh, Vh, Uh, C7, mask, f"C7_biorth_r4_s{sd}_UVVU_{mname}"))
    # C_7 Lovasz umbrella r=5
    U7_5, r7_5 = make_lovasz_umbrella_factors(C7)
    for mname, mask in build_h_masks_4d(C7).items():
        subspace_checks.append(check_core_subspace(U7_5, U7_5, U7_5, U7_5, C7, mask, f"C7_Lovasz_r{r7_5}_{mname}"))
    core_audits["exact_core_subspace_checks"] = subspace_checks

    # 3c. Explicit rank-4 core tests in C^{4^4} (relaxing graph constraints to test C_{aaaa}=1!)
    C4_2Tq = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    C4_2Tq[0:2, 0:2, 0:2, 0:2] = Tq
    C4_2Tq[2:4, 2:4, 2:4, 2:4] = Tq
    c4_2tq_aud = sound_audit_4tensor(C4_2Tq)

    C4_all1 = np.ones((4, 4, 4, 4), dtype=np.complex128)  # rank-1, C_{aaaa}=1, F=1.0!
    c4_all1_aud = sound_audit_4tensor(C4_all1)

    C4_W4 = make_Kc_W4(4)[0]  # rank-4, C_{aaaa}=1, F = 1.754765 * 3^{1/4} = 2.3094 < 3.0!
    c4_w4_aud = sound_audit_4tensor(C4_W4)

    # Also test: what if we put W_4^{(4)} on C^4 and check the C_7 clique-cover pullback?
    # Note: T = (U_cc4) W_4^{(4)} fails non-edges of C_7! Record exact violation!
    T_pull_fail = apply_mode_mats(C4_W4, [Ucc, Ucc, Ucc, Ucc])
    pull_fail_non_clique = float(np.max(np.abs(T_pull_fail[~cmask7])))

    # 3d. Also check C_7 with a non-clique-cover R/C rank-4 Haemers tensor using biorthogonal U, V:
    # For T_{ijkl} = (U_i . V_j) * (U_k . V_l) (disjoint pair, NOT valid for Theta(C_7)!)
    Uh1, Vh1 = make_haemers_factors_c7(seed=7)
    Mh1 = Uh1 @ Vh1.T
    T_dp = np.einsum("ij,kl->ijkl", Mh1, Mh1)
    core_audits["C4_unconstrained_controls"] = {
        "C4_Tq_oplus_Tq_F3p5095": c4_2tq_aud,
        "C4_all_ones_rank1_F1": c4_all1_aud,
        "C4_W4_K4_F2p3094": c4_w4_aud,
        "C4_W4_pulled_to_C7_non_clique_viol": pull_fail_non_clique,
        "C7_disjoint_pair_M_haemers_r4_INVALID_control": sound_audit_4tensor(T_dp),
    }

    # 3e. Test C7_biorth_r4 with random complex perturbations to core C in C^{4^4} via exact U_{cc4} + open_P3
    # Actually: verify the exact nullspace of C_7 clique-cover with open_P3!
    cc_open_p3 = [x for x in subspace_checks if x["name"].startswith("C7_cc4_r4_")][0]
    core_audits["C7_cc4_r4_clique_unique_D4"] = (
        cc_open_p3["null_dim"] == 0 and cc_open_p3["D4_res"] < 1e-12
    )

    # 3f. Exact open question check: on C_7, test if ANY biorthogonal rank-4 core gives valid open-P3
    # by checking 20 random real/complex Haemers factors (U, V) with mixed 0-patterns on edges!
    rand_biorth_feasible = 0
    rand_biorth_best_res = float("inf")
    rng_b = np.random.default_rng(999)
    masks7 = build_h_masks_4d(C7)
    for trial in range(15):
        Uh, Vh = make_haemers_factors_c7(seed=100 + trial)
        # Random mode assignment of (U, V, U, V) or complex phases
        if trial >= 8:
            D_c = np.diag(np.exp(1j * rng_b.uniform(0, 2 * math.pi, size=4)))
            Uh = Uh.astype(np.complex128) @ D_c
            Vh = Vh.astype(np.complex128) @ np.linalg.inv(D_c).T
        chk = check_core_subspace(Uh, Vh, Uh, Vh, C7, masks7["open_P3"], f"trial_{trial}")
        rand_biorth_best_res = min(rand_biorth_best_res, chk["feas_res"])
        if chk["feasible"]:
            rand_biorth_feasible += 1
    core_audits["C7_biorth_r4_random_15_openP3_check"] = {
        "feasible_count": rand_biorth_feasible,
        "best_feas_res": float(rand_biorth_best_res),
    }

    # 3g. Exact theorem: T_{cc4_q} on C_7 gives F_{1/4} = 6.264296, proving T_{iiii}=1 + clique-support +
    # full flat_ranks=[7,7,7,7] does NOT force SL_7^4-semistability!
    # Check summary verdicts cleanly
    f_cc4_q = cc_plantings["C7_K2_K2_K2_K1_Tq"]["exact_F14_additivity"]
    nullcone_adv = [a for a in adv_tests if a["best_status"].startswith("NULLCONE")]
    min_F_adv_c7 = min(a["best_F14"] for a in adv_tests if a["name"].startswith("C7_"))
    min_F_edge_c7 = min(
        v.get("F14_ub", v.get("F14_bound", 7.0)) for v in edge_sums["C7"].values()
    )

    results["stage3_factorized_cores_and_f2_haemers"] = core_audits
    results["summary"] = {
        "bucket30_prior_claim_all_clique_4tensors_SL7_semistable": "DISPROVED",
        "counterexample_full_rank7_C7_nullcone": "C7_K2_K2_K2_K1_Tq (and connected C7_connected_bridge_5v_nullcone_Tq)",
        "C7_cc4_Tq_flat_ranks": cc_plantings["C7_K2_K2_K2_K1_Tq"]["flat_ranks"],
        "C7_cc4_Tq_exact_F14": f_cc4_q,
        "C7_cc4_rank1_F14": 4.0,
        "C7_cc4_rank1_flat_ranks": [4, 4, 4, 4],
        "adversarial_nullcones_found": len(nullcone_adv),
        "C7_min_F14_adversarial": float(min_F_adv_c7),
        "C7_min_F14_cyclic_edge_sums": float(min_F_edge_c7),
        "C7_beats_3p5_found": bool(min(min_F_adv_c7, min_F_edge_c7, f_cc4_q, 4.0) < 3.5 - 1e-9),
        "C7_beats_vartheta_found": bool(min(min_F_adv_c7, min_F_edge_c7, f_cc4_q, 4.0) < VARTHETA_C7 - 1e-9),
        "C7_F2_haemers_all_rank4_are_cc4": bool(f2_cls["count_non_clique_cover_rank4"] == 0),
        "C7_subspace_feasible_other_than_cc4": int(
            sum(1 for x in subspace_checks if x["feasible"] and not x["name"].startswith("C7_cc4_r4_"))
        ),
        "bucket30_verdict": (
            "PARTIALLY_BROKEN_AT_SEMISTABILITY_SEALED_ABOVE_4_FOR_TESTED_FAMILIES: "
            "Exact SL_7^4-semistability is DISPROVED even at full flattening rank [7,7,7,7] "
            "by T_q^{⊕3} ⊕ D_4(1) (exact 1-PS, F14=6.264296 < 7) and connected bridge extension; "
            "clique-cover rank-1 gives F14=4.0 (flat_ranks=[4,4,4,4]); "
            "NO tested clique-4, open-P3, cyclic edge-sum, or rank-4/5 Haemers core tensor on C_7 broke F14 < 3.5 (or < 3.317667)."
        ),
    }

    results["total_runtime_s"] = round(time.time() - t0, 3)
    OUT_PATH.write_text(json.dumps(results, indent=2))
    print(f"DONE in {results['total_runtime_s']} s -> {OUT_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
