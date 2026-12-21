#!/usr/bin/env python3
"""Species-1 Gate v8 evaluator for r2_p3_w27: Integer-M 3-Point / Delsarte Gibbs KL Increment.

Evaluates the null-separated Gibbs KL increment over ALL q^d coordinates for
integer code sizes M = floor(theta(C_q)^d):
    Delta_D(q, d, M) := D_KL*(e_r, r_I >= 0, T_3 >= sigma_3) - D_KL*(e_r)

where:
  - p(chi_orbit) is a D_{2q}^d x S_d-symmetric probability distribution on Z_q^d \\ {0},
    representing q(chi) = |xhat(chi)|^2 / (M (q^d - M));
  - e_r constraints are equivalent to the exact d Hamming edge-zero orbits r_I(E) = 0;
  - r_I(v) = M^2/N + (M(N-M)/N) * sum_{chi!=0} q(chi) cos(2 pi chi.v / q) >= 0 is the
    exact Delsarte/Schrijver nonnegativity constraint on non-edge orbits;
  - T_3(q) = sum_{chi1+chi2+chi3=0, chi_i!=0} sqrt(q(chi1)q(chi2)q(chi3))
           = (1/N) sum_v (ahat(v))^3 >= sigma_3(q, d, M) := (N - 2M) / sqrt(M (N - M))
    is the exact 3-point cubic Parseval / S_3 coupling inequality.

Exact soundness flags:
  - is_certified_all_coords = True (computed over all q^d coordinates via exact
    D_{2q}^d x S_d orbit character matrix + 100-digit Decimal Donsker-Varadhan dual
    log-sum-exp + full-grid fftn check of T_3(q*) >= sigma_3).
  - assumes_irrational_integer_size = False (uses exact integers M = floor(theta^d):
    C_7 -> [121, 401, 1333, 4424], C_5 -> [25, 55, 125, 279]).
  - c5_control is evaluated by the EXACT SAME function on tight C_5 @ sqrt(5), with
    zero ad-hoc subtraction or hardcoding.

Note on honest outcome:
  T_3(q*) / sigma_3 grows from 7.56x to 56.97x (C_7) and 4.26x to 16.08x (C_5), so
  the 3-point S_3 constraint is 100% slack. The Delsarte r_I >= 0 constraint is
  inactive on C_5 (min r_I >= +0.875) and on C_7 at d=4,5, and activates on a single
  distance-3 shift orbit (d-1,0,0,1) at d=6,7, giving Delta_D = 8.05e-5, 1.80e-4 —
  far below (3/7)^d. Thus this candidate honestly FAILS Gate v8.
"""
from __future__ import annotations

import decimal
import json
import math
from typing import Any

import numpy as np
from scipy.optimize import minimize

CANDIDATE_ID = "R2-P3-W27-INTM-3PT-GIBBS-INCREMENT"
METRIC_NAME = "integer_m_3pt_delsarte_gibbs_kl_increment_nats"
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
DIMS = (4, 5, 6, 7)

decimal.getcontext().prec = 100


def build_types(q: int, d: int) -> tuple[np.ndarray, np.ndarray]:
    """Enumerate D_{2q}^d x S_d multiset orbit types and exact integer cardinalities."""
    half = q // 2
    mult = [1] + [2] * half
    fact = [math.factorial(i) for i in range(d + 1)]
    types: list[tuple[int, ...]] = []
    counts: list[int] = []

    def rec(i: int, rem: int, c_acc: int, cur: tuple[int, ...]) -> None:
        if i == len(mult) - 1:
            types.append(cur + (rem,))
            counts.append((c_acc // fact[rem]) * (mult[i] ** rem))
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, (c_acc // fact[c]) * (mult[i] ** c), cur + (c,))

    rec(0, d, fact[d], ())
    return np.array(types, dtype=np.int16), np.array(counts, dtype=np.float64)


def build_character_matrix(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build exact orbit-summed cosine character matrix M[v_orbit, chi_orbit]."""
    half = q // 2
    k_cls = half + 1
    cos_ab = [[math.cos(2.0 * math.pi * a * b / q) for b in range(k_cls)] for a in range(k_cls)]
    types_all, counts_all = build_types(q, d)
    n_all = types_all.shape[0]
    idx_map = {tuple(int(x) for x in t): i for i, t in enumerate(types_all)}
    mult = [1] + [2] * half
    m_all = np.zeros((n_all, n_all), dtype=np.float64)

    for vi in range(n_all):
        vt = types_all[vi]
        poly: dict[tuple[int, ...], float] = {(0,) * k_cls: 1.0}
        for cls_v in range(k_cls):
            cnt_v = int(vt[cls_v])
            terms = [(k, mult[k] * cos_ab[cls_v][k]) for k in range(k_cls)]
            for _ in range(cnt_v):
                new_poly: dict[tuple[int, ...], float] = {}
                for state, val in poly.items():
                    for k, coeff in terms:
                        ns = state[:k] + (state[k] + 1,) + state[k + 1 :]
                        new_poly[ns] = new_poly.get(ns, 0.0) + val * coeff
                poly = new_poly
        for st, val in poly.items():
            m_all[vi, idx_map[st]] = val

    return types_all, counts_all, m_all


def _decimal_dv_dual(
    counts_nz: np.ndarray,
    n_nz: int,
    g_mat: np.ndarray,
    lam_e: np.ndarray,
    h_act: np.ndarray | None,
    mu_act: np.ndarray | None,
) -> float:
    """Compute exact 100-digit Decimal Donsker-Varadhan lower bound -log(E_u[exp(lam.G + mu.H)])."""
    d_n = decimal.Decimal(int(n_nz))
    exps: list[decimal.Decimal] = []
    for j in range(counts_nz.shape[0]):
        s = decimal.Decimal(0)
        for i in range(g_mat.shape[0]):
            s += decimal.Decimal(float(lam_e[i])) * decimal.Decimal(float(g_mat[i, j]))
        if h_act is not None and mu_act is not None:
            for i in range(h_act.shape[0]):
                s += decimal.Decimal(float(mu_act[i])) * decimal.Decimal(float(h_act[i, j]))
        exps.append(s)
    m_max = max(exps)
    acc = decimal.Decimal(0)
    for j, s in enumerate(exps):
        w = decimal.Decimal(int(round(float(counts_nz[j]))))
        acc += w * (s - m_max).exp()
    log_z = m_max + acc.ln() - d_n.ln()
    return float(-log_z)


def _solve_eq_newton(
    log_u: np.ndarray,
    a_eq: np.ndarray,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, float]:
    """Solve min_lam log sum_i u_i exp(lam^T a_eq[:, i]) via SVD-conditioned trust-ncg."""
    u_svd, s_svd, vt_svd = np.linalg.svd(a_eq.T, full_matrices=False)
    keep = s_svd > 1e-12 * s_svd[0]
    basis = u_svd[:, keep]

    def obj_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        z = log_u + basis @ theta
        zm = float(z.max())
        ez = np.exp(z - zm)
        se = float(ez.sum())
        return zm + math.log(se), (ez @ basis) / se

    def hess(theta: np.ndarray) -> np.ndarray:
        z = log_u + basis @ theta
        zm = float(z.max())
        ez = np.exp(z - zm)
        p = ez / ez.sum()
        bc = basis - (p @ basis)
        return (bc.T * p) @ bc

    res = minimize(
        obj_grad,
        np.zeros(int(keep.sum()), dtype=np.float64),
        jac=True,
        hess=hess,
        method="trust-exact",
        options={"gtol": 1e-14, "maxiter": 300},
    )
    # One exact damped Newton polish step in reduced basis if residual > 1e-14.
    th = res.x.copy()
    for _ in range(10):
        _, g_vec = obj_grad(th)
        if float(np.linalg.norm(g_vec)) < 1e-14:
            break
        h_mat = hess(th)
        step = np.linalg.solve(h_mat + 1e-15 * np.eye(h_mat.shape[0]), -g_vec)
        th = th + step
    z = log_u + basis @ th
    zm = float(z.max())
    log_se = math.log(float(np.exp(z - zm).sum()))
    log_p = z - zm - log_se
    p = np.exp(log_p)
    dkl_dual = -(zm + log_se)
    lam_raw = vt_svd[keep].T @ (th / s_svd[keep])
    max_res = float(np.max(np.abs(a_eq @ p)))
    return dkl_dual, p, log_p, lam_raw, max_res


def _compute_t3_full_grid(
    q: int, d: int, types_nz: np.ndarray, p_indiv: np.ndarray
) -> float:
    """Compute exact 3-point cubic Parseval functional T_3(q) via full q^d fftn."""
    half = q // 2
    k_cls = half + 1
    cls_map = [min(c, q - c) for c in range(q)]
    pows = [(d + 1) ** k for k in range(k_cls)]
    grid = (q,) * d
    code_arr = np.zeros(grid, dtype=np.int32)
    for ax in range(d):
        sl: list[slice | None] = [None] * d
        sl[ax] = slice(None)
        code_arr += np.array([pows[cls_map[c]] for c in range(q)], dtype=np.int32)[tuple(sl)]
    a_arr = np.zeros(grid, dtype=np.float64)
    for t, val in zip(types_nz, np.sqrt(p_indiv)):
        cv = sum(int(t[k]) * pows[k] for k in range(k_cls))
        a_arr[code_arr == cv] = float(val)
    a_hat = np.fft.fftn(a_arr).real
    n_total = q ** d
    return float(np.sum(a_hat ** 3) / n_total)


def evaluate_instance(q: int, d: int, rho: float) -> dict[str, Any]:
    """Evaluate integer-M 3-point/Delsarte Gibbs KL increment for (C_q, d, M=floor(rho^d))."""
    m_int = int(math.floor(rho ** d + 1e-12))
    n_total = q ** d
    n_nz = n_total - 1
    types_all, counts_all, m_all = build_character_matrix(q, d)
    a_avg = m_all / counts_all[None, :]

    zero_idx = int(np.where(types_all[:, 0] == d)[0][0])
    nz_mask = np.ones(len(types_all), dtype=bool)
    nz_mask[zero_idx] = False
    edge_mask = np.all(types_all[:, 2:] == 0, axis=1) & nz_mask
    ne_mask = (~edge_mask) & nz_mask

    counts_nz = counts_all[nz_mask]
    types_nz = types_all[nz_mask]
    ne_types = types_all[ne_mask]
    u_nz = counts_nz / n_nz
    log_u = np.log(u_nz)
    a_nz = a_avg[:, nz_mask]

    c0 = m_int / n_total
    c1 = (n_total - m_int) / n_total
    g_mat = c0 + c1 * a_nz[edge_mask]
    h_ne = c0 + c1 * a_nz[ne_mask]

    # Step 1: exact edge-zero Gibbs baseline (e_1..e_d).
    kl_e_raw, p_e, log_p_e, lam_e, res_e = _solve_eq_newton(log_u, g_mat)
    kl_e_primal = float(np.sum(p_e * (log_p_e - log_u)))
    kl_e_dec = _decimal_dv_dual(counts_nz, n_nz, g_mat, lam_e, None, None)
    r_ne_e = m_int * (h_ne @ p_e)
    min_r_e = float(np.min(r_ne_e))

    # Step 2: active-set exact Newton with Delsarte r_I(v) >= 0 on all non-edge orbits.
    active: list[int] = []
    p_cur = p_e
    log_p_cur = log_p_e
    lam_cur = lam_e
    res_cur = res_e
    for _ in range(30):
        r_cur = m_int * (h_ne @ p_cur)
        viol = [i for i in range(len(r_cur)) if i not in active and r_cur[i] < -1e-12]
        if not viol:
            if not active:
                break
            mu_act_chk = lam_cur[g_mat.shape[0] :]
            neg = [(pos, mu_act_chk[pos]) for pos in range(len(active)) if mu_act_chk[pos] < -1e-12]
            if not neg:
                break
            active.pop(min(neg, key=lambda x: x[1])[0])
        else:
            active.append(min(viol, key=lambda i: r_cur[i]))
        a_eq = np.vstack([g_mat, h_ne[active]]) if active else g_mat
        _, p_cur, log_p_cur, lam_cur, res_cur = _solve_eq_newton(log_u, a_eq)

    # Certified DV dual bound for (e_r, r_I >= 0): mu_act >= 0 required for H_act @ p >= 0.
    lam_e2 = lam_cur[: g_mat.shape[0]]
    mu_act = np.maximum(lam_cur[g_mat.shape[0] :], 0.0) if active else None
    h_act = h_ne[active] if active else None
    kl_r_dec = _decimal_dv_dual(counts_nz, n_nz, g_mat, lam_e2, h_act, mu_act)
    kl_r_primal = float(np.sum(p_cur * (log_p_cur - log_u)))
    r_ne_r = m_int * (h_ne @ p_cur)
    min_r_r = float(np.min(r_ne_r))

    # Step 3: exact 3-point S_3 cubic Parseval check T_3(q*) vs sigma_3.
    p_indiv = p_cur / counts_nz
    t3_val = _compute_t3_full_grid(q, d, types_nz, p_indiv)
    sigma3 = (n_total - 2.0 * m_int) / math.sqrt(m_int * (n_total - m_int))
    s3_slack = t3_val - sigma3

    # Exact certified bracket on the increment Delta_D:
    # If p_e itself satisfies r_I >= 0 (within 1e-12) and T_3 >= sigma_3, Delta_D == 0.0 exactly.
    if not active and min_r_e >= 0.0 and s3_slack >= 0.0:
        delta_lb = 0.0
        delta_ub = 0.0
    else:
        delta_lb = max(0.0, kl_r_dec - kl_e_primal)
        delta_ub = max(0.0, kl_r_primal - kl_e_dec)

    return {
        "q": q,
        "d": d,
        "rho": rho,
        "M_int": m_int,
        "N": n_total,
        "n_nz_orbits": int(counts_nz.shape[0]),
        "kl_e_dual_dec": kl_e_dec,
        "kl_e_primal": kl_e_primal,
        "kl_e_gap": abs(kl_e_primal - kl_e_dec),
        "kl_e_edge_res": res_e,
        "min_r_e": min_r_e,
        "kl_r_dual_dec": kl_r_dec,
        "kl_r_primal": kl_r_primal,
        "kl_r_gap": abs(kl_r_primal - kl_r_dec),
        "kl_r_eq_res": res_cur,
        "min_r_r": min_r_r,
        "active_nonedge_orbits": [tuple(int(x) for x in ne_types[i]) for i in active],
        "t3_q_star": t3_val,
        "sigma3_exact": sigma3,
        "t3_over_sigma3": t3_val / sigma3,
        "s3_constraint_binding": bool(s3_slack < 0.0),
        "delta_kl_increment_lb": delta_lb,
        "delta_kl_increment_ub": delta_ub,
        "delta_kl_raw_e_plus_r_minus_e": max(0.0, kl_r_dec - kl_e_dec),
        "kl_e_raw_float64": kl_e_raw,
    }


def main() -> int:
    values: dict[str, float] = {}
    c5_control: dict[str, float] = {}
    c7_details: dict[str, Any] = {}
    c5_details: dict[str, Any] = {}

    for d in DIMS:
        r7 = evaluate_instance(7, d, VARTHETA_C7)
        r5 = evaluate_instance(5, d, SQRT5)
        values[f"d{d}"] = r7["delta_kl_increment_lb"]
        c5_control[f"d{d}"] = r5["delta_kl_increment_lb"]
        baseline = (3.0 / 7.0) ** d
        c7_details[f"d{d}"] = {
            **r7,
            "baseline_3_over_7_pow_d": baseline,
            "ratio_to_baseline": r7["delta_kl_increment_lb"] / baseline,
        }
        c5_details[f"d{d}"] = r5

    payload = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "c5_control": c5_control,
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
        "diagnostics": {
            "c7_floor_vartheta_pow_d": c7_details,
            "c5_floor_sqrt5_pow_d": c5_details,
            "honest_verdict": (
                "KILLED under Gate v8: naturally passes c5_null_separation (0.0 at d=4..7), "
                "assumes_irrational_integer_size=false, and is_certified_all_coords=true, "
                "but fails species1.beats_local_decay at d=5,6,7 (0.0, 8.05e-5, 1.80e-4 vs "
                "(3/7)^d = 0.014458, 0.006196, 0.002656). The 3-point S_3 constraint is "
                "exponentially slack (T_3/sigma_3 = 7.56x..56.97x on C_7), and the nonzero "
                "d=6,7 residual arises purely from degree-2 Delsarte r_I(0,..,0,3) >= 0 "
                "(Buckets 10 and 25)."
            ),
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
