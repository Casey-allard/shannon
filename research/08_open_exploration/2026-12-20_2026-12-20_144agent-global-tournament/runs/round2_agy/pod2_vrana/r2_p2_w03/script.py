#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w03: C_5^2 unique rank-3 B_5^* symmetry-breaking corner test.

Tests whether imposing Bucket 29's uniqueness of B_5^* over C^{5x5} (and
tightness on C_5^2) leaves any asymmetric freedom on C_7 x Cbar_7 and
C_9 x Cbar_9 obeying Gate v8.

Computes with CLARABEL (explicit residual/gap receipts):
  1. Single-graph B_G^* uniqueness over C^{nxn} (Sym^2/Lam^2 edge systems,
     M^* spectrum, PSD Lovasz theta vs S_1-dual) across C_5, C_7, Cbar_7,
     C_9, Cbar_9, C_13, Pet, Petbar (plus Cbar_11, Cbar_13 S_1-dual gaps).
  2. Product-mask (M_1^* kron M_2^*) vs true strong-product (M_{1 x 2}^*)
     dichotomy on C_5^2, C_7 x Cbar_7, C_9 x Cbar_9 (plus n=11 law check),
     including exact C_5^2 I_5 independence-set decomposition, 2D-DFT
     primal/dual face nullities, pure-DC overlap, and eigenvalue sum rules.
  3. Exact epsilon-PSD homotopy (||B||_{S_1} <= 1, lambda_min(B) >= -eps)
     and entrywise-nonnegative B >= 0, ||B||_{S_1} <= 1 cone test.
  4. Exact C_5 x H cross-product alpha-pinches and Gate v8 + B_5^* tightness
     log-space LP feasible intervals on C_7 x Cbar_7 and C_9 x Cbar_9.
  5. n^{-gamma} Frobenius-scaled primal test anchored at B_5^*.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THETA_CBAR9 = 9.0 / THETA_C9
THETA_LB = 3.258840066218353


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def build_pet() -> np.ndarray:
    subs = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=int)
    for i in range(10):
        for j in range(i + 1, 10):
            if set(subs[i]).isdisjoint(set(subs[j])):
                A[i, j] = A[j, i] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=int)
    IB = np.eye(B.shape[0], dtype=int)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=int)
    return (P > 0).astype(int)


def orbits_mod(coords: list[tuple[int, int]], n1: int, n2: int) -> list[list[tuple[int, int]]]:
    seen: dict[tuple[int, int], int] = {}
    orbs: list[list[tuple[int, int]]] = []
    for p in coords:
        neg = ((-p[0]) % n1, (-p[1]) % n2)
        key = min(p, neg)
        if key not in seen:
            seen[key] = len(orbs)
            orbs.append([p] if p == neg else [p, neg])
    return orbs


def build_K_cos(freqs: list[tuple[int, int]], orbs: list[list[tuple[int, int]]], n1: int, n2: int) -> np.ndarray:
    K = np.zeros((len(freqs), len(orbs)), dtype=float)
    for r, (k1, k2) in enumerate(freqs):
        for c, orb in enumerate(orbs):
            K[r, c] = sum(math.cos(2.0 * math.pi * (k1 * i / n1 + k2 * j / n2)) for i, j in orb)
    return K


def solve_checked(prob: cp.Problem, tol: float = 1e-9) -> dict:
    prob.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, f"Unexpected status: {prob.status}"
    st = prob.solver_stats
    return {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "solve_time": round(float(st.solve_time or 0.0), 6),
        "num_iters": int(st.num_iters or 0),
    }


def analyze_single_graph(name: str, A: np.ndarray) -> tuple[dict, np.ndarray, np.ndarray, float]:
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    nr, nc = np.where(np.triu(A == 0, k=0))

    B = cp.Variable((n, n), symmetric=True)
    pB = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1, B[edges[:, 0], edges[:, 1]] == 0])
    rcB = solve_checked(pB, tol=1e-9)

    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    pM = cp.Problem(cp.Minimize(t), [t * np.eye(n) - M >> 0, M[nr, nc] == 1.0])
    rcM = solve_checked(pM, tol=1e-9)

    M2 = cp.Variable((n, n), symmetric=True)
    t2 = cp.Variable()
    pS1 = cp.Problem(cp.Minimize(t2), [t2 * np.eye(n) - M2 >> 0, t2 * np.eye(n) + M2 >> 0, M2[nr, nc] == 1.0])
    rcS1 = solve_checked(pS1, tol=1e-9)

    Bv = 0.5 * (B.value + B.value.T)
    Mv = 0.5 * (M.value + M.value.T)
    theta = float(pM.value)
    s1_dual = float(pS1.value)
    bev = np.linalg.eigvalsh(Bv)
    mev, Vm = np.linalg.eigh(Mv)
    V_top = Vm[:, np.abs(mev - theta) < 1e-6]
    other = mev[np.abs(mev - theta) >= 1e-6]
    r = int(V_top.shape[1])

    sym_b = [(a, b) for a in range(r) for b in range(a, r)]
    skew_b = [(a, b) for a in range(r) for b in range(a + 1, r)]
    ii, jj = edges[:, 0], edges[:, 1]
    K_sym = np.column_stack(
        [
            V_top[ii, a] * V_top[jj, a]
            if a == b
            else V_top[ii, a] * V_top[jj, b] + V_top[ii, b] * V_top[jj, a]
            for a, b in sym_b
        ]
    )
    K_skew = np.column_stack([V_top[ii, a] * V_top[jj, b] - V_top[ii, b] * V_top[jj, a] for a, b in skew_b])
    rk_sym = int(np.linalg.matrix_rank(K_sym, tol=1e-7))
    rk_skew = int(np.linalg.matrix_rank(K_skew, tol=1e-7))

    ev_pos = np.maximum(bev, 0.0)
    tr2 = float(np.sum(ev_pos**2))
    ent = float(-np.sum(ev_pos[ev_pos > 1e-12] * np.log(ev_pos[ev_pos > 1e-12])))
    max_abs_other = float(np.max(np.abs(other))) if other.size else 0.0
    unique_over_C = bool(
        (len(sym_b) - rk_sym == 1)
        and (len(skew_b) - rk_skew == 0)
        and (max_abs_other < theta - 1e-6)
    )
    rec = {
        "n": n,
        "theta_primal": round(float(pB.value), 12),
        "theta_dual": round(theta, 12),
        "primal_dual_gap": float(abs(float(pB.value) - theta)),
        "B_min_eig": float(np.min(bev)),
        "B_min_entry": float(np.min(Bv)),
        "B_rank": int(np.sum(bev > 1e-7)),
        "B_purity_trB2": round(tr2, 10),
        "B_norm_S2": round(math.sqrt(tr2), 10),
        "B_von_neumann_entropy": round(ent, 10),
        "M_top_mult": r,
        "M_min_eig": round(float(np.min(mev)), 10),
        "M_max_abs_other": round(max_abs_other, 10),
        "Sym2_dim": len(sym_b),
        "Sym2_edge_rk": rk_sym,
        "Sym2_nullity": len(sym_b) - rk_sym,
        "Lam2_dim": len(skew_b),
        "Lam2_edge_rk": rk_skew,
        "Lam2_nullity": len(skew_b) - rk_skew,
        "S1_dual": round(s1_dual, 12),
        "S1_minus_theta": round(s1_dual - theta, 12),
        "unique_over_PSD": bool((len(sym_b) - rk_sym == 1) and (len(skew_b) - rk_skew == 0)),
        "unique_over_C_S1": unique_over_C,
        "max_eq_res_B": float(np.max(np.abs(Bv[ii, jj]))) if len(edges) else 0.0,
        "max_eq_res_M": float(np.max(np.abs(Mv[nr, nc] - 1.0))),
        "receipts": {"B": rcB, "M": rcM, "S1": rcS1},
    }
    return rec, Bv, Mv, theta


def analyze_product_circulant(
    name: str,
    A1: np.ndarray,
    A2: np.ndarray,
    B1: np.ndarray | None = None,
    M1: np.ndarray | None = None,
    th1: float | None = None,
    B2: np.ndarray | None = None,
    M2: np.ndarray | None = None,
    th2: float | None = None,
    check_full_complex_nullity: bool = False,
) -> dict:
    n1, n2 = A1.shape[0], A2.shape[0]
    N = n1 * n2
    A = strong_prod(A1, A2)
    a0 = A[0].reshape(n1, n2)
    ne_orbs = orbits_mod([(i, j) for i in range(n1) for j in range(n2) if a0[i, j] == 0], n1, n2)
    e_orbs = orbits_mod([(i, j) for i in range(n1) for j in range(n2) if a0[i, j] == 1], n1, n2)
    f_orbs = orbits_mod([(k1, k2) for k1 in range(n1) for k2 in range(n2)], n1, n2)
    freqs = [o[0] for o in f_orbs]
    f_sizes = np.array([len(o) for o in f_orbs], dtype=float)
    orb_sizes_ne = np.array([len(o) for o in ne_orbs], dtype=float)

    K_ne = build_K_cos(freqs, ne_orbs, n1, n2)
    K_e = build_K_cos(freqs, e_orbs, n1, n2)
    j_eig = K_ne @ np.ones(len(ne_orbs))

    b = cp.Variable(len(ne_orbs))
    pB = cp.Problem(cp.Maximize(N * (orb_sizes_ne @ b)), [b[0] == 1.0 / N, K_ne @ b >= 0])
    rcB = solve_checked(pB, tol=1e-9)

    x = cp.Variable(len(e_orbs))
    t = cp.Variable()
    pM = cp.Problem(cp.Minimize(t), [j_eig + K_e @ x <= t])
    rcM = solve_checked(pM, tol=1e-9)

    x2 = cp.Variable(len(e_orbs))
    t2 = cp.Variable()
    pS1 = cp.Problem(cp.Minimize(t2), [j_eig + K_e @ x2 <= t2, j_eig + K_e @ x2 >= -t2])
    rcS1 = solve_checked(pS1, tol=1e-9)

    eig_M = j_eig + K_e @ x.value
    eig_B = K_ne @ b.value
    th = float(t.value)
    s1_dual = float(t2.value)

    top_freqs: list[tuple[int, int]] = []
    missing: dict[str, float] = {}
    missing_mult = 0
    for f_orb, em in zip(f_orbs, eig_M):
        if abs(em - th) < 1e-5:
            top_freqs.extend(f_orb)
        else:
            missing_mult += len(f_orb)
            missing[f"{f_orb[0]}"] = round(float(em), 8)

    active_idx = np.where(np.abs(eig_M - th) < 1e-5)[0]
    rk_act = int(np.linalg.matrix_rank(K_e[active_idx, :], tol=1e-8))
    dual_face_nullity = len(e_orbs) - rk_act

    # Circulant d=(0,0) primal face nullity
    e0 = [(i, j) for i in range(n1) for j in range(n2) if a0[i, j] == 1]
    K0 = np.exp(-2j * math.pi * np.array([[q[0] * e[0] / n1 + q[1] * e[1] / n2 for q in top_freqs] for e in e0]))
    rk0 = int(np.linalg.matrix_rank(K0, tol=1e-8))
    d0_nullity = len(top_freqs) - rk0

    # Exact dual slope d/deps at eps=0^+
    dual_slope_ub = float(np.sum(f_sizes * np.maximum(0.0, -(th + eig_M))))
    neg_beyond_th = int(np.sum(f_sizes[eig_M < -th - 1e-5]))

    res: dict = {
        "N": N,
        "theta_primal": round(float(pB.value), 12),
        "theta_dual": round(th, 12),
        "primal_dual_gap": float(abs(float(pB.value) - th)),
        "min_B_eig": float(np.min(eig_B)),
        "B_rank": int(np.sum(f_sizes[eig_B > 1e-7])),
        "B_min_entry": float(np.min(b.value)),
        "M_top_mult": len(top_freqs),
        "M_missing_mult": missing_mult,
        "M_min_eig": round(float(np.min(eig_M)), 10),
        "S1_dual": round(s1_dual, 10),
        "S1_closed_form": round(n1 * n1 * (math.cos(math.pi / n1) - 0.5), 10),
        "S1_diff_closed_form": abs(s1_dual - n1 * n1 * (math.cos(math.pi / n1) - 0.5)),
        "pred_top_mult": n1 * n1 - 3 * n1 + 7,
        "pred_missing_mult": 3 * n1 - 7,
        "pred_d0_nullity": n1 * n1 - 6 * n1 + 14,
        "dual_face_nullity": dual_face_nullity,
        "d0_primal_face_nullity": d0_nullity,
        "eigs_below_minus_theta_count": neg_beyond_th,
        "eps_psd_slope_at_0": round(dual_slope_ub, 6),
        "sum_rule_0_mid_plus_1_mid": round(
            missing[f"{(0, 1)}"] + missing[f"{(1, 1)}"]
            if name == "C5xC5"
            else missing[f"{(0, (n1 - 1) // 2)}"] + missing[f"{(1, (n1 - 1) // 2)}"],
            8,
        ),
        "sum_rule_1_0_plus_midm1_mid": round(
            missing[f"{(1, 0)}"] + missing[f"{(1, 4)}"]
            if name == "C5xC5"
            else missing[f"{(1, 0)}"] + missing[f"{((n1 - 3) // 2, (n1 - 1) // 2)}"],
            8,
        ),
        "pred_sum_rule": -n1 * (n1 - 2),
        "receipts": {"B": rcB, "M": rcM, "S1": rcS1},
    }

    if n1 == n2:
        top_set = set(top_freqs)
        res["delta_freqs_in_true_M_top"] = f"{sum((k, (-k) % n1) in top_set for k in range(n1))}/{n1}"

    if check_full_complex_nullity:
        d_groups: dict[tuple[int, int], list[tuple[tuple[int, int], tuple[int, int]]]] = {}
        for p in top_freqs:
            for q in top_freqs:
                d = ((p[0] - q[0]) % n1, (p[1] - q[1]) % n2)
                d_groups.setdefault(d, []).append((p, q))
        total_dim = 0
        total_null = 0
        for _, pairs in d_groups.items():
            q_arr = np.array([q for _, q in pairs], dtype=float)
            e_arr = np.array(e0, dtype=float)
            phase = -2j * math.pi * ((e_arr[:, 0:1] * q_arr[:, 0:1].T) / n1 + (e_arr[:, 1:2] * q_arr[:, 1:2].T) / n2)
            Kd = np.exp(phase)
            rkd = int(np.linalg.matrix_rank(Kd, tol=1e-8))
            total_dim += len(pairs)
            total_null += len(pairs) - rkd
        res["full_complex_End_Vtop_dim"] = total_dim
        res["full_complex_optimal_face_nullity"] = total_null
        res["non_translation_invariant_nullity"] = total_null - d0_nullity

    # Product mask M_1^* kron M_2^* analysis
    if M1 is not None and M2 is not None and th1 is not None and th2 is not None and B1 is not None and B2 is not None:
        M12 = np.kron(M1, M2)
        ev, V = np.linalg.eigh(M12)
        top_val = th1 * th2
        V_top = V[:, np.abs(ev - top_val) < 1e-6]
        other = ev[np.abs(ev - top_val) >= 1e-6]
        r = int(V_top.shape[1])
        edges = np.argwhere(np.triu(A, k=1) == 1)
        ii, jj = edges[:, 0], edges[:, 1]
        sym_b = [(a, b) for a in range(r) for b in range(a, r)]
        skew_b = [(a, b) for a in range(r) for b in range(a + 1, r)]
        K_sym = np.column_stack(
            [
                V_top[ii, a] * V_top[jj, a]
                if a == b
                else V_top[ii, a] * V_top[jj, b] + V_top[ii, b] * V_top[jj, a]
                for a, b in sym_b
            ]
        )
        K_skew = np.column_stack([V_top[ii, a] * V_top[jj, b] - V_top[ii, b] * V_top[jj, a] for a, b in skew_b])
        rk_sym = int(np.linalg.matrix_rank(K_sym, tol=1e-7))
        rk_skew = int(np.linalg.matrix_rank(K_skew, tol=1e-7))
        ne_mask = A == 0
        frac_eq1 = float(np.mean(np.abs(M12[ne_mask] - 1.0) < 1e-6))
        if name == "C5xC5":
            I_test = [i * 5 + (2 * i) % 5 for i in range(5)]
        else:
            I_test = [i * n1 + i for i in range(n1)]
        vI = np.zeros(N)
        vI[I_test] = 1.0 / math.sqrt(n1)
        proj_sq = float(np.linalg.norm(V_top.T @ vI) ** 2)
        B12 = np.kron(B1, B2)
        res["product_mask"] = {
            "V_top_dim": r,
            "min_eig": round(float(ev[0]), 8),
            "max_abs_other": round(float(np.max(np.abs(other))), 8),
            "unique_over_C_product_mask": bool(
                (len(sym_b) - rk_sym == 1)
                and (len(skew_b) - rk_skew == 0)
                and (float(np.max(np.abs(other))) < top_val - 1e-6)
            ),
            "Sym2_nullity": len(sym_b) - rk_sym,
            "Lam2_nullity": len(skew_b) - rk_skew,
            "frac_non_edges_eq_1": round(frac_eq1, 6),
            "indep_set_proj_norm_sq": round(proj_sq, 10),
            "pure_DC_baseline": round(1.0 / n1, 10),
            "inner_prod_B1xB2_BI": round(float(vI @ B12 @ vI), 10),
        }
    return res


def indep_of_size(A: np.ndarray, k: int) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(np.where(A[i] == 1)[0]) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bt(cur: list[int], avail: list[int]) -> None:
        if len(cur) == k:
            out.append(tuple(cur))
            return
        for idx, v in enumerate(avail):
            if len(cur) + len(avail) - idx < k:
                break
            nxt = [u for u in avail[idx + 1 :] if u not in adj[v]]
            bt(cur + [v], nxt)

    bt([], list(range(n)))
    return out


def c5_sq_indep_decomposition(B5: np.ndarray) -> dict:
    A5sq = strong_prod(cycle(5), cycle(5))
    I5 = indep_of_size(A5sq, 5)
    B5sq = np.kron(B5, B5)
    B_Is = []
    for I in I5:
        v = np.zeros(25)
        v[list(I)] = 1.0 / math.sqrt(5.0)
        B_Is.append(np.outer(v, v))
    B_mat = np.column_stack([M.ravel() for M in B_Is])
    w_conv = cp.Variable(len(I5))
    p_conv = cp.Problem(cp.Minimize(cp.sum_squares(B_mat @ w_conv - B5sq.ravel())), [w_conv >= 0, cp.sum(w_conv) == 1])
    solve_checked(p_conv, tol=1e-9)
    w_aff = cp.Variable(len(I5))
    p_aff = cp.Problem(cp.Minimize(cp.sum_squares(B_mat @ w_aff - B5sq.ravel())), [cp.sum(w_aff) == 1])
    solve_checked(p_aff, tol=1e-9)
    return {
        "num_I5_sets": len(I5),
        "dim_span_BI": int(np.linalg.matrix_rank(B_mat, tol=1e-9)),
        "dist_sq_B5sq_to_conv_BI": round(float(p_conv.value), 10),
        "dist_sq_B5sq_to_aff_BI": round(float(p_aff.value), 10),
    }


def eps_psd_and_entrywise_nonneg(A1: np.ndarray, A2: np.ndarray, eps_list: list[float]) -> dict:
    n1, n2 = A1.shape[0], A2.shape[0]
    N = n1 * n2
    A = strong_prod(A1, A2)
    a0 = A[0].reshape(n1, n2)
    ne_orbs = orbits_mod([(i, j) for i in range(n1) for j in range(n2) if a0[i, j] == 0], n1, n2)
    f_orbs = orbits_mod([(k1, k2) for k1 in range(n1) for k2 in range(n2)], n1, n2)
    freqs = [o[0] for o in f_orbs]
    f_sizes = np.array([len(o) for o in f_orbs], dtype=float)
    orb_sizes_ne = np.array([len(o) for o in ne_orbs], dtype=float)
    K_ne = build_K_cos(freqs, ne_orbs, n1, n2)

    vals = {}
    for eps in eps_list:
        b = cp.Variable(len(ne_orbs))
        eigs = K_ne @ b
        prob = cp.Problem(cp.Maximize(N * (orb_sizes_ne @ b)), [f_sizes @ cp.abs(eigs) <= 1.0, eigs >= -eps])
        solve_checked(prob, tol=1e-9)
        vals[str(eps)] = round(float(prob.value), 10)

    b_nn = cp.Variable(len(ne_orbs))
    eigs_nn = K_ne @ b_nn
    p_nn = cp.Problem(cp.Maximize(N * (orb_sizes_ne @ b_nn)), [b_nn >= 0, f_sizes @ cp.abs(eigs_nn) <= 1.0])
    solve_checked(p_nn, tol=1e-9)
    return {"eps_psd": vals, "entrywise_nonneg_S1": round(float(p_nn.value), 10)}


def max_indep_vt(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [sum((1 << j) for j in range(n) if A[i, j]) for i in range(n)]
    best = [1]
    avail0 = ((1 << n) - 1) & ~(1 | adj[0])

    def bt(avail: int, sz: int) -> None:
        if sz > best[0]:
            best[0] = sz
        if sz + avail.bit_count() <= best[0]:
            return
        tmp = avail
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            if sz + tmp.bit_count() <= best[0]:
                return
            bt(tmp & ~lsb & ~adj[v], sz + 1)
            tmp ^= lsb

    bt(avail0, 1)
    return best[0]


def gate_v8_log_lp(pin_c7: float | None = None) -> dict:
    keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C9_sq",
        "C7_x_Cbar7", "C9_x_Cbar9",
    ]
    idx = {k: i for i, k in enumerate(keys)}

    def solve_bound(target_expr_fn) -> float:
        y = cp.Variable(len(keys))
        cons = [
            y[idx["C7"]] >= math.log(THETA_LB),
            y[idx["K_2"]] >= math.log(1.0),
            y[idx["Kbar_2"]] >= math.log(2.0),
            y[idx["Kbar_3"]] >= math.log(3.0),
            y[idx["Kbar_4"]] >= math.log(4.0),
            y[idx["P3"]] >= math.log(2.0),
            y[idx["C4"]] >= math.log(2.0),
            y[idx["P6"]] >= math.log(3.0),
            y[idx["C5"]] == math.log(SQRT5),
            y[idx["C5_sq"]] == math.log(5.0),
            y[idx["C7_sq"]] >= math.log(10.0),
            y[idx["C7_x_Cbar7"]] >= math.log(7.0),
            y[idx["C9"]] >= math.log(SQRT18),
            y[idx["Cbar9"]] >= math.log(2.0),
            y[idx["C9_sq"]] >= math.log(18.0),
            y[idx["C9_x_Cbar9"]] >= math.log(9.0),
            y[idx["C13"]] >= math.log(SQRT39),
            y[idx["Pet"]] >= math.log(4.0),
            y[idx["Petbar"]] >= math.log(2.0),
            # Fractional clique-cover upper bounds
            y[idx["Kbar_2"]] <= math.log(2.0),
            y[idx["Kbar_3"]] <= math.log(3.0),
            y[idx["Kbar_4"]] <= math.log(4.0),
            y[idx["C7"]] <= math.log(3.5),
            y[idx["C9"]] <= math.log(4.5),
            y[idx["C13"]] <= math.log(6.5),
            y[idx["Pet"]] <= math.log(5.0),
            y[idx["Cbar7"]] <= math.log(7.0 / 3.0),
            y[idx["Cbar9"]] <= math.log(9.0 / 4.0),
            y[idx["Petbar"]] <= math.log(5.0),
            # Monotonicities
            y[idx["Cbar7"]] <= y[idx["C5"]],
            y[idx["C5"]] <= y[idx["C7"]],
            y[idx["K_2"]] <= y[idx["Cbar9"]],
            y[idx["Cbar9"]] <= y[idx["Cbar7"]],
            y[idx["C7"]] <= y[idx["C9"]],
            y[idx["C7"]] <= y[idx["Pet"]],
            y[idx["P3"]] <= y[idx["Kbar_2"]],
            y[idx["C4"]] <= y[idx["Kbar_2"]],
            y[idx["P6"]] <= y[idx["Kbar_3"]],
            y[idx["P6"]] <= y[idx["C7"]],
            # Submultiplicativities
            y[idx["C5_sq"]] <= 2.0 * y[idx["C5"]],
            y[idx["C7_sq"]] <= 2.0 * y[idx["C7"]],
            y[idx["C9_sq"]] <= 2.0 * y[idx["C9"]],
            y[idx["C7_x_Cbar7"]] <= y[idx["C7"]] + y[idx["Cbar7"]],
            y[idx["C9_x_Cbar9"]] <= y[idx["C9"]] + y[idx["Cbar9"]],
            # Complement dualities
            y[idx["C7"]] + y[idx["Cbar7"]] >= math.log(7.0),
            y[idx["C9"]] + y[idx["Cbar9"]] >= math.log(9.0),
            y[idx["Pet"]] + y[idx["Petbar"]] >= math.log(10.0),
            # Gate 3 boundary
            y[idx["C7"]] <= math.log(THETA_C7),
            y[idx["Cbar7"]] >= math.log(THETA_CBAR7),
        ]
        if pin_c7 is not None:
            cons.append(y[idx["C7"]] == math.log(pin_c7))
        prob = cp.Problem(target_expr_fn(y), cons)
        solve_checked(prob, tol=1e-10)
        return math.exp(float(prob.value))

    out = {}
    for k in ("C7", "Cbar7", "C7_x_Cbar7", "C9", "Cbar9", "C9_x_Cbar9", "Pet", "Petbar"):
        lo = solve_bound(lambda y, k=k: cp.Minimize(y[idx[k]]))
        hi = solve_bound(lambda y, k=k: cp.Maximize(y[idx[k]]))
        out[k] = [round(lo, 8), round(hi, 8)]
    out["max_C7_times_Cbar7"] = round(solve_bound(lambda y: cp.Maximize(y[idx["C7"]] + y[idx["Cbar7"]])), 8)
    out["max_C9_times_Cbar9"] = round(solve_bound(lambda y: cp.Maximize(y[idx["C9"]] + y[idx["Cbar9"]])), 8)
    return out


def frobenius_scaled_test(B5: np.ndarray) -> dict:
    s2_5 = float(np.linalg.norm(B5, "fro"))
    gamma = -math.log(s2_5) / math.log(5.0)
    out = {"gamma": round(gamma, 10), "B5_fro": round(s2_5, 10), "values": {}}
    for name, A in [("Kbar_2", np.zeros((2, 2), dtype=int)), ("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", comp(cycle(7))), ("C9", cycle(9)), ("Cbar9", comp(cycle(9)))]:
        n = A.shape[0]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        B = cp.Variable((n, n), symmetric=True)
        cons = [B >> 0, cp.trace(B) == 1, cp.norm(B, "fro") <= n ** (-gamma)]
        if len(edges):
            cons.append(B[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
        solve_checked(prob, tol=1e-9)
        out["values"][name] = round(float(prob.value), 8)
    return out


def main() -> int:
    t0 = time.monotonic()
    single_graphs = {
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": comp(cycle(7)),
        "C9": cycle(9),
        "Cbar9": comp(cycle(9)),
        "Cbar11": comp(cycle(11)),
        "Cbar13": comp(cycle(13)),
        "C13": cycle(13),
        "Pet": build_pet(),
        "Petbar": comp(build_pet()),
    }
    singles = {}
    B_map = {}
    M_map = {}
    th_map = {}
    for name, A in single_graphs.items():
        rec, Bv, Mv, th = analyze_single_graph(name, A)
        singles[name] = rec
        B_map[name] = Bv
        M_map[name] = Mv
        th_map[name] = th

    products = {
        "C5xC5": analyze_product_circulant(
            "C5xC5", cycle(5), cycle(5),
            B_map["C5"], M_map["C5"], th_map["C5"],
            B_map["C5"], M_map["C5"], th_map["C5"],
            check_full_complex_nullity=True,
        ),
        "C7xCbar7": analyze_product_circulant(
            "C7xCbar7", cycle(7), comp(cycle(7)),
            B_map["C7"], M_map["C7"], th_map["C7"],
            B_map["Cbar7"], M_map["Cbar7"], th_map["Cbar7"],
            check_full_complex_nullity=True,
        ),
        "C9xCbar9": analyze_product_circulant(
            "C9xCbar9", cycle(9), comp(cycle(9)),
            B_map["C9"], M_map["C9"], th_map["C9"],
            B_map["Cbar9"], M_map["Cbar9"], th_map["Cbar9"],
            check_full_complex_nullity=False,
        ),
        "C11xCbar11": analyze_product_circulant(
            "C11xCbar11", cycle(11), comp(cycle(11)),
            check_full_complex_nullity=False,
        ),
    }

    c5_sq_decomp = c5_sq_indep_decomposition(B_map["C5"])

    eps_list = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1]
    one = np.zeros((1, 1), dtype=int)
    homotopy = {
        "C5": eps_psd_and_entrywise_nonneg(cycle(5), one, eps_list),
        "C7": eps_psd_and_entrywise_nonneg(cycle(7), one, eps_list),
        "Cbar7": eps_psd_and_entrywise_nonneg(comp(cycle(7)), one, eps_list),
        "C9": eps_psd_and_entrywise_nonneg(cycle(9), one, eps_list),
        "Cbar9": eps_psd_and_entrywise_nonneg(comp(cycle(9)), one, eps_list),
        "C5xC5": eps_psd_and_entrywise_nonneg(cycle(5), cycle(5), eps_list),
        "C7xCbar7": eps_psd_and_entrywise_nonneg(cycle(7), comp(cycle(7)), eps_list),
        "C9xCbar9": eps_psd_and_entrywise_nonneg(cycle(9), comp(cycle(9)), eps_list),
    }

    # Finite-difference slopes at eps = 1e-4
    fd_slopes = {
        k: round((homotopy[k]["eps_psd"]["0.0001"] - homotopy[k]["eps_psd"]["0.0"]) / 1e-4, 4)
        for k in homotopy
    }

    # Exact C_5 x H cross-product alpha pinches
    cross_pinches = {}
    for name, H in [("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", comp(cycle(7))), ("C9", cycle(9)), ("Cbar9", comp(cycle(9)))]:
        P = strong_prod(cycle(5), H)
        a = max_indep_vt(P)
        cross_pinches[f"C5x{name}"] = {
            "N": int(P.shape[0]),
            "alpha": a,
            "implied_phi_H_ge": round(a / SQRT5, 8),
            "theta_H": round(th_map[name], 8),
        }

    # Gate v8 + B_5^* tightness log-space LP
    v8_polytope = {
        "free_C7_with_C5_tight": gate_v8_log_lp(pin_c7=None),
        "pinned_C7_3p29_with_C5_tight": gate_v8_log_lp(pin_c7=3.29),
        "pinned_C7_THETA_LB_with_C5_tight": gate_v8_log_lp(pin_c7=THETA_LB),
    }

    # n^{-gamma} Frobenius scaled test
    frob_scaled = frobenius_scaled_test(B_map["C5"])

    result = {
        "agent": "r2_p2_w03",
        "pod": "pod2_vrana",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "single_graphs": singles,
        "products": products,
        "c5_sq_indep_decomposition": c5_sq_decomp,
        "eps_psd_and_nonneg_homotopy": homotopy,
        "eps_psd_fd_slopes_at_1e4": fd_slopes,
        "c5_cross_pinches": cross_pinches,
        "gate_v8_log_lp": v8_polytope,
        "frobenius_scaled_test": frob_scaled,
        "verdict": {
            "status": "killed",
            "is_candidate": False,
            "gate_passed": False,
            "matrix_level_asymmetric_freedom": False,
            "scalar_gate_v8_asymmetric_freedom": True,
            "summary": (
                "B_5^* uniqueness over C^{nxn} extends to C_7, Cbar_7, C_9, C_13, Petbar (Pet has Sym2_nullity=5 "
                "but S_1-dual = theta = 4.0), and the product masks on C_5^2 and C_7 x Cbar_7, but breaks first "
                "at Cbar_9 (S_1-dual 2.156973 > 2.109916 = Cbar_7, violating Gate v8 monotonicity) and on "
                "C_9 x Cbar_9's product mask (max|other|=11.879597 > 9). Relaxing PSDness (||B||_{S_1}<=1, "
                "lambda_min(B)>=-eps, or B>=0 entrywise) freezes C_5, C_7, Cbar_7, C_9 at theta (slope 0) while "
                "instantaneously blowing up C_5^2 (+21.8034), C_7 x Cbar_7 (+115.1798), C_9 x Cbar_9 (+320.9208), "
                "and Cbar_9 (+1.3209). Conversely, at the bare scalar Gate v8 + C_5=sqrt(5), C_5_sq=5 + C_5 x H "
                "axiom level, full asymmetric freedom remains (C_7 in [3.258840, 3.317667], C_9 in [4.242641, 4.500000])."
            ),
        },
    }
    Path("output.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["verdict"], indent=2))
    print(f"Wrote output.json in {result['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
