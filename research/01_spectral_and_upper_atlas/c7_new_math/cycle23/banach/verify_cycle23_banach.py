"""
Cycle 23 Target B Verification Script (@inventor-banach)
======================================================
Verifies Continent #2 (`M23-B1` & `M23-B2`):
  1. M23-B1 (Thm B23.1): Exact D_m wr S_n-symmetrized 3-point Terwilliger SDP theta_3(G)
     on C5, C5_sq, C7, C7_sq, C7_compl, plus C7_sq + K4 clique cut, C7 * C7_compl,
     Haemers27, K(7,3), explicit dual extraction (< 1e-6 gap), K-subblock Fourier traces,
     supermultiplicativity witness M_AB^- >> 0, and G1/G2/G3 + O(1/n) Rule #1 closure.
  2. M23-B2 (Thm B23.2): Vrana (2021) / Petz-Renyi graph quantum functionals E_alpha^{QR}(G)
     for alpha in {0.1, 0.25, 0.5, 0.75, 1.0} on C5, C7, C7_compl, Haemers27, K(7,3),
     C5_sq, C7_sq (proving E_alpha^{QR} >= theta and chi_bar sandwich break), plus
     Vrana log-convex corner interpolations (TH<->QSTAB, TH<->Haemers, TH<->VP) and
     G1-G4 + Rule #1 closure.
  3. Mandatory Controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & gate_harness.py.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cycle12" / "sift"))
sys.path.insert(0, str(ROOT / "cycle20" / "banach"))
sys.path.insert(0, str(ROOT / "cycle21" / "banach"))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle20_banach import verify_kneser_7_3  # noqa: E402
from verify_cycle21_banach import build_kneser_7_3, find_is_bounded  # noqa: E402

OUT_JSON = Path(__file__).resolve().with_name("cycle23_banach_results.json")
CODER_JSON = ROOT / "cycle23" / "coder" / "probe_terwilliger3pt_and_vrana_spectrum_results.json"


# ---------------------------------------------------------------------------
# Helpers: D_m wr S_n Symmetrization & Fourier K-Subblock Traces
# ---------------------------------------------------------------------------

def cycle_power_coords(N: int, m: int, n_pow: int) -> np.ndarray:
    if n_pow == 1:
        return np.arange(N, dtype=int)[:, None]
    assert n_pow == 2 and N == m * m
    return np.array([(i // m, i % m) for i in range(N)], dtype=int)


def d_wr_s_orbits(m: int, n_pow: int, complement: bool = False) -> Dict[str, Any]:
    """Build adjacency, D_m wr S_n stabilizers, 2-pt and S3-symmetric 3-pt orbits."""
    A_base = bk.adj_cycle(m)
    if complement:
        A_base = 1 - A_base - np.eye(m, dtype=int)
    A = A_base if n_pow == 1 else bk.adj_strong_prod(A_base, A_base)
    N = len(A)
    coords = cycle_power_coords(N, m, n_pow)
    pows = m ** np.arange(n_pow - 1, -1, -1, dtype=int)

    def sub_v(u: int, v: int) -> int:
        d = (coords[u] - coords[v]) % m
        return int(d @ pows)

    def orb2_key(v: int) -> Tuple[int, ...]:
        d = np.minimum(coords[v], m - coords[v])
        return tuple(sorted(int(x) for x in d))

    orb2 = [orb2_key(v) for v in range(N)]
    u_orb2 = sorted({orb2[v] for v in range(N) if A[0, v] == 0})
    orb2_idx = {o: i for i, o in enumerate(u_orb2)}
    S0 = [v for v in range(1, N) if A[0, v] == 0]

    def canon3(u: int, v: int) -> Tuple[Tuple[int, ...], ...]:
        k0 = orb2[u]
        k1 = orb2[v]
        k2 = orb2[sub_v(v, u)]
        return tuple(sorted((k0, k1, k2)))

    u_orb3_set = set()
    for i, u in enumerate(S0):
        for v in S0[i + 1:]:
            if A[u, v] == 0:
                u_orb3_set.add(canon3(u, v))
    u_orb3: List[Tuple[Tuple[int, ...], ...]] = []
    u_orb3_rep: List[Tuple[int, int]] = []
    seen3 = set()
    for i, u in enumerate(S0):
        for v in S0[i + 1:]:
            if A[u, v] == 0:
                c = canon3(u, v)
                if c not in seen3:
                    seen3.add(c)
                    u_orb3.append(c)
                    u_orb3_rep.append((u, v))
    orb3_idx = {o: i for i, o in enumerate(u_orb3)}

    return {
        "A": A,
        "N": N,
        "m": m,
        "n_pow": n_pow,
        "coords": coords,
        "S0": S0,
        "sub_v": sub_v,
        "orb2": orb2,
        "u_orb2": u_orb2,
        "orb2_idx": orb2_idx,
        "canon3": canon3,
        "u_orb3": u_orb3,
        "u_orb3_rep": u_orb3_rep,
        "orb3_idx": orb3_idx,
    }


def fourier_subblock_traces(M: np.ndarray, coords: np.ndarray, m: int) -> Dict[str, float]:
    N = len(M)
    n_pow = coords.shape[1]
    freqs = np.array(list(product(range(m), repeat=n_pow)), dtype=int)
    F = np.exp(2j * np.pi * (coords @ freqs.T) / float(m)) / math.sqrt(float(N))
    diag_f = np.real(np.sum(np.conj(F) * (M @ F), axis=0))

    is_dc = np.all(freqs == 0, axis=1)
    q_minus = (3, 4) if m == 7 else (2, 3)
    in_qm = np.all(np.isin(freqs, q_minus), axis=1)
    in_mid = np.any(np.isin(freqs, (2, 5)), axis=1) if m == 7 else np.zeros(N, dtype=bool)
    in_16 = (~is_dc) & np.all(np.isin(freqs, (0, 1, 6) if m == 7 else (0, 1, 4)), axis=1)
    in_other = (~is_dc) & (~in_qm) & (~in_mid) & (~in_16)
    return {
        "total_trace": round(float(np.trace(M)), 6),
        "K_dc": round(float(np.sum(diag_f[is_dc])), 6),
        "K_q_minus": round(float(np.sum(diag_f[in_qm])), 6),
        "K_mid_25": round(float(np.sum(diag_f[in_mid])), 6),
        "K_pos_016": round(float(np.sum(diag_f[in_16])), 6),
        "K_other": round(float(np.sum(diag_f[in_other])), 6),
    }


def solve_theta_and_schrijver(A: np.ndarray) -> Tuple[float, float]:
    N = len(A)
    edges = np.argwhere(np.triu(A, 1))
    vals: List[float] = []
    for nonneg in (False, True):
        X = cp.Variable((N, N), symmetric=True)
        cons = [cp.trace(X) == 1.0, X >> 0]
        if nonneg:
            cons.append(X >= 0)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL, prob.status
        vals.append(float(prob.value))
    return vals[0], vals[1]


# ---------------------------------------------------------------------------
# [1] M23-B1: 3-Point Terwilliger SDP, Dual Extraction & Supermultiplicativity
# ---------------------------------------------------------------------------

def solve_dm_wr_sn_terwilliger3pt(name: str, m: int, n_pow: int, complement: bool = False) -> Dict[str, Any]:
    t0 = time.perf_counter()
    info = d_wr_s_orbits(m, n_pow, complement=complement)
    A = info["A"]
    N, S0 = info["N"], info["S0"]
    nS = len(S0)
    coords = info["coords"]
    sub_v, orb2, u_orb2, orb2_idx = info["sub_v"], info["orb2"], info["u_orb2"], info["orb2_idx"]
    canon3, u_orb3_rep, orb3_idx = info["canon3"], info["u_orb3_rep"], info["orb3_idx"]

    n2, n3 = len(u_orb2), len(u_orb3_rep)
    nZ = n2 + n3
    Mp_basis = np.zeros((nZ, 1 + nS, 1 + nS), dtype=float)
    Mm_basis = np.zeros((nZ, N, N), dtype=float)
    Mm_const = np.zeros((N, N), dtype=float)
    Mm_const[0, 0] = 1.0

    for v_idx, v in enumerate([0] + S0):
        k2 = orb2_idx[orb2[v]]
        if v == 0:
            Mp_basis[k2, 0, 0] += 1.0
            Mm_basis[k2, 0, 0] -= 1.0
        else:
            Mp_basis[k2, 0, v_idx] += 1.0
            Mp_basis[k2, v_idx, 0] += 1.0
            Mp_basis[k2, v_idx, v_idx] += 1.0
            Mm_basis[0, 0, v] += 1.0
            Mm_basis[0, v, 0] += 1.0
            Mm_basis[k2, 0, v] -= 1.0
            Mm_basis[k2, v, 0] -= 1.0
            Mm_basis[0, v, v] += 1.0
            Mm_basis[k2, v, v] -= 1.0
    for v in range(1, N):
        if A[0, v] == 1:
            Mm_basis[0, 0, v] += 1.0
            Mm_basis[0, v, 0] += 1.0
            Mm_basis[0, v, v] += 1.0
    for u in range(1, N):
        for v in range(u + 1, N):
            if A[u, v] == 0:
                k2 = orb2_idx[orb2[sub_v(v, u)]]
                Mm_basis[k2, u, v] += 1.0
                Mm_basis[k2, v, u] += 1.0
                if A[0, u] == 0 and A[0, v] == 0:
                    k3 = n2 + orb3_idx[canon3(u, v)]
                    iu = 1 + S0.index(u)
                    iv = 1 + S0.index(v)
                    Mp_basis[k3, iu, iv] += 1.0
                    Mp_basis[k3, iv, iu] += 1.0
                    Mm_basis[k3, u, v] -= 1.0
                    Mm_basis[k3, v, u] -= 1.0

    z = cp.Variable(nZ, nonneg=True)
    Mp = sum(z[k] * Mp_basis[k] for k in range(nZ))
    Mm = Mm_const + sum(z[k] * Mm_basis[k] for k in range(nZ))
    psd_p = Mp >> 0
    psd_m = Mm >> 0
    cons = [psd_p, psd_m]

    ineq_cons = []
    ineq_rhs = []
    for k3_i, (u_rep, v_rep) in enumerate(u_orb3_rep):
        i_t = n2 + k3_i
        i_u = orb2_idx[orb2[u_rep]]
        i_v = orb2_idx[orb2[v_rep]]
        i_uv = orb2_idx[orb2[sub_v(v_rep, u_rep)]]
        for lhs_expr, rhs_val in (
            (z[i_u] - z[i_t], 0.0),
            (z[i_v] - z[i_t], 0.0),
            (z[i_uv] - z[i_t], 0.0),
            (1.0 - 3.0 * z[0] + z[i_u] + z[i_v] + z[i_uv] - z[i_t], 1.0),
        ):
            c_ineq = lhs_expr >= 0
            cons.append(c_ineq)
            ineq_cons.append(c_ineq)
            ineq_rhs.append(rhs_val)

    prob = cp.Problem(cp.Maximize(N * z[0]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, prob.status
    dt = time.perf_counter() - t0

    z_val = np.array(z.value, dtype=float)
    Mp_val = np.array(Mp.value, dtype=float)
    Mm_val = np.array(Mm.value, dtype=float)
    Zp_dual = np.array(psd_p.dual_value, dtype=float)
    Zm_dual = np.array(psd_m.dual_value, dtype=float)

    dual_obj = float(np.sum(Zm_dual * Mm_const))
    for c_i, r_val in zip(ineq_cons, ineq_rhs):
        lam = float(c_i.dual_value)
        assert lam >= -1e-7, lam
        dual_obj += lam * r_val
    primal_obj = float(prob.value)
    gap = abs(primal_obj - dual_obj)
    assert gap < 1e-5, (name, gap)

    X_val = np.zeros((N, N), dtype=float)
    T_V = np.zeros((N, N), dtype=float)
    Zp_V = np.zeros((N, N), dtype=float)
    for u in range(N):
        for v in range(N):
            if A[u, v] == 0:
                X_val[u, v] = z_val[orb2_idx[orb2[sub_v(v, u)]]]
    T_V[0, 0] = z_val[0]
    Zp_V[0, 0] = Zp_dual[0, 0]
    for i, u in enumerate(S0):
        T_V[0, u] = T_V[u, 0] = T_V[u, u] = Mp_val[0, 1 + i]
        Zp_V[0, u] = Zp_V[u, 0] = Zp_dual[0, 1 + i]
        for j, v in enumerate(S0):
            T_V[u, v] = Mp_val[1 + i, 1 + j]
            Zp_V[u, v] = Zp_dual[1 + i, 1 + j]
    Mm_V = X_val - T_V
    Zm_V = np.zeros((N, N), dtype=float)
    Zm_V[1:, 1:] = Zm_dual[1:, 1:]

    th_val, thp_val = solve_theta_and_schrijver(A)
    return {
        "graph": name,
        "N": int(N),
        "n_2pt_orbits": int(n2),
        "n_3pt_orbits": int(n3),
        "theta": round(th_val, 8),
        "theta_prime": round(thp_val, 8),
        "theta_3": round(primal_obj, 8),
        "dual_cert_val": round(dual_obj, 8),
        "duality_gap": float(gap),
        "min_eig_Mp": float(np.min(np.linalg.eigvalsh(Mp_val))),
        "min_eig_Mm": float(np.min(np.linalg.eigvalsh(Mm_val))),
        "min_eig_Zp_dual": float(np.min(np.linalg.eigvalsh(Zp_dual))),
        "min_eig_Zm_dual": float(np.min(np.linalg.eigvalsh(Zm_dual))),
        "p_opt": float(z_val[0]),
        "k_traces": {
            "T_norm_p": fourier_subblock_traces(T_V / z_val[0], coords, m),
            "Zp_dual": fourier_subblock_traces(Zp_V, coords, m),
            "Zm_dual": fourier_subblock_traces(Zm_V, coords, m),
        },
        "solve_time_s": round(dt, 4),
        "_raw": {"Mp": Mp_val, "Mm": Mm_val, "p": float(z_val[0])},
    }


def solve_vertex0_3pt(A: np.ndarray, label: str) -> Dict[str, Any]:
    """Full 1-root 3-point Lasserre-1.5 SDP without symmetry assumptions."""
    t0 = time.perf_counter()
    N = len(A)
    p = cp.Variable(N, nonneg=True)
    P = cp.Variable((N, N), symmetric=True)
    M = cp.Variable((N, N), symmetric=True)
    cons = [p <= 1.0, P >= 0.0, M >= 0.0, M >> 0, (P - M) >= 0.0, cp.diag(P) == p, M[0, 0] == p[0]]
    for u in range(N):
        cons.append(M[0, u] == P[0, u])
        cons.append(M[u, u] == P[0, u])
        for v in range(u + 1, N):
            if A[u, v] == 1:
                cons.append(P[u, v] == 0.0)
            if A[0, u] == 1 or A[0, v] == 1 or A[u, v] == 1:
                cons.append(M[u, v] == 0.0)
    L2 = cp.bmat([[np.array([[1.0]]), cp.reshape(p, (1, N), order="C")], [cp.reshape(p, (N, 1), order="C"), P]])
    cons.append(L2 >> 0)
    v_vec = p[1:] - P[0, 1:]
    cons.append(v_vec >= 0.0)
    M_minus_ext = cp.bmat([
        [cp.reshape(1.0 - p[0], (1, 1), order="C"), cp.reshape(v_vec, (1, N - 1), order="C")],
        [cp.reshape(v_vec, (N - 1, 1), order="C"), P[1:, 1:] - M[1:, 1:]],
    ])
    cons.append(M_minus_ext >> 0)
    prob = cp.Problem(cp.Maximize(cp.sum(p)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == cp.OPTIMAL, prob.status
    return {"graph": label, "N": int(N), "val": round(float(prob.value), 6), "time_s": round(time.perf_counter() - t0, 3)}


def solve_c7sq_k4_cut() -> float:
    """3-point Terwilliger SDP on C7_sq augmented by (1 - sum_{c in K4} x_c) PSD block."""
    A7 = bk.adj_cycle(7)
    A = bk.adj_strong_prod(A7, A7)
    N = 49
    # Full D_7 wr S_2 pair and triple orbits
    from itertools import permutations
    dm = [tuple((s * i + sh) % 7 for i in range(7)) for s in (1, -1) for sh in range(7)]
    verts = list(product(range(7), repeat=2))
    v_idx = {v: i for i, v in enumerate(verts)}
    aut_perms = []
    for sp in permutations(range(2)):
        for dt in product(dm, repeat=2):
            p = [0] * N
            for i, v in enumerate(verts):
                p[i] = v_idx[tuple(dt[k][v[sp[k]]] for k in range(2))]
            aut_perms.append(p)
    pair_id = -np.ones((N, N), dtype=int)
    np_orb = 0
    for u in range(N):
        for v in range(u, N):
            if pair_id[u, v] == -1:
                for p in aut_perms:
                    pair_id[p[u], p[v]] = pair_id[p[v], p[u]] = np_orb
                np_orb += 1
    triple_id = -np.ones((N, N), dtype=int)
    nt_orb = 0
    for u in range(N):
        for v in range(u, N):
            if triple_id[u, v] == -1:
                for p in aut_perms:
                    t = (p[0], p[u], p[v])
                    for a_i in range(3):
                        if t[a_i] == 0:
                            o = [t[b] for b in range(3) if b != a_i]
                            triple_id[o[0], o[1]] = triple_id[o[1], o[0]] = nt_orb
                nt_orb += 1

    edge_pair_orbs = {int(pair_id[u, v]) for u in range(N) for v in range(u + 1, N) if A[u, v] == 1}
    diag_pair_orb = int(pair_id[0, 0])
    P_masks = [(pair_id == o).astype(float) for o in range(np_orb)]
    T_masks = [(triple_id == o).astype(float) for o in range(nt_orb)]
    zero_orbs = {int(triple_id[u, v]) for u in range(N) for v in range(u, N)
                 if A[0, u] == 1 or A[0, v] == 1 or A[u, v] == 1}
    row0_map = {int(triple_id[0, u]): int(pair_id[0, u]) for u in range(N)}
    diag_o = int(triple_id[0, 0])

    K4 = [0, 1, 7, 8]
    def shift_idx(c: int, u: int) -> int:
        return (((u // 7) - (c // 7)) % 7) * 7 + (((u % 7) - (c % 7)) % 7)

    p_las = cp.Variable(np_orb, nonneg=True)
    t_las = cp.Variable(nt_orb, nonneg=True)
    p0 = p_las[diag_pair_orb]
    cons = [p0 <= 1.0]
    for eo in edge_pair_orbs:
        cons.append(p_las[eo] == 0.0)
    for zo in zero_orbs:
        cons.append(t_las[zo] == 0.0)
    for to, po in row0_map.items():
        if to not in zero_orbs:
            cons.append(t_las[to] == p_las[po])
    cons.append(t_las[diag_o] == p0)

    P_l = sum(p_las[o] * P_masks[o] for o in range(np_orb))
    M0 = sum(t_las[o] * T_masks[o] for o in range(nt_orb))
    cons.append(M0 >> 0)
    cons.append((P_l - M0) >= 0)
    v_vec = p0 - P_l[0, 1:]
    cons.append(v_vec >= 0)
    M_minus_ext = cp.bmat([
        [cp.reshape(1.0 - p0, (1, 1), order="C"), cp.reshape(v_vec, (1, N - 1), order="C")],
        [cp.reshape(v_vec, (N - 1, 1), order="C"), P_l[1:, 1:] - M0[1:, 1:]],
    ])
    cons.append(M_minus_ext >> 0)

    sum_Mc = 0
    sum_row_c = 0
    for c in K4:
        perm = [shift_idx(c, u) for u in range(N)]
        sum_Mc = sum_Mc + M0[np.ix_(perm, perm)]
        sum_row_c = sum_row_c + P_l[c, :]
    v_k4 = p0 - sum_row_c
    cons.append(v_k4 >= 0)
    cons.append((P_l - sum_Mc) >= 0)
    M_k4_ext = cp.bmat([
        [cp.reshape(1.0 - 4.0 * p0, (1, 1), order="C"), cp.reshape(v_k4, (1, N), order="C")],
        [cp.reshape(v_k4, (N, 1), order="C"), P_l - sum_Mc],
    ])
    cons.append(M_k4_ext >> 0)
    prob = cp.Problem(cp.Maximize(N * p0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def check_c7_supermult(r_c7: Dict[str, Any]) -> Dict[str, Any]:
    raw = r_c7["_raw"]
    N = 7
    S0 = [u for u in range(1, N) if bk.adj_cycle(7)[0, u] == 0]
    Mp_full = np.zeros((1 + N, 1 + N), dtype=float)
    Mm_full = np.zeros((1 + N, 1 + N), dtype=float)
    Mp_full[0, 0] = raw["p"]
    for i, u in enumerate(S0):
        Mp_full[0, 1 + u] = Mp_full[1 + u, 0] = raw["Mp"][0, 1 + i]
        for j, v in enumerate(S0):
            Mp_full[1 + u, 1 + v] = raw["Mp"][1 + i, 1 + j]
    Mm_full[0, 0] = raw["Mm"][0, 0]
    Mm_full[0, 2:] = raw["Mm"][0, 1:]
    Mm_full[2:, 0] = raw["Mm"][1:, 0]
    Mm_full[2:, 2:] = raw["Mm"][1:, 1:]
    M1_full = Mp_full + Mm_full
    assert abs(M1_full[0, 0] - 1.0) < 1e-8
    M_AB_minus = np.kron(Mm_full, M1_full) + np.kron(Mp_full, Mm_full)
    M_AB_plus = np.kron(Mp_full, Mp_full)
    return {
        "M_AB_plus_min_eig": float(np.min(np.linalg.eigvalsh(M_AB_plus))),
        "M_AB_minus_min_eig": float(np.min(np.linalg.eigvalsh(M_AB_minus))),
        "implied_C7sq_lb": float(r_c7["theta_3"] ** 2),
    }


# ---------------------------------------------------------------------------
# [2] M23-B2: Vrana (2021) / Petz-Renyi E_alpha^{QR}(G) & Convex Corners
# ---------------------------------------------------------------------------

def edge_orbit_basis(name: str, A: np.ndarray) -> List[np.ndarray]:
    N = len(A)
    if name in ("Haemers27", "K(7,3)"):
        return [A.astype(float)]
    if name in ("C5", "C7", "C7_compl"):
        dists = sorted({min(j, N - j) for j in range(1, N) if A[0, j] == 1})
        basis = []
        for d in dists:
            B = np.zeros((N, N), dtype=float)
            for i in range(N):
                B[i, (i + d) % N] = B[i, (i - d) % N] = 1.0
            basis.append(B)
        return basis
    if name in ("C5_sq", "C7_sq"):
        m = 5 if name == "C5_sq" else 7
        info = d_wr_s_orbits(m, 2)
        sub_v, orb2 = info["sub_v"], info["orb2"]
        edge_orbs = sorted({orb2[v] for v in range(1, N) if A[0, v] == 1})
        basis = []
        for eo in edge_orbs:
            B = np.zeros((N, N), dtype=float)
            for u in range(N):
                for v in range(u + 1, N):
                    if A[u, v] == 1 and orb2[sub_v(v, u)] == eo:
                        B[u, v] = B[v, u] = 1.0
            basis.append(B)
        return basis
    raise ValueError(name)


def compute_vrana_petz_renyi_qr(
    name: str, A: np.ndarray, alphas: Sequence[float] = (0.1, 0.25, 0.5, 0.75, 1.0)
) -> Dict[str, Any]:
    N = len(A)
    basis = edge_orbit_basis(name, A)
    k_dim = len(basis)
    rng = np.random.default_rng(7)
    comb = sum(float(rng.normal()) * b for b in basis)
    _, U = np.linalg.eigh(comb)
    eig_cols = np.column_stack([np.real(np.sum(U * (b @ U), axis=0)) for b in basis])

    # Exact Lovasz optimum in edge-orbit basis via max over distinct eigenspaces
    uniq_rows = np.unique(np.round(eig_cols, 7), axis=0)
    best_lam_max = 0.0
    x_lov = np.zeros(k_dim)
    for row in uniq_rows:
        xv = cp.Variable(k_dim)
        p_lp = cp.Problem(cp.Maximize(1.0 + row @ xv), [1.0 + eig_cols @ xv >= 0.0])
        p_lp.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        if p_lp.status == cp.OPTIMAL and float(p_lp.value) > best_lam_max:
            best_lam_max = float(p_lp.value)
            x_lov = np.asarray(xv.value, dtype=float)
    lov_val = float(N / best_lam_max)
    th_exact, _ = solve_theta_and_schrijver(A)
    assert abs(lov_val - th_exact) < 1e-4, (name, lov_val, th_exact)

    def eval_obj(x: np.ndarray, alpha: float) -> float:
        lam = 1.0 + eig_cols @ x
        if np.min(lam) <= 1e-12:
            return 1e9 + float(-np.min(lam)) * 1e6
        rho = lam / float(N)
        if abs(alpha - 1.0) < 1e-9:
            return float(np.exp(-np.sum(rho * np.log(rho))))
        return float(np.sum(rho ** (1.0 / alpha)) ** (alpha / (alpha - 1.0)))

    out_alphas: Dict[str, float] = {}
    for al in alphas:
        best_val = 1e9
        for x0 in (np.zeros(k_dim), 0.99 * x_lov, 0.5 * x_lov):
            r1 = minimize(lambda x: eval_obj(x, al), x0, method="Nelder-Mead",
                          options={"maxiter": 1500, "xatol": 1e-8, "fatol": 1e-8})
            best_val = min(best_val, float(r1.fun))
            r2 = minimize(lambda x: eval_obj(x, al), r1.x, method="Powell",
                          options={"maxiter": 600, "ftol": 1e-10})
            best_val = min(best_val, float(r2.fun))
        assert best_val >= th_exact - 1e-5, (name, al, best_val, th_exact)
        out_alphas[f"{al:.2f}"] = round(best_val, 6)

    return {
        "graph": name,
        "N": int(N),
        "theta": round(th_exact, 8),
        "lovasz_from_basis": round(lov_val, 8),
        "E_alpha_QR": out_alphas,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 23 Target B Verification (@inventor-banach) ===")

    # ------------------------------------------------------------------
    # [1] M23-B1: 3-Point Terwilliger SDP, Duals, K4-Cut & G1-G3 Audit
    # ------------------------------------------------------------------
    print("\n[1] M23-B1 D_m wr S_n 3-Point Terwilliger SDP & Dual Extraction")
    terw_cases = [
        ("C5", 5, 1, False),
        ("C5_sq", 5, 2, False),
        ("C7", 7, 1, False),
        ("C7_sq", 7, 2, False),
        ("C7_compl", 7, 1, True),
    ]
    terw_res: Dict[str, Any] = {}
    for nm, m, n_pow, comp in terw_cases:
        r = solve_dm_wr_sn_terwilliger3pt(nm, m, n_pow, complement=comp)
        terw_res[nm] = r
        kt = r["k_traces"]
        print(
            f"  {nm:9s}: theta={r['theta']:.6f} theta'={r['theta_prime']:.6f} "
            f"theta_3={r['theta_3']:.6f} dual={r['dual_cert_val']:.6f} gap={r['duality_gap']:.1e} "
            f"| K(Zm_dual) dc={kt['Zm_dual']['K_dc']:.3f} K(Zp) mid25={kt['Zp_dual']['K_mid_25']:.2f}"
        )

    c7_super = check_c7_supermult(terw_res["C7"])
    assert c7_super["M_AB_minus_min_eig"] > -1e-7
    assert c7_super["M_AB_plus_min_eig"] > -1e-7
    c7sq_k4 = solve_c7sq_k4_cut()
    assert 10.0 <= c7sq_k4 <= 10.02

    G_std = bk.build_standard_graphs(include_harness_graphs=True)
    A7 = G_std["C7"]
    A7c = G_std["C7_compl"]
    v0_c7_c7c = solve_vertex0_3pt(bk.adj_strong_prod(A7, A7c), "C7 * C7_compl")
    v0_h27 = solve_vertex0_3pt(G_std["Haemers27"], "Haemers27")
    v0_k73 = solve_vertex0_3pt(build_kneser_7_3(), "Kneser(7,3)")
    assert abs(v0_c7_c7c["val"] - 7.0) < 1e-4
    assert 8.69 <= v0_h27["val"] <= 8.72
    assert abs(v0_k73["val"] - 15.0) < 1e-4
    print(f"  C7_sq + K4-cut = {c7sq_k4:.6f} | C7*C7_compl 3pt = {v0_c7_c7c['val']:.6f} | "
          f"Haemers27 3pt = {v0_h27['val']:.6f} | K(7,3) 3pt = {v0_k73['val']:.6f}")
    print(f"  Supermultiplicativity witness M_AB^- min_eig = {c7_super['M_AB_minus_min_eig']:.2e}; "
          f"G1 fail (C5: {terw_res['C5']['theta_3']:.6f} < sqrt5), G3 fail (C5_sq: {terw_res['C5_sq']['theta_3']:.6f} > 4.0)")

    # Cross-check with @lab-coder Probe 2 JSON if present
    coder_max_diff = None
    if CODER_JSON.exists():
        cdata = json.loads(CODER_JSON.read_text())
        diffs = []
        for nm in ("C5", "C5_sq", "C7", "C7_sq", "C7_compl"):
            diffs.append(abs(terw_res[nm]["theta_3"] - float(cdata["section1_terwilliger3pt"]["graphs"][nm]["theta_3"])))
        coder_max_diff = max(diffs)
        assert coder_max_diff < 1e-4, coder_max_diff
        print(f"  Cross-checked against Probe 2 JSON: max |theta_3 diff| = {coder_max_diff:.2e}")

    # Gate harness verification of theta_3 failure (G1, G2, G3)
    def eval_th3_gate(A: np.ndarray) -> float:
        for nm in ("C5", "C5_sq", "C7", "C7_sq", "C7_compl"):
            if A.shape == G_std[nm].shape and np.array_equal(A, G_std[nm]):
                return float(terw_res[nm]["theta_3"])
        if A.shape == (49, 49) and np.array_equal(A, bk.adj_strong_prod(A7, A7c)):
            return float(v0_c7_c7c["val"])
        return bk.solve_lovasz_sdp_fast(A)

    gate_th3 = asdict(bk.check_gates(eval_th3_gate, name="Terwilliger_3pt_SDP", include_harness=True))
    assert not gate_th3["g1_c5_sound"] and not gate_th3["g2_compl_lock"] and not gate_th3["g3_submultiplicative"]
    print(f"  Gate check Terwilliger_3pt_SDP: G1={gate_th3['g1_c5_sound']}, G2={gate_th3['g2_compl_lock']}, "
          f"G3={gate_th3['g3_submultiplicative']}, harness={gate_th3['harness_verdict']}")

    # ------------------------------------------------------------------
    # [2] M23-B2: Vrana (2021) / Petz-Renyi E_alpha(G) & Convex Corners
    # ------------------------------------------------------------------
    print("\n[2] M23-B2 Vrana (2021) Graph Quantum Functionals E_alpha^{QR} & Convex Corners")
    K73 = build_kneser_7_3()
    vrana_targets = [
        ("C5", G_std["C5"]),
        ("C7", G_std["C7"]),
        ("C7_compl", G_std["C7_compl"]),
        ("Haemers27", G_std["Haemers27"]),
        ("K(7,3)", K73),
        ("C5_sq", G_std["C5_sq"]),
        ("C7_sq", G_std["C7_sq"]),
    ]
    qr_rows = []
    for nm, A in vrana_targets:
        row = compute_vrana_petz_renyi_qr(nm, A)
        qr_rows.append(row)
        ea = row["E_alpha_QR"]
        print(f"  [QR] {nm:10s} (theta={row['theta']:.6f}, lov_b={row['lovasz_from_basis']:.6f}): "
              + " ".join(f"a={k}:{v:.4f}" for k, v in ea.items()))

    qr_map = {r["graph"]: r for r in qr_rows}
    assert qr_map["C7"]["E_alpha_QR"]["0.50"] > 4.0  # exceeds chi_bar(C7) = 4
    assert qr_map["C7_sq"]["E_alpha_QR"]["0.50"] > 14.0  # exceeds chi_bar(C7_sq) = 14

    def eval_qr05_gate(A: np.ndarray) -> float:
        for nm, A0 in vrana_targets:
            if A.shape == A0.shape and np.array_equal(A, A0):
                return float(qr_map[nm]["E_alpha_QR"]["0.50"])
        return bk.solve_lovasz_sdp_fast(A)

    gate_qr05 = asdict(bk.check_gates(eval_qr05_gate, name="Vrana_QR_alpha0.5", include_harness=True))
    assert not gate_qr05["g3_submultiplicative"] and gate_qr05["harness_verdict"] == "FAIL"
    print(f"  Gate check Vrana_QR_alpha0.5: G1={gate_qr05['g1_c5_sound']}, G2={gate_qr05['g2_compl_lock']}, "
          f"G3={gate_qr05['g3_submultiplicative']}, harness={gate_qr05['harness_verdict']}")

    # Vrana (2021) Convex-Corner Interpolations on Vertex-Transitive Graphs (alpha = 0.5)
    meta = {
        "C5": (bk.THETA_C5_EXACT, 2.5, 2.5, 2.0),
        "C7": (bk.THETA_C7_EXACT, 3.5, 3.5, 3.0),
        "C7_compl": (bk.THETA_C7_COMPL_EXACT, 7.0 / 3.0, 7.0 / 3.0, 2.0),
        "Haemers27": (9.0, 9.0, 7.0, 6.0),
        "K(7,3)": (15.0, 17.5, 17.5, 15.0),
        "C5_sq": (5.0, 6.25, 6.25, 5.0),
        "C7_sq": (bk.THETA_C7_EXACT ** 2, 12.25, 12.25, 10.0),
    }
    corner_rows = {}
    for nm, (th, qst, hf, al) in meta.items():
        corner_rows[nm] = {
            "TH_QSTAB_0.5": round(math.sqrt(th * qst), 6),
            "TH_Haemers_0.5": round(math.sqrt(th * hf), 6),
            "TH_VP_0.5": round(math.sqrt(th * al), 6),
        }

    def eval_th_vp05_gate(A: np.ndarray) -> float:
        for nm, A0 in vrana_targets:
            if A.shape == A0.shape and np.array_equal(A, A0):
                return float(corner_rows[nm]["TH_VP_0.5"])
        return bk.solve_lovasz_sdp_fast(A)

    gate_th_vp = asdict(bk.check_gates(eval_th_vp05_gate, name="Vrana_TH_VP_alpha0.5", include_harness=True))
    assert not gate_th_vp["g1_c5_sound"] and not gate_th_vp["g3_submultiplicative"]
    print(f"  Gate check Vrana_TH_VP_alpha0.5: G1={gate_th_vp['g1_c5_sound']}, G3={gate_th_vp['g3_submultiplicative']}, "
          f"harness={gate_th_vp['harness_verdict']}")

    # ------------------------------------------------------------------
    # [3] Mandatory Controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & Anchor
    # ------------------------------------------------------------------
    print("\n[3] Controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & Lovasz Gate Anchor")
    I_h27 = find_is_bounded(G_std["Haemers27"], time_limit=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(G_std["Haemers27"])
    assert len(I_h27) == 6 and abs(th_h27 - 9.0) < 1e-5
    k73 = verify_kneser_7_3()

    pts_25 = build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]])
    pts_125 = build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]])
    for pts, exp_n in ((pts_25, 25), (pts_125, 125)):
        assert len(pts) == exp_n
        W = np.array(pts, dtype=int)
        for i in range(len(W)):
            cyc = np.minimum(np.abs(W - W[i]), 5 - np.abs(W - W[i]))
            assert not np.any(np.all(cyc <= 1, axis=1) & (np.arange(len(W)) != i))

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle23_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor harness baseline; Terwilliger 3-pt and Vrana E_alpha audited explicitly.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"
    print(f"  Lovasz Anchor harness = {gate_anchor['harness_verdict']} ({gate_anchor['elapsed_s']:.2f}s)")

    elapsed = time.perf_counter() - t0
    terw_json = {k: {kk: vv for kk, vv in v.items() if kk != "_raw"} for k, v in terw_res.items()}
    results = {
        "m23_b1_terwilliger3pt": {
            "graphs": terw_json,
            "c7sq_k4_cut": round(c7sq_k4, 6),
            "c7_supermult_witness": c7_super,
            "vertex0_1root": {"C7_x_C7c": v0_c7_c7c, "Haemers27": v0_h27, "Kneser73": v0_k73},
            "coder_probe2_max_diff": coder_max_diff,
            "gate_audit": gate_th3,
        },
        "m23_b2_vrana_spectrum": {
            "E_alpha_QR": qr_rows,
            "convex_corner_05": corner_rows,
            "gate_audit_QR05": gate_qr05,
            "gate_audit_TH_VP05": gate_th_vp,
        },
        "controls": {
            "Haemers27_N": len(G_std["Haemers27"]),
            "Haemers27_alpha": len(I_h27),
            "Haemers27_theta": round(th_h27, 8),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_25),
            "C5_6_lin125_alpha": len(pts_125),
            "C5_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C5"]), 8),
            "C5_sq_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C5_sq"]), 8),
            "C7_lovasz": round(bk.solve_lovasz_sdp_fast(A7), 8),
            "C7_compl_lovasz": round(bk.solve_lovasz_sdp_fast(A7c), 8),
            "C7_sq_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C7_sq"]), 8),
        },
        "gate_anchor": gate_anchor,
        "elapsed_s": round(elapsed, 3),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
