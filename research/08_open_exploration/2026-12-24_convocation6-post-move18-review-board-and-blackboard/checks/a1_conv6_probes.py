#!/usr/bin/env python3
"""Chair A1 Adversarial Red-Team Live Falsifiers — Convocation 6.

Tests the weakest lemma and key headline claims of ALL 8 proposals:
  T1-1: T1-1a theorem + pal4 duplicate-row + Dirac-mass CS gap + loop+pal3 falsifier
  T1-2: 2-block (Z_a, Y_1) synchronous PVM SDP on C_5, C_5^2, C_7, C_7^2, G_24, and P_2 u1-face
  T2-1: Circle invariant, L_k binomial moments, chain-rule identity, L2-1 max E_1 on P_1/P_2/P_3
  T2-2: Lee-defect derivative identity on M_H5 + poly deg=1..4 on r=2,3,4,6 + deg=5..7 on th_219 Edm
  T3-1: L(a,b) exactness + 1.0^r vs 1.011972^r bug + C_5[2,1,1,1,2]^{2,3,4} checks
  T3-2: Period-3 chiral shear d=2 (64), d=3 1-nb (512), and d=3 range-2 local search
  T4-1: idel_witness_n7_M3910.json 1.80x violation + Thm 15-1 + asymmetric/complex a_2 escape test
  T4-2: Halmos-Lovasz proof checks + C_7, G_24, C_5^2, C_7^2 k=11, Cbar_7^2, C_7^3 k=36 + T2_pal4+T4-2 SDP

Local macOS hygiene: single-threaded, CUDA_VISIBLE_DEVICES="", python3 -B -W error,
zero multiprocessing, dense <= 343x343, runtime < 45 s.
"""

from __future__ import annotations

import json
import math
import sys
import time
import warnings
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import csc_matrix

REPO = Path(__file__).resolve().parents[4]
MOVE12_DIR = REPO / "research/08_open_exploration/2026-12-23_move12-f14-tracial-sos-word-anatomy"
MOVE14_DIR = REPO / "research/08_open_exploration/2026-12-23_move14-idel-collapse-thm-and-phi2-exact-proof"
MOVE18_DIR = REPO / "research/08_open_exploration/2026-12-24_move18-cbar7sq-quartic-t4tr-and-routeb-sparse-l2"
EXP206_DIR = REPO / "research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs"
OUT_JSON = Path(__file__).resolve().parent / "a1_conv6_probes.json"

sys.path.insert(0, str(MOVE12_DIR))

import move12_tracial_sos_anatomy as m12  # noqa: E402

ALPHA = 2.0 * math.cos(math.pi / 7.0)
BETA0 = 1.0 / ALPHA
BAR_VT7 = 1.0 + 2.0 * BETA0
VT7 = 7.0 / BAR_VT7
F0 = VT7 * VT7 / 7.0
U1 = ALPHA - 1.0
U2 = 1.0 / (ALPHA + 1.0)
A1_COEFF = (1.0 - U1) / U1
A2_COEFF = (1.0 - U2) / U2
W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)
W7_ADJ = np.array([1.0, BETA0, 0.0, 0.0, 0.0, 0.0, BETA0], dtype=float)


def solve_lovasz_theta_general(A: np.ndarray) -> float:
    """Exact Lovasz theta(G) for small graph A (bool N x N) via primal SDP."""
    n = A.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(B[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(prob.value)


def solve_weighted_lovasz_c5(weights: list[float]) -> tuple[float, np.ndarray]:
    """Exact weighted Lovasz theta_w(C_5[w]) via dual SDP."""
    w = np.array(weights, dtype=float)
    sqw = np.sqrt(w)
    Q = np.outer(sqw, sqw)
    Y = cp.Variable((5, 5), symmetric=True)
    lam = cp.Variable()
    cons = [Y >> 0]
    for i in range(5):
        cons.append(Y[i, i] == lam)
        for j in range(i + 1, 5):
            # non-edges in C_5 are distance 2 or 3
            d = min((j - i) % 5, (i - j) % 5)
            if d >= 2:
                cons.append(Y[i, j] == 0.0)
    # Wait: dual formulation min t s.t. Y_ii = t, Y_ij = 0 on non-edges, Y >= Q
    cons2 = [Y - Q >> 0]
    for i in range(5):
        cons2.append(Y[i, i] == lam)
        for j in range(i + 1, 5):
            d = min((j - i) % 5, (i - j) % 5)
            if d >= 2:
                cons2.append(Y[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(lam), cons2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), Y.value


def dft_1d_matrix(q: int) -> np.ndarray:
    j = np.arange(q)
    return np.exp(-2j * math.pi * np.outer(j, j) / q)


def build_fourier_nd(q: int, n: int) -> np.ndarray:
    F1 = dft_1d_matrix(q)
    F = F1
    for _ in range(n - 1):
        F = np.kron(F, F1)
    return F


def c7_edge(d):
    return d[0] in (1, 6)


def c7sq_edge(d):
    return d[0] in (0, 1, 6) and d[1] in (0, 1, 6)


def cbar7sq_edge(d):
    # Strong product (Cbar_7)^{boxtimes 2}: closed nbr in Cbar_7 is {0, 2, 3, 4, 5}
    return d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5)


def c5_edge(d):
    return d[0] in (1, 4)


def c5sq_edge(d):
    return d[0] in (0, 1, 4) and d[1] in (0, 1, 4)


def solve_tracial_fast(G: dict, basis_words: list[tuple[int, ...]], comm: bool = False, max_iters: int = 4000, cuts: list[tuple[tuple[int, ...], tuple[int, ...], float]] | None = None, k_eq: float | None = None) -> dict:
    """Fast symmetry-reduced abelian tracial/comm SDP using SCS for large blocks (max_blk >= 50) else CLARABEL."""
    from collections import defaultdict
    N = G["N"]
    A = G["A"]
    T = G["T"]
    chi_table = G["chi_table"]
    chi_orbs = G["chi_orbs"]
    m = len(basis_words)
    canon = m12.make_canon_comm(G) if comm else m12.make_canon_tracial(G)

    key_to_idx: dict[tuple[int, ...], int] = {(): -1, (0,): 0}
    entries = []
    rev_words = [w[::-1] for w in basis_words]
    border_keys = []
    for wt in basis_words:
        k = canon(wt)
        if k is None:
            border_keys.append(-2)
            continue
        if k not in key_to_idx:
            key_to_idx[k] = len(key_to_idx) - 1
        border_keys.append(key_to_idx[k])

    for s_i, ws_rev in enumerate(rev_words):
        for t_i, wt in enumerate(basis_words):
            for a in range(N):
                wt_sh = tuple(int(T[a, x]) for x in wt)
                k = canon(ws_rev + wt_sh)
                if k is None:
                    continue
                if k not in key_to_idx:
                    key_to_idx[k] = len(key_to_idx) - 1
                entries.append((s_i, t_i, a, key_to_idx[k]))
    n_vars = len(key_to_idx) - 1
    x = cp.Variable(n_vars)
    cons = []
    applied_cuts = 0
    if k_eq is not None:
        cons.append(x[0] == k_eq / N)
        non0 = [i for i in range(1, N) if not A[0, i]]
        non0_sum = sum(x[key_to_idx[canon((0, a))]] for a in non0)
        cons.append(x[0] + non0_sum == (k_eq * k_eq) / N)
    if cuts:
        for w1, w2, c_val in cuts:
            if c_val <= 0:
                continue
            k1 = canon(w1)
            k2 = canon(w2)
            if k1 in key_to_idx and k2 in key_to_idx:
                cons.append(x[key_to_idx[k2]] <= (1.0 - c_val) * x[key_to_idx[k1]])
                applied_cuts += 1

    max_blk = 0
    for c_rep, _mult, _orb in chi_orbs:
        chi = chi_table[c_rep]
        is_chi0 = (c_rep == 0)
        acc = defaultdict(complex)
        for s_i, t_i, a, ki in entries:
            acc[(ki, s_i, t_i)] += chi[a]
        if is_chi0:
            dim = m + 1
            max_blk = max(max_blk, dim)
            M_expr = np.zeros((dim, dim), dtype=float)
            M_expr[0, 0] = 1.0
            sqN = math.sqrt(N)
            rows, cols, vs, vals = [], [], [], []
            for t_i, ki in enumerate(border_keys):
                if ki == -2:
                    continue
                if ki == -1:
                    M_expr[0, t_i + 1] += sqN
                    M_expr[t_i + 1, 0] += sqN
                else:
                    rows.extend([0, t_i + 1]); cols.extend([t_i + 1, 0]); vs.extend([ki, ki]); vals.extend([sqN, sqN])
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                if abs(rv) < 1e-13:
                    continue
                if ki == -1:
                    M_expr[s_i + 1, t_i + 1] += rv
                else:
                    rows.append(s_i + 1); cols.append(t_i + 1); vs.append(ki); vals.append(rv)
            A_sp = csc_matrix((vals, (np.array(rows) + np.array(cols) * dim, vs)), shape=(dim * dim, n_vars))
            cons.append(cp.reshape(A_sp @ x, (dim, dim), order="F") + M_expr >> 0)
        else:
            max_im = max((abs(v.imag) for v in acc.values()), default=0.0)
            pure_real = max_im < 1e-12
            dim = m if pure_real else 2 * m
            max_blk = max(max_blk, dim)
            M_expr = np.zeros((dim, dim), dtype=float)
            rows, cols, vs, vals = [], [], [], []
            for (ki, s_i, t_i), val in acc.items():
                rv, iv = float(val.real), float(val.imag)
                if abs(rv) >= 1e-13:
                    if ki == -1:
                        if pure_real:
                            M_expr[s_i, t_i] += rv
                        else:
                            M_expr[s_i, t_i] += rv; M_expr[m + s_i, m + t_i] += rv
                    else:
                        if pure_real:
                            rows.append(s_i); cols.append(t_i); vs.append(ki); vals.append(rv)
                        else:
                            rows.extend([s_i, m + s_i]); cols.extend([t_i, m + t_i]); vs.extend([ki, ki]); vals.extend([rv, rv])
                if (not pure_real) and abs(iv) >= 1e-13:
                    if ki == -1:
                        M_expr[s_i, m + t_i] -= iv; M_expr[m + s_i, t_i] += iv
                    else:
                        rows.extend([s_i, m + s_i]); cols.extend([m + t_i, t_i]); vs.extend([ki, ki]); vals.extend([-iv, iv])
            A_sp = csc_matrix((vals, (np.array(rows) + np.array(cols) * dim, vs)), shape=(dim * dim, n_vars))
            cons.append(cp.reshape(A_sp @ x, (dim, dim), order="F") + M_expr >> 0)

    prob = cp.Problem(cp.Minimize(0), cons) if k_eq is not None else cp.Problem(cp.Maximize(N * x[0]), cons)
    use_scs = (max_blk >= 45)
    t_s = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if use_scs:
            prob.solve(solver=cp.SCS, eps=1e-4, max_iters=max_iters)
        else:
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    val = float(prob.value) if (prob.value is not None and k_eq is None) else None
    feas = prob.status in ("optimal", "optimal_inaccurate")
    print(f"    [tracial] m={m} blk={max_blk} nv={n_vars} {'SCS' if use_scs else 'CL'}={val if val is not None else feas} ({prob.status}, {time.perf_counter()-t_s:.2f}s)", flush=True)
    return {"val": val, "feasible": bool(feas), "m": m, "max_blk": max_blk, "n_vars": n_vars, "applied_cuts": applied_cuts, "solver": "SCS" if use_scs else "CLARABEL", "status": str(prob.status)}


# ---------------------------------------------------------------------------
# Probe 1: T1-1 (pal4 duplicate-row, Dirac-mass CS gap, T1-1a, loop+pal3)
# ---------------------------------------------------------------------------
def probe_t1_1() -> dict:
    t0 = time.perf_counter()
    G = m12.make_abelian_graph("Cbar_7^2", (7, 7), cbar7sq_edge, m12.stab_d4)
    A = G["A"]
    non0 = [i for i in range(1, 49) if not A[0, i]]
    canon_c = m12.make_canon_comm(G)
    canon_t = m12.make_canon_tracial(G)

    dup_comm = sum(1 for a in non0 if canon_c((0, a, 0, a)) == canon_c((0, a)))
    dup_trac = sum(1 for a in non0 if canon_t((0, a, 0, a)) == canon_t((0, a)))

    # Missing CS condition in T1 §1.2 Dirac-mass claim:
    # tau(P) = 0.1, m1 = 0.05, m2 = 0.01 satisfies 0 <= m2 <= m1, yet m1/r_a = 0.25 > 0.1 = tau(P)
    cs_counterex_tauP = 0.1
    cs_counterex_m1 = 0.05
    cs_counterex_m2 = 0.01
    cs_r_a = cs_counterex_m2 / cs_counterex_m1
    cs_required_mass = cs_counterex_m1 / cs_r_a
    # Check T1's 4-orbit table against tau(X0) = 0.08198
    t1_table = [
        ("(0,1)", 4, 0.01010, 0.00204),
        ("(1,1)", 4, 0.00407, 0.00050),
        ("(1,2)", 8, 0.01328, 0.00479),
        ("(1,3)", 8, 0.01057, 0.00258),
    ]
    tau_x0 = 0.08198
    t1_table_cs = []
    for name, sz, m1, m2 in t1_table:
        ra = m2 / m1
        req = m1 / ra
        t1_table_cs.append({"orbit": name, "r_a": ra, "m1_over_tau": m1 / tau_x0, "mass_ok": req <= tau_x0})
    w_mean_ra = sum(sz * m2 for _, sz, _, m2 in t1_table) / sum(sz * m1 for _, sz, m1, _ in t1_table)

    # Check G_24 mean r_a directly
    V24, A24 = m12.build_g24()
    G24 = V24 @ V24.T
    ip2 = G24[0] ** 2
    non_edge_24 = [j for j in range(1, 24) if not A24[0, j]]
    g24_mean_ra = float(sum(ip2[j] ** 2 for j in non_edge_24) / sum(ip2[j] for j in non_edge_24))

    # T1-1a non-transitive check on P_6 (path on 6 vertices):
    # alpha(P_6)=3, alpha(Pbar_6)=2 (clique cover {0,1},{2,3},{4,5} has uniform tau(P_v)=1/3)
    # T1-1a also check calibration quartet numbers:
    t1_1a_checks = {
        "C_5": {"prod": 2 * 2, "V": 5, "ok": 4 <= 5},
        "C_5^2": {"prod": 5 * 5, "V": 25, "ok": 25 <= 25},
        "C_7": {"prod": 3 * 2, "V": 7, "ok": 6 <= 7},
        "G_27": {"prod": 7 * 3, "V": 27, "ok": 21 <= 27},
        "P_6": {"prod": 3 * 2, "V": 6, "ok": 6 <= 6},
    }

    # Check T1-1a loop + pal3 falsifier on Cbar_7^2 (T2, T2_pal, T2_loop_orb0, T2_pal_loop_orb0)
    orbs = m12.non_edge_orbits(G)
    o_3is, o_loop = m12.length3_word_orbits(G)
    # Build compact bases
    B_T2 = [(0,)] + [(0, a) for a in non0]
    B_T2_pal = B_T2 + [(0, a, 0) for a in non0]
    B_T2_loop0 = B_T2 + list(o_loop[0])
    B_T2_pal_loop0 = B_T2_pal + list(o_loop[0])
    B_T2_pal_loop01 = B_T2_pal + list(o_loop[0]) + list(o_loop[1])

    def run_t(name, basis, comm=False):
        r = solve_tracial_fast(G, basis, comm=comm, max_iters=1500)
        return {"val": round(r["val"], 6) if r["val"] is not None else None, "m": r["m"], "n_vars": r["n_vars"], "solver": r["solver"], "status": r["status"]}

    # Verify duplicate-row splitting explicitly on Cbar_7^2 commutative T2 vs T2_pal4
    B_T2_pal4 = B_T2 + [(0, a, 0, a) for a in non0]
    comm_T2 = run_t("T2_comm", B_T2, comm=True)
    r_pal4_c = solve_tracial_fast(G, B_T2_pal4, comm=True, max_iters=600)
    comm_T2_pal4 = {"val": round(r_pal4_c["val"], 6) if r_pal4_c["val"] is not None else None, "m": r_pal4_c["m"], "n_vars": r_pal4_c["n_vars"], "solver": r_pal4_c["solver"], "status": r_pal4_c["status"]}

    res_T2 = run_t("T2", B_T2)
    res_T2_pal = run_t("T2_pal", B_T2_pal)
    res_T2_loop0 = run_t("T2_loop0", B_T2_loop0)
    res_T2_pal_loop0 = {"skipped": "max_blk=114 (>45s local budget); compare T2_loop0 & T2_pal vs Move16 T2_3IS_8_loop_8=4.03295"}
    res_T2_pal_loop01 = {"skipped": "max_blk>120 for local <45s budget"}

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "n_non_neighbors_cbar7sq": len(non0),
        "pal4_dup_comm": dup_comm,
        "pal4_dup_tracial": dup_trac,
        "comm_T2_vs_pal4_nvars": [comm_T2["n_vars"], comm_T2_pal4["n_vars"]],
        "comm_T2_vs_pal4_val": [comm_T2["val"], comm_T2_pal4["val"]],
        "dirac_cs_counterexample": {
            "tau_P": cs_counterex_tauP,
            "m1": cs_counterex_m1,
            "m2": cs_counterex_m2,
            "r_a": cs_r_a,
            "required_mass_m1_over_ra": cs_required_mass,
            "impossible": cs_required_mass > cs_counterex_tauP,
        },
        "t1_table_weighted_mean_ra": round(w_mean_ra, 6),
        "t1_table_cs_ok": all(x["mass_ok"] for x in t1_table_cs),
        "t1_table_cs": t1_table_cs,
        "g24_mean_ra": round(g24_mean_ra, 6),
        "t1_1a_checks": t1_1a_checks,
        "loop_sizes_top2": [len(o_loop[0]), len(o_loop[1])],
        "cbar7sq_loop_pal3_ladder": {
            "T2": res_T2,
            "T2_pal": res_T2_pal,
            "T2_loop0": res_T2_loop0,
            "T2_pal_loop0": res_T2_pal_loop0,
            "T2_pal_loop01": res_T2_pal_loop01,
        },
    }


# ---------------------------------------------------------------------------
# Probe 2: T1-2 (2-block (Z_a, Y_1) SDP + P_2 u1-face restriction!)
# ---------------------------------------------------------------------------
def build_sync_npa2_data(q: int, d: int) -> dict:
    """Build exact B_d-symmetrized 2-block synchronous NPA-2 matrices from scratch for C_q^d."""
    verts = list(product(range(q), repeat=d))
    N = len(verts)

    def is_closed_adj(u):
        return all(c in (0, 1, q - 1) for c in u)

    def is_adj(u, v):
        return u != v and is_closed_adj(tuple((v[c] - u[c]) % q for c in range(d)))

    def canon_pt(u):
        return tuple(sorted(min(c, q - c) for c in u))

    # Build B_d stabilizer group of 0 (signed permutations of d coords)
    from itertools import permutations
    bd_ops = []
    for perm in permutations(range(d)):
        for signs in product((1, -1), repeat=d):
            bd_ops.append((perm, signs))

    def apply_bd(op, u):
        perm, signs = op
        return tuple((signs[c] * u[perm[c]]) % q for c in range(d))

    W = [v for v in verts if not is_closed_adj(v)]
    m = len(W)
    W_idx = {v: i for i, v in enumerate(W)}

    # 1-color / 2-point p orbits on W
    orb_map: dict[tuple[int, ...], int] = {}
    orb_of_v: dict[tuple[int, ...], int] = {}
    orb_rep: list[tuple[int, ...]] = []
    for v in W:
        key = canon_pt(v)
        if key not in orb_map:
            orb_map[key] = len(orb_map)
            orb_rep.append(v)
        orb_of_v[v] = orb_map[key]
    n_p = len(orb_map)
    p_counts = np.zeros(n_p, dtype=float)
    for v in W:
        p_counts[orb_of_v[v]] += 1.0

    # A_P[o, x, y] = 1 iff y - x in orb o
    A_P = np.zeros((n_p, N, N), dtype=float)
    for x_i, x in enumerate(verts):
        for y_i, y in enumerate(verts):
            diff = tuple((y[c] - x[c]) % q for c in range(d))
            if diff in orb_of_v:
                A_P[orb_of_v[diff], x_i, y_i] = 1.0

    # M_D[o, u_i, u_i] = 1 iff u in orb o
    M_D = np.zeros((n_p, m, m), dtype=float)
    for u_i, u in enumerate(W):
        M_D[orb_of_v[u], u_i, u_i] = 1.0

    # M_T: symmetric non-edge orbits of (u, v) in W x W (u != v, u not~ v) under B_d + swap
    # Note: in synchronous tracial PVM, tau(E_{1,0} Q_u Q_v E_{1,0}) = tau(E_{1,0} Q_v Q_u E_{1,0})
    # by cyclic invariance? Wait: tracial gives tau(E_{1,0} Q_u Q_v E_{1,0}) = tau(Q_v E_{1,0} Q_u),
    # and we ALSO have translation-reordering (0, u, v) ~ (0, v, u) if swapping u,v;
    # specifically in exp206 M_T is symmetric! Use canonical pair under B_d + (u,v) <-> (v,u)
    t_map: dict[tuple[tuple[int, ...], tuple[int, ...]], int] = {}
    uv_to_t = np.full((m, m), -1, dtype=int)
    for u_i, u in enumerate(W):
        for v_i, v in enumerate(W):
            if u_i == v_i or is_adj(u, v):
                continue
            best = None
            for op in bd_ops:
                au = apply_bd(op, u)
                av = apply_bd(op, v)
                c1 = (au, av) if au <= av else (av, au)
                if best is None or c1 < best:
                    best = c1
            # Also S_3 permutation invariance of 3-IS (0, u, v): shift so u or v is at 0!
            for (p0, p1, p2) in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                triple = ((0,) * d, u, v)
                a, b, c = triple[p0], triple[p1], triple[p2]
                du = tuple((b[k] - a[k]) % q for k in range(d))
                dv = tuple((c[k] - a[k]) % q for k in range(d))
                for op in bd_ops:
                    au = apply_bd(op, du)
                    av = apply_bd(op, dv)
                    c1 = (au, av)
                    if c1 < best:
                        best = c1
            if best not in t_map:
                t_map[best] = len(t_map)
            uv_to_t[u_i, v_i] = t_map[best]
    n_t = len(t_map)
    M_T = np.zeros((n_t, m, m), dtype=float)
    for u_i in range(m):
        for v_i in range(m):
            j = uv_to_t[u_i, v_i]
            if j >= 0:
                M_T[j, u_i, v_i] = 1.0

    # Row-sum coupling: for each u-orbit o, sum_{v in W, v!=u, v not~ u} T(u,v) = p(u)
    R_T_u = np.zeros((n_p, n_t), dtype=float)
    for o in range(n_p):
        u_i = W_idx[orb_rep[o]]
        for v_i in range(m):
            j = uv_to_t[u_i, v_i]
            if j >= 0:
                R_T_u[o, j] += 1.0
    R_D_u = np.eye(n_p, dtype=float)

    return {
        "N": N, "m": m, "n_p": n_p, "n_t": n_t,
        "verts": verts, "W": W, "orb_of_v": orb_of_v,
        "A_P": A_P, "M_D": M_D, "M_T": M_T,
        "p_counts": p_counts, "R_T_u": R_T_u, "R_D_u": R_D_u,
    }


def solve_2block_tracial_pvm(q: int, d: int, k_val: float, u1_face_mode: str | None = None, dat: dict | None = None) -> dict:
    r"""Reduced 2-block (Z_a, Y_1) dual refutation SDP on C_q^d at size k_val.
    u1_face_mode:
      - None: unrestricted exp206 2-block SDP
      - "zero": T1-2 literal P_d (hat_p|_{B0\{0}} = 0 on W) -> EMPTY!
      - "boundary": repaired autocorrelation u1-face (hat_p|_{B0\{0}} = -1/(k-1) on W)
    """
    if dat is None:
        dat = build_sync_npa2_data(q, d)
    N = dat["N"]
    m = dat["m"]
    n_p = dat["n_p"]
    n_t = dat["n_t"]
    verts = dat["verts"]
    orb_of_v = dat["orb_of_v"]
    A_P = dat["A_P"]
    M_D = dat["M_D"]
    M_T = dat["M_T"]
    p_counts = dat["p_counts"]
    R_T_u = dat["R_T_u"]
    R_D_u = dat["R_D_u"]

    def canon(u):
        return tuple(sorted(min(c, q - c) for c in u))

    # For u1-face restriction: p satisfies hat_p(omega) = 0 for all omega in B_0 \ {0}.
    # In the dual, that adds free real multipliers mu_omega on Re(hat_p(omega)).
    # B_0(7, d) = Core_d = {0,1,2,5,6}^d \ {0}.
    u1_face_only = u1_face_mode is not None
    b0_coords = {0, 1, 2, 5, 6} if q == 7 else ({0, 1, 4} if q == 5 else set())
    B0_orbs = []
    b0_orb_sizes = []
    if u1_face_only:
        seen = set()
        for w in verts:
            if w == (0,) * d:
                continue
            if all(c in b0_coords for c in w):
                kw = canon(w)
                if kw not in seen:
                    seen.add(kw)
                    B0_orbs.append(kw)
        # Build orbit-symmetrized cosine vector c_mu[u] = sum_{w in orb} cos(2pi <w, u> / q) for each p-orbit u
        mu_mat = np.zeros((n_p, len(B0_orbs)), dtype=float)
        for oi, kw in enumerate(B0_orbs):
            w_list = [w for w in verts if canon(w) == kw]
            b0_orb_sizes.append(len(w_list))
            for v in verts:
                if v in orb_of_v:
                    uo = orb_of_v[v]
                    val = sum(math.cos(2.0 * math.pi * sum(w[c] * v[c] for c in range(d)) / q) for w in w_list)
                    mu_mat[uo, oi] += val

    Z_a = cp.Variable((N, N), symmetric=True)
    Y1 = cp.Variable((m, m), symmetric=True)
    lam_sum = cp.Variable()
    lam_row = cp.Variable(n_p)
    eps = cp.Variable()
    mu_b0 = cp.Variable(len(B0_orbs)) if u1_face_only else None

    A_P_flat = A_P.reshape(n_p, N * N)
    M_D_flat = M_D.reshape(n_p, m * m)
    M_T_flat = M_T.reshape(n_t, m * m)

    const_expr = (1.0 / N) * (cp.trace(Z_a) + lam_sum)
    if u1_face_mode == "boundary":
        # Primal constraint: sum_{w in orb} hat_p(w) = -|orb|/(k-1) -> dual constant shift +mu_b0^T (|orb|/(k-1))
        const_expr = const_expr + (np.array(b0_orb_sizes, dtype=float) / (k_val - 1.0)) @ mu_b0
    coeff_t = M_T_flat @ cp.vec((k_val - 2.0) * Y1, order="C") - R_T_u.T @ lam_row
    coeff_p = (
        A_P_flat @ cp.vec((k_val - 1.0) * Z_a, order="C")
        + M_D_flat @ cp.vec(Y1, order="C")
        - lam_sum * p_counts
        + R_D_u.T @ lam_row
    )
    if u1_face_only:
        coeff_p = coeff_p + mu_mat @ mu_b0

    cons = [
        const_expr == -1.0,
        coeff_t == 0.0,
        coeff_p <= -eps,
        Z_a >> 0,
        Y1 >> 0,
        cp.trace(Z_a) + cp.trace(Y1) <= 1e5,
    ]
    prob = cp.Problem(cp.Maximize(eps), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    ev_y = np.linalg.eigvalsh(0.5 * (Y1.value + Y1.value.T)) if Y1.value is not None else np.array([0.0])
    ev_z = np.linalg.eigvalsh(0.5 * (Z_a.value + Z_a.value.T)) if Z_a.value is not None else np.array([0.0])
    refutes = (prob.status in ("optimal", "optimal_inaccurate")) and (eps.value is not None and float(eps.value) > 1e-6)
    return {
        "q": q, "d": d, "k": k_val, "u1_face_mode": u1_face_mode,
        "status": prob.status,
        "eps": float(eps.value) if eps.value is not None else None,
        "refutes": bool(refutes),
        "n_b0_orbs": len(B0_orbs),
        "Y1_rank_1e4": int(np.sum(ev_y > 1e-4 * max(1.0, ev_y.max()))),
        "Za_rank_1e4": int(np.sum(ev_z > 1e-4 * max(1.0, ev_z.max()))),
        "lam_sum": float(lam_sum.value) if lam_sum.value is not None else None,
    }


def solve_2block_g24(k_val: float = 6.0) -> dict:
    """Explicitly check 2-block (Z_a, Y_1) feasibility on G_24 (alpha=5 < alpha_q=6) at k=6!
    Even stronger: G_24 HAS an explicit synchronous quantum 6-coloring/IS in R^4:
    E_{a,v} = (1/4) v v^T for 6? No, 24 rays = 6 orthogonal bases in R^4!
    Assign E_{a,v} = v v^T if v in basis B_a (trace 1/4), else 0!
    Wait: check sum_{v} E_{a,v} = I_4 and sum_{a=1}^6 E_{a,v} = v v^T!
    """
    V, A = m12.build_g24()
    # Partition 24 rays into 6 orthonormal bases of R^4 (cliques of size 4 in G_24)
    # Wait: G_24 orthogonality graph has 6 disjoint 4-cliques!
    # Check greedily via exact backtracking:
    n = 24
    # In G_24: 4 axes (1 basis), 8 main diags (2 bases of 4 mutually orth), 12 face diags (3 bases!)
    # Let's just verify X_v = v v^T is a valid tracial representation of A_G24 with sum X_v = 6 I_4!
    Xs = [np.outer(V[i], V[i]) for i in range(n)]
    max_edge_err = max(float(np.linalg.norm(Xs[i] @ Xs[j])) for i in range(n) for j in range(n) if A[i, j])
    sum_X = sum(Xs)
    sum_err = float(np.linalg.norm(sum_X - 6.0 * np.eye(4)))
    # Now build explicit synchronous PVM {E_{a,v}}? Wait: each ray v has tau(X_v) = 1/4, so sum_v X_v = 6 I_4!
    # Check that there exist 6 orthonormal bases partitioning the 24 rays:
    adj = A
    # Find all 4-cliques
    cliques = []
    for a in range(n):
        for b in range(a + 1, n):
            if not adj[a, b]:
                continue
            for c in range(b + 1, n):
                if not (adj[a, c] and adj[b, c]):
                    continue
                for d in range(c + 1, n):
                    if adj[a, d] and adj[b, d] and adj[c, d]:
                        cliques.append((a, b, c, d))
    # Partition 24 vertices into 6 disjoint 4-cliques (exact cover)
    used = [False] * n
    sol = []
    def backtrack(idx):
        if len(sol) == 6:
            return True
        # pick first unused vertex
        v = used.index(False)
        for cl in cliques:
            if v in cl and not any(used[x] for x in cl):
                for x in cl:
                    used[x] = True
                sol.append(cl)
                if backtrack(idx + 1):
                    return True
                sol.pop()
                for x in cl:
                    used[x] = False
        return False
    found_partition = backtrack(0)
    # Build synchronous 6-color PVM: E_{a,v} = v v^T if v in sol[a] else 0 (so sum_v E_{a,v} = I_4, sum_a E_{a,v} = v v^T)
    pvm_ok = False
    if found_partition:
        pvm_ok = True
        for a, cl in enumerate(sol):
            S = sum(Xs[v] for v in cl)
            if np.linalg.norm(S - np.eye(4)) > 1e-12:
                pvm_ok = False
        # Verify E_{a,u} E_{b,v} = 0 whenever a!=b and u~v? No, alpha_q requires:
        # for a!=b, u==v or u~v => E_{a,u} E_{b,v} = 0!
        # Wait: in G_24, 6 orthogonal bases have u != v and if u ~ v then <u,v>=0 so v v^T u u^T = 0!
        # And if a != b, then sol[a] and sol[b] are disjoint so u == v never has both E_{a,u} and E_{b,u} nonzero!
        max_orth_err = 0.0
        for a in range(6):
            for b in range(6):
                if a == b:
                    continue
                for u in sol[a]:
                    for v in sol[b]:
                        if u == v or adj[u, v]:
                            max_orth_err = max(max_orth_err, float(np.linalg.norm(Xs[u] @ Xs[v])))
        pvm_ok = pvm_ok and (max_orth_err < 1e-12)
    return {
        "n_4cliques": len(cliques),
        "found_6_basis_partition": found_partition,
        "explicit_sync_pvm_k6_exact": pvm_ok,
        "sum_X_minus_6I_err": sum_err,
        "max_edge_err": max_edge_err,
    }


def probe_t1_2() -> dict:
    t0 = time.perf_counter()
    c5_k3 = solve_2block_tracial_pvm(5, 1, 3.0, None)
    c5sq_k5 = solve_2block_tracial_pvm(5, 2, 5.0, None)
    c5sq_k6 = solve_2block_tracial_pvm(5, 2, 6.0, None)
    c7_k4 = solve_2block_tracial_pvm(7, 1, 4.0, None)
    c7sq_dat = build_sync_npa2_data(7, 2)
    c7sq_k11 = solve_2block_tracial_pvm(7, 2, 11.0, None, dat=c7sq_dat)
    c7sq_k11_u1_zero = solve_2block_tracial_pvm(7, 2, 11.0, "zero", dat=c7sq_dat)
    c7sq_k11_u1_bnd = solve_2block_tracial_pvm(7, 2, 11.0, "boundary", dat=c7sq_dat)
    c7sq_k10 = solve_2block_tracial_pvm(7, 2, 10.0, None, dat=c7sq_dat)
    c7sq_k10_u1_zero = solve_2block_tracial_pvm(7, 2, 10.0, "zero", dat=c7sq_dat)
    g24_check = solve_2block_g24(6.0)
    # Check emptiness of T1-2 literal P_d = {p>=0, supp(p)<=W, sum p=1, hat_p|_{B0\{0}}=0}
    pd_empty = {}
    for d_chk in (1, 2):
        Fc = build_fourier_nd(7, d_chk)
        ptsc = list(product(range(7), repeat=d_chk))
        Wc = [i for i, v in enumerate(ptsc) if not all(c in (0, 1, 6) for c in v)]
        b0c = [i for i, v in enumerate(ptsc) if v != (0,) * d_chk and all(c in (0, 1, 2, 5, 6) for c in v)]
        A_eqc = np.vstack([np.ones((1, len(Wc))), np.real(Fc[np.ix_(b0c, Wc)]), np.imag(Fc[np.ix_(b0c, Wc)])])
        b0_rhs = np.zeros(A_eqc.shape[0]); b0_rhs[0] = 1.0
        r0 = linprog(np.zeros(len(Wc)), A_eq=A_eqc, b_eq=b0_rhs, bounds=(0, None), method="highs")
        k_vt = VT7 ** d_chk
        bv_rhs = np.zeros(A_eqc.shape[0]); bv_rhs[0] = 1.0
        bv_rhs[1 : 1 + len(b0c)] = -1.0 / (k_vt - 1.0)
        rv = linprog(np.zeros(len(Wc)), A_eq=A_eqc, b_eq=bv_rhs, bounds=(0, None), method="highs")
        pd_empty[f"C7^{d_chk}"] = {"literal_hat_p_0_feasible": bool(r0.success), "repaired_hat_p_neg_inv_km1_feasible": bool(rv.success)}
    # Check C_7^2 2-block continuous threshold (3-step bisection on [10.0, 11.0])
    lo, hi = 10.0, 11.0
    if c7sq_k11["refutes"]:
        for _ in range(3):
            mid = 0.5 * (lo + hi)
            if solve_2block_tracial_pvm(7, 2, mid, None, dat=c7sq_dat)["refutes"]:
                hi = mid
            else:
                lo = mid
    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "C5_k3": c5_k3,
        "C5sq_k5": c5sq_k5,
        "C5sq_k6": c5sq_k6,
        "C7_k4": c7_k4,
        "C7sq_dims": {"N": c7sq_dat["N"], "m": c7sq_dat["m"], "n_p": c7sq_dat["n_p"], "n_t": c7sq_dat["n_t"]},
        "C7sq_k10": c7sq_k10,
        "C7sq_k10_u1_zero": c7sq_k10_u1_zero,
        "C7sq_k11": c7sq_k11,
        "C7sq_k11_u1_zero": c7sq_k11_u1_zero,
        "C7sq_k11_u1_boundary": c7sq_k11_u1_bnd,
        "C7sq_2block_threshold": [round(lo, 6), round(hi, 6)],
        "literal_Pd_emptiness_check": pd_empty,
        "G24_k6_sync_pvm": g24_check,
    }


# ---------------------------------------------------------------------------
# Probe 3: T2-1 (circle invariant, L_k binomial moments, chain rule, L2-1 SDP)
# ---------------------------------------------------------------------------
def build_u1_basis(n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (F, W_n_adj_mat, B0_indices) on Z_7^n (n<=3 -> N<=343)."""
    N = 7 ** n
    F = build_fourier_nd(7, n)
    pts = np.array(list(product(range(7), repeat=n)), dtype=int)
    # Adjacency kernel W_n_adj(y-x)
    diff = (pts[None, :, :] - pts[:, None, :]) % 7
    W_adj_mat = np.prod(W7_ADJ[diff], axis=2)
    # Fourier stopband B0 = {0,1,2,5,6}^n \ {0}
    b0_mask = np.all(np.isin(pts, [0, 1, 2, 5, 6]), axis=1)
    b0_mask[0] = False
    return F, W_adj_mat, np.where(b0_mask)[0]


def verify_t2_1_on_p(p: np.ndarray, n: int) -> dict:
    N = 7 ** n
    pts = np.array(list(product(range(7), repeat=n)), dtype=int)
    F = build_fourier_nd(7, n)
    # Verify p in P_n
    diff = (pts[None, :, :] - pts[:, None, :]) % 7
    W_adj_mat = np.prod(W7_ADJ[diff], axis=2)
    q_mat = (VT7 ** n) * np.outer(p, p) * W_adj_mat
    marg_err = float(np.max(np.abs(q_mat.sum(axis=1) - p)))
    # D in {-1, 0, +1} (zero out non-edges where q_mat == 0)
    d_signed = np.where(diff == 6, -1, np.where(diff == 1, 1, 0))
    # Circle invariant for each coord i
    t_star = 2.0 * BETA0 / BAR_VT7
    cot_pi7 = 1.0 / math.tan(math.pi / 7.0)
    max_R2_spread = 0.0
    max_R2 = 0.0
    L1_sum = 0.0
    for i in range(n):
        d_i = d_signed[:, :, i]
        Lam = (q_mat * np.abs(d_i)).sum(axis=1) / np.maximum(p, 1e-300)
        B = (q_mat * d_i).sum(axis=1) / np.maximum(p, 1e-300)
        L1_sum += float((p * Lam).sum())
        R2 = (Lam - t_star) ** 2 + (cot_pi7 ** 2) * (B ** 2)
        max_R2 = max(max_R2, float(np.max(R2)))
        # Group by x_{-i}
        groups: dict[tuple[int, ...], list[float]] = {}
        for idx_x in range(N):
            key = tuple(int(pts[idx_x, j]) for j in range(n) if j != i)
            groups.setdefault(key, []).append(float(R2[idx_x]))
        for vals in groups.values():
            max_R2_spread = max(max_R2_spread, max(vals) - min(vals))

    # L_k binomial moments vs Fourier formula
    d_abs_sum = np.sum(np.abs(d_signed), axis=2)
    hat_p = F @ p  # hat_p(xi) = sum_x p(x) e^{-2pi i <xi,x>/7}
    abs2 = np.abs(hat_p) ** 2
    # Poly coeff in z of prod_j (W7(xi_j) + z * 2 beta0 cos(2pi xi_j / 7))
    w_vec = W7[pts]  # (N, n)
    c_vec = 2.0 * BETA0 * np.cos(2.0 * math.pi * pts / 7.0)
    # Build poly coeffs via DP over coords
    poly = np.zeros((N, n + 1), dtype=float)
    poly[:, 0] = 1.0
    for j in range(n):
        new_poly = np.zeros_like(poly)
        new_poly[:, : j + 1] += poly[:, : j + 1] * w_vec[:, j : j + 1]
        new_poly[:, 1 : j + 2] += poly[:, : j + 1] * c_vec[:, j : j + 1]
        poly = new_poly
    L_spatial = []
    L_fourier_corrected = []
    L_fourier_literal_T21 = []
    max_Lk_err_corrected = 0.0
    max_Lk_err_literal = 0.0
    for k in range(n + 1):
        mask_comb = np.array([math.comb(int(m), k) for m in range(n + 1)], dtype=float)
        lk_s = float(np.sum(q_mat * mask_comb[d_abs_sum]))
        lk_fc = float(np.sum(abs2 * poly[:, k]) / (BAR_VT7 ** k))
        lk_fl = float((7 ** n) * lk_fc)
        L_spatial.append(lk_s)
        L_fourier_corrected.append(lk_fc)
        L_fourier_literal_T21.append(lk_fl)
        max_Lk_err_corrected = max(max_Lk_err_corrected, abs(lk_s - lk_fc))
        max_Lk_err_literal = max(max_Lk_err_literal, abs(lk_s - lk_fl))

    # Check chain-rule identity H(p) - n ln(vt7)
    def h2(t: float) -> float:
        if t <= 0.0 or t >= 1.0:
            return 0.0
        return -t * math.log(t) - (1.0 - t) * math.log(1.0 - t)
    def psi(t: float) -> float:
        return h2(t) + t * math.log(2.0 * BETA0)
    Hp = float(-np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0)))
    lhs_H = Hp - n * math.log(VT7)
    rhs_H = 0.0
    # sequential conditional q_i(d_i | X, Y_{<i})
    for i in range(n):
        # Group pairs (x, y) by (x, y_{<i})
        # Use flattened keys
        for x_i in range(N):
            if p[x_i] <= 1e-300:
                continue
            grp: dict[tuple[int, ...], list[float]] = {}
            for y_i in range(N):
                qv = float(q_mat[x_i, y_i])
                if qv <= 1e-300:
                    continue
                pref = tuple(int(pts[y_i, j]) for j in range(i))
                arr = grp.setdefault(pref, [0.0, 0.0, 0.0])  # d = -1, 0, +1
                arr[int(d_signed[x_i, y_i, i]) + 1] += qv
            for arr in grp.values():
                tot = arr[0] + arr[1] + arr[2]
                if tot <= 1e-300:
                    continue
                lam = (arr[0] + arr[2]) / tot
                b = (arr[2] - arr[0]) / tot
                kl = 0.0
                if lam > 1e-15:
                    pr = 0.5 * (1.0 + b / lam)
                    kl = math.log(2.0) - h2(max(0.0, min(1.0, pr)))
                rhs_H += tot * (psi(lam) - lam * kl)

    # Check E_1 / (2 beta0 n)
    E1 = 2.0 * BETA0 * n - BAR_VT7 * L_spatial[1]
    return {
        "marg_err": marg_err,
        "max_R2_spread": max_R2_spread,
        "max_R2_over_tstar2": max_R2 / (t_star ** 2),
        "max_Lk_err_corrected": max_Lk_err_corrected,
        "max_Lk_err_literal_T21_spurious_7n": max_Lk_err_literal,
        "L_spatial": L_spatial,
        "Lambda_n": L_spatial[1] / n,
        "E1_ratio": E1 / (2.0 * BETA0 * n),
        "chain_rule_err": abs(lhs_H - rhs_H),
        "lhs_H": lhs_H,
        "rhs_H": rhs_H,
    }


def probe_t2_1() -> dict:
    t0 = time.perf_counter()
    # TRUE p_1 in P_1: uniform 1/7 and asymmetric (1 + c cos(6pi x/7 + phi))/7
    p1 = np.ones(7, dtype=float) / 7.0
    chk_n1 = verify_t2_1_on_p(p1, 1)
    xs = np.arange(7)
    p1_asym = (1.0 + 0.99 * BETA0 * np.cos(6.0 * math.pi * xs / 7.0 + 0.4)) / 7.0
    p1_asym /= p1_asym.sum()
    chk_n1_asym = verify_t2_1_on_p(p1_asym, 1)
    p2_prod = np.kron(p1_asym, p1_asym)
    chk_n2_prod = verify_t2_1_on_p(p2_prod, 2)

    # C_5 n=2 control (I_5 = {(0,0),(1,2),(2,4),(3,1),(4,3)})
    p_c5 = np.zeros(25, dtype=float)
    for k in range(5):
        p_c5[k * 5 + (2 * k) % 5] = 0.2
    pts5 = np.array(list(product(range(5), repeat=2)), dtype=int)
    diff5 = (pts5[None, :, :] - pts5[:, None, :]) % 5
    b5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    w5_adj = np.array([1.0, b5, 0.0, 0.0, b5])
    q5 = 5.0 * np.outer(p_c5, p_c5) * np.prod(w5_adj[diff5], axis=2)
    c5_q_diag_err = float(np.max(np.abs(q5 - np.diag(p_c5))))

    # WEAKEST LEMMA L2-1: maximize E_1(p)/(2 beta0 n) over P_2 (exact corrected 49x49 SDP relaxation!)
    # Corrected formula (NO spurious 7^n factor!): E_1(p) = sum_{w_3(xi)=1} |hat_p(xi)|^2 prod W_7(xi_j)
    F2, W2_mat, b0_idx2 = build_u1_basis(2)
    pts2 = np.array(list(product(range(7), repeat=2)), dtype=int)
    w3_2 = np.sum(np.isin(pts2, [3, 4]), axis=1)
    omega_idx = np.where(w3_2 == 1)[0]
    w_E1 = np.zeros(49, dtype=float)
    for idx_xi in omega_idx:
        xi = pts2[idx_xi]
        prod_w = 1.0
        for j in range(2):
            if xi[j] not in (3, 4):
                prod_w *= W7[xi[j]]
        w_E1[idx_xi] = prod_w
    Q_E1 = np.real(F2.conj().T @ (w_E1[:, None] * F2))
    Q_E1 = 0.5 * (Q_E1 + Q_E1.T)
    w_L2 = np.zeros(49, dtype=float)
    for idx_xi in range(49):
        xi = pts2[idx_xi]
        c0 = 2.0 * BETA0 * math.cos(2.0 * math.pi * xi[0] / 7.0)
        c1 = 2.0 * BETA0 * math.cos(2.0 * math.pi * xi[1] / 7.0)
        w_L2[idx_xi] = (c0 * c1) / (BAR_VT7 ** 2)
    Q_L2 = np.real(F2.conj().T @ (w_L2[:, None] * F2))
    Q_L2 = 0.5 * (Q_L2 + Q_L2.T)

    # First check direct non-convex max of E_1/(4 beta0) over P_2 via LP-seeded SLSQP (feasible p in P_2!)
    # Find extreme vertices of P_2 maximizing random linear objectives
    rng = np.random.default_rng(42)
    A_eq_2 = np.vstack([np.ones((1, 49)), np.real(F2[b0_idx2]), np.imag(F2[b0_idx2])])
    b_eq_2 = np.zeros(A_eq_2.shape[0])
    b_eq_2[0] = 1.0
    # Reduce to unique rows? linprog handles redundant fine, just keep real/imag
    best_feas_E1 = 0.0
    best_feas_p = None
    best_lam2 = 1.0
    # Also optimize with SLSQP from 6 LP vertices!
    def obj_neg_e1(p):
        return -float(p @ Q_E1 @ p)
    def grad_neg_e1(p):
        return -2.0 * (Q_E1 @ p)
    cons_slsqp = {"type": "eq", "fun": lambda p: A_eq_2 @ p - b_eq_2, "jac": lambda p: A_eq_2}
    # Add an explicit C_7^2-like feasible point: uniform on I_10? Not in P_2. Maximize random dir in P_2.
    # Remove redundant rows via QR/SVD for SLSQP stability
    U_eq, S_eq, Vt_eq = np.linalg.svd(A_eq_2, full_matrices=False)
    r_eq = int(np.sum(S_eq > 1e-10))
    A_red = Vt_eq[:r_eq]
    b_red = (U_eq[:, :r_eq].T @ b_eq_2) / S_eq[:r_eq]
    cons_red = {"type": "eq", "fun": lambda p: A_red @ p - b_red, "jac": lambda p: A_red}
    for trial in range(10):
        c_rand = rng.standard_normal(49)
        lp = linprog(c_rand, A_eq=A_eq_2, b_eq=b_eq_2, bounds=(0, None), method="highs")
        if lp.success:
            res = minimize(
                obj_neg_e1, lp.x, jac=grad_neg_e1, method="SLSQP",
                bounds=[(0.0, 1.0)] * 49, constraints=cons_red,
                options={"maxiter": 200, "ftol": 1e-11},
            )
            p_cand = np.maximum(res.x, 0.0)
            p_cand /= p_cand.sum()
            if np.max(np.abs(A_eq_2 @ p_cand - b_eq_2)) < 1e-6:
                val = float(p_cand @ Q_E1 @ p_cand) / (4.0 * BETA0)
                if val > best_feas_E1:
                    best_feas_E1 = val
                    best_feas_p = p_cand
                    best_lam2 = (4.0 * BETA0 - float(p_cand @ Q_E1 @ p_cand)) / (2.0 * BAR_VT7)

    # Now solve the EXACT CONVEX SDP RELAXATION for L2-1:
    # M = [1, p^T; p, P] >= 0, P >= 0 (entrywise, RLT!), P @ 1 = p, sum(p) = 1,
    # A_eq_2 @ p = 0 (non-DC), A_eq_2 @ P = 0 (non-DC), Tr(Q_L2 @ P) >= 0, Tr(Q_E1 @ P) <= 4 beta0
    # Wait: even simpler with B_0 constraint on P!
    P = cp.Variable((49, 49), symmetric=True)
    p = cp.Variable(49)
    M = cp.bmat([[np.array([[1.0]]), cp.reshape(p, (1, 49), order="C")],
                 [cp.reshape(p, (49, 1), order="C"), P]])
    # Non-DC rows of A_red: actually A_eq_2 has DC row 0 = 1s
    B0_mat = np.vstack([np.real(F2[b0_idx2]), np.imag(F2[b0_idx2])])
    Ub, Sb, Vtb = np.linalg.svd(B0_mat, full_matrices=False)
    rb = int(np.sum(Sb > 1e-10))
    B0_red = Vtb[:rb]
    # Also enforce pointwise edge? No, T2-1 L2-1 specifically states:
    # p>=0, sum p=1, hat_p|_{B0\{0}}=0, L_k>=0, L_2>=0.5*(L_1^2-L_1), circle invariant!
    # Check: Tr(Q_L2 P) >= 0 AND (Tr(Q_E1 P) <= 4 beta0)!
    # Notice L_2 >= 0.5*(L_1^2 - L_1) is convex in (L_1, L_2) -> Schur complement!
    L1_expr = (4.0 * BETA0 - cp.sum(cp.multiply(Q_E1, P))) / BAR_VT7
    L2_expr = cp.sum(cp.multiply(Q_L2, P))
    # Plus exact spatial RLT: P >= 0 (entrywise!), P 1 = p!
    cons_sdp = [
        M >> 0,
        p >= 0,
        P >= 0,
        cp.sum(p) == 1.0,
        P @ np.ones(49) == p,
        B0_red @ p == 0,
        B0_red @ P == 0,
        L1_expr >= 0,
        L2_expr >= 0,
        2.0 * L2_expr + L1_expr >= cp.square(L1_expr),
    ]
    # Test SDP with and without edge-free constraint? Wait: L2-1 did NOT add edge-free (in fact p in P_2 allows edges!).
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Q_E1, P)) / (4.0 * BETA0)), cons_sdp)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    sdp_e1_ratio = float(prob.value) if prob.value is not None else None
    # Check n=1 exact max E1_ratio too (linear in p^2, wait on n=1 p = p1 + v)
    n1_best = chk_n1["E1_ratio"]
    n1_best_asym = chk_n1_asym["E1_ratio"]

    # Check L_2 >= 0.5 (L_1^2 - L_1) on feasible n=2 point
    chk_n2_best = verify_t2_1_on_p(best_feas_p, 2) if best_feas_p is not None else None

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "n1_p1": chk_n1,
        "n1_p1_asym": chk_n1_asym,
        "n2_p1_prod": chk_n2_prod,
        "c5_n2_q_diag_err": c5_q_diag_err,
        "n2_feas_best_E1_ratio": round(best_feas_E1, 6),
        "n2_feas_best_Lambda2": round(best_lam2, 6),
        "n2_feas_best_check": {
            "max_R2_spread": chk_n2_best["max_R2_spread"],
            "max_Lk_err_corrected": chk_n2_best["max_Lk_err_corrected"],
            "chain_rule_err": chk_n2_best["chain_rule_err"],
            "L1_L2": chk_n2_best["L_spatial"][1:3],
        } if chk_n2_best else None,
        "L2_1_n2_SDP_status": prob.status,
        "L2_1_n2_SDP_max_E1_ratio": round(sdp_e1_ratio, 6) if sdp_e1_ratio is not None else None,
        "L2_1_n2_SDP_min_Lambda2": round((4.0 * BETA0 * (1.0 - sdp_e1_ratio)) / (2.0 * BAR_VT7), 6) if sdp_e1_ratio is not None else None,
    }


# ---------------------------------------------------------------------------
# Probe 4: T2-2 (Lee-defect derivative + poly deg=1..4 on r=2,3,4,6 + deg=5..7 th_219 Edm)
# ---------------------------------------------------------------------------
def build_core_type_data(M: np.ndarray):
    r = M.shape[0]
    P = np.hstack([np.eye(r, dtype=int), M.astype(int)]) % 7
    # Build f0^(S)(z) and Z via exact core enumeration for r <= 4, or direct for r=6?
    # Wait: for r=6, 7^6 = 117,649 (small!), and W7^{\otimes 12} via syndrome folding:
    # Actually use P = [I_r | M] in F_7^{r x 2r}: iterate xi in F_7^r (7^r <= 117,649!),
    # compute u = xi @ P mod 7 (shape N x 2r), keep Core = all coords in {0,1,2,5,6}!
    # Exact! And gives exact w1, w2, W(xi), p_type, C_t(z)!
    N = 7 ** r
    xis = np.array(list(product(range(7), repeat=r)), dtype=np.int16)
    u = (xis @ P) % 7  # (N, 2r)
    core_mask = np.all(u != 3, axis=1) & np.all(u != 4, axis=1)
    core_mask[0] = False  # exclude 0 -> Core*
    xi_c = xis[core_mask]
    u_c = u[core_mask]
    w1 = np.sum((u_c == 1) | (u_c == 6), axis=1)
    w2 = np.sum((u_c == 2) | (u_c == 5), axis=1)
    W_c = (U1 ** w1) * (U2 ** w2)
    F0_r = F0 ** r
    # Compute f0^(S)(z) via 1D/ND FFT of indicator? Even simpler: xi_c has weight W_c, so
    # f_0^{(S)}(z) = F0_r^{-1} * (1 + sum_{xi in Core*} W_c cos(2pi <xi, z>/7))
    # Build 7^r array A_spec[xi] = W_c (and 1 at 0) and run r-D numpy fftn!
    A_spec = np.zeros((7,) * r, dtype=float)
    A_spec.ravel()[0] = 1.0
    lin_idx = np.zeros(xi_c.shape[0], dtype=int)
    for j in range(r):
        lin_idx = lin_idx * 7 + xi_c[:, j]
    A_spec.ravel()[lin_idx] = W_c
    f_vals = np.real(np.fft.fftn(A_spec)).ravel()
    # Z = {z != 0 : f_vals[z] < 1e-9}
    z_idx = np.where((np.arange(N) > 0) & (np.abs(f_vals) < 1e-9))[0]
    # Keep canonical pair representative z < -z
    z_reps = []
    seen = set()
    for zi in z_idx:
        if zi in seen:
            continue
        zv = xis[zi]
        nz = tuple((-int(c)) % 7 for c in zv)
        nzi = 0
        for c in nz:
            nzi = nzi * 7 + c
        seen.add(int(zi))
        seen.add(nzi)
        z_reps.append(zv)
    Z = np.array(z_reps, dtype=np.int16) if z_reps else np.zeros((0, r), dtype=np.int16)

    # Group Core* by (w1, w2) types
    type_map: dict[tuple[int, int], list[int]] = {}
    for k in range(xi_c.shape[0]):
        t = (int(w1[k]), int(w2[k]))
        type_map.setdefault(t, []).append(k)
    types = sorted(type_map.keys())
    T_len = len(types)
    denom = F0_r - 1.0
    p_type = np.zeros(T_len, dtype=float)
    # C_mat[i, t] = sum_{xi in t} (W_c/denom) * cos(2pi <xi, z_i>/7)
    # Compute in chunks to keep RAM tiny!
    C_mat = np.zeros((Z.shape[0], T_len), dtype=float)
    for ti, t in enumerate(types):
        idxs = np.array(type_map[t], dtype=int)
        wt = W_c[idxs] / denom
        p_type[ti] = float(np.sum(wt))
        if Z.shape[0] > 0:
            xt = xi_c[idxs]
            # chunk over Z if needed
            for s in range(0, Z.shape[0], 256):
                dots = (Z[s : s + 256] @ xt.T) % 7
                C_mat[s : s + 256, ti] = np.cos(2.0 * math.pi * dots / 7.0) @ wt
    return {
        "r": r, "F0_r": F0_r, "n_Z": 2 * Z.shape[0], "n_zp": Z.shape[0],
        "n_cp": xi_c.shape[0] // 2, "n_types": T_len, "types": types,
        "p_type": p_type, "C_mat": C_mat, "Z": Z, "xi_c": xi_c, "u_c": u_c, "W_c": W_c,
    }


def solve_poly_ct(dat: dict, deg: int | None) -> float:
    p_t = dat["p_type"]
    C = dat["C_mat"]
    F0_r = dat["F0_r"]
    denom = F0_r - 1.0
    target = 1.0 / denom  # g === 1 achieves -C @ 1 = target identically!
    T_len = len(p_t)
    if C.shape[0] == 0:
        return 1.0
    if deg is None:
        g = cp.Variable(T_len, nonneg=True)
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(p_t, cp.square(g)))), [-C @ g >= target])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
            return 1.0
        return max(1.0, float(1.0 / prob.value))

    # Build falling-factorial design matrix B (T_len, n_feat)
    types = dat["types"]
    cols = []
    def ff(w: int, k: int) -> float:
        out = 1.0
        for i in range(k):
            out *= (w - i)
        return out
    for s in range(0, deg + 1):
        for a in range(s + 1):
            b = s - a
            col = np.array([ff(w1, a) * ff(w2, b) / ((U1 ** a) * (U2 ** b)) for (w1, w2) in types], dtype=float)
            cols.append(col)
    B = np.column_stack(cols)
    # Orthogonalize/normalize columns for numerical conditioning of CLARABEL!
    U_b, S_b, _ = np.linalg.svd(B * np.sqrt(p_t)[:, None], full_matrices=False)
    keep = S_b > 1e-12 * S_b[0]
    Q_b = U_b[:, keep] / np.sqrt(p_t)[:, None]  # orthonormal in L^2(p_t)!
    n_f = Q_b.shape[1]
    # Note: E_p[(Q_b @ c)^2] = ||c||_2^2! And constraint is g = max(0, Q_b c) >= 0:
    # We test g = Q_b c >= 0 (linear subspace positive) vs T2-2's non-negative max(0, Q_b c)!
    # Wait: for poly deg=d in T2-2, it says g(w1, w2) = max(0, Q_b c), i.e., find c minimizing E_p[g^2]
    # s.t. g >= 0, g >= Q_b c, -C @ g >= target! Wait: in minimizing E_p[g^2], g = max(0, Q_b c) is convex epigraph
    # ONLY for upper bound on g, NOT equality! If we drop g <= Q_b c, g becomes unrestricted >= 0!
    # So T2-2's exact linear-polynomial dual enforces g = Q_b c >= 0!
    c = cp.Variable(n_f)
    g = Q_b @ c
    prob = cp.Problem(cp.Minimize(cp.sum_squares(c)), [g >= 0.0, -C @ g >= target])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return 1.0
    # Verify actual constraint satisfaction on g!
    gv = Q_b @ c.value
    if np.min(gv) < -1e-6 or np.min(-C @ gv) < target - 1e-6:
        return 1.0
    return max(1.0, float(1.0 / prob.value))


def solve_poly_ct_linearized_check(dat: dict, deg: int) -> dict:
    """Check Jensen-Farkas linear feasibility: does there exist delta in span(poly deg)
    with E_p[delta] = 0 and -sum_t delta_t C_t(z) > 0 for all z in Z?
    (By T2 §1.2, this is EXACT iff poly deg beats 1.0 with g = 1 + eps * delta >= 0!)
    """
    p_t = dat["p_type"]
    C = dat["C_mat"]
    types = dat["types"]
    def ff(w: int, k: int) -> float:
        out = 1.0
        for i in range(k):
            out *= (w - i)
        return out
    cols = []
    for s in range(1, deg + 1):
        for a in range(s + 1):
            b = s - a
            col = np.array([ff(w1, a) * ff(w2, b) / ((U1 ** a) * (U2 ** b)) for (w1, w2) in types], dtype=float)
            col = col - float(p_t @ col)  # center so E_p[delta] = 0
            cols.append(col)
    B = np.column_stack(cols)
    # Normalize columns
    norms = np.maximum(np.linalg.norm(B * np.sqrt(p_t)[:, None], axis=0), 1e-15)
    B = B / norms
    # Check max margin t s.t. -C @ (B @ c) >= t, ||c||_inf <= 1
    A_ub = np.hstack([C @ B, np.ones((C.shape[0], 1))])
    n_f = B.shape[1]
    res = linprog(
        np.r_[np.zeros(n_f), -1.0],
        A_ub=A_ub, b_ub=np.zeros(C.shape[0]),
        bounds=[(-1.0, 1.0)] * n_f + [(None, 1.0)],
        method="highs",
    )
    ok = bool(res.success and res.x[-1] > 1e-9)
    return {"beats_1": ok, "margin": float(res.x[-1]) if res.success else 0.0, "n_feat": n_f}


def probe_t2_2() -> dict:
    t0 = time.perf_counter()
    # 1. Verify T2-2 exact derivative identity on M_H5 (r=2)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=int)
    dat_h5 = build_core_type_data(M_H5)
    P_h5 = np.hstack([np.eye(2, dtype=int), M_H5]) % 7
    xis2 = np.array(list(product(range(7), repeat=2)), dtype=int)
    xs4 = np.array(list(product(range(7), repeat=4)), dtype=int)
    W_hat_u = np.array([1.0 + 2*U1*math.cos(2*math.pi*b/7) + 2*U2*math.cos(4*math.pi*b/7) for b in range(7)])
    dW1 = np.array([2*math.cos(2*math.pi*b/7) for b in range(7)])
    dW2 = np.array([2*math.cos(4*math.pi*b/7) for b in range(7)])
    # Compare LHS (sum_{Core*} (w1/u1) W cos) vs RHS (1/49 sum_{Px=z} sum_k dW1(x_k) prod_{j!=k} W_hat(x_j))
    w1_c = np.sum((dat_h5["u_c"] == 1) | (dat_h5["u_c"] == 6), axis=1)
    w2_c = np.sum((dat_h5["u_c"] == 2) | (dat_h5["u_c"] == 5), axis=1)
    err_d1, err_d2 = 0.0, 0.0
    d1_vals, d2_vals = [], []
    # Spatial RHS via P_h5 x = z
    Px = (xs4 @ P_h5.T) % 7
    Wh_prod = np.prod(W_hat_u[xs4], axis=1)
    # Termwise
    sum_d1 = np.zeros(len(xs4))
    sum_d2 = np.zeros(len(xs4))
    for k in range(4):
        other = np.ones(len(xs4))
        for j in range(4):
            if j != k:
                other *= W_hat_u[xs4[:, j]]
        sum_d1 += dW1[xs4[:, k]] * other
        sum_d2 += dW2[xs4[:, k]] * other
    for z in dat_h5["Z"]:
        dots = (dat_h5["xi_c"] @ z) % 7
        cs = np.cos(2.0 * math.pi * dots / 7.0)
        lhs1 = float(np.sum((w1_c / U1) * dat_h5["W_c"] * cs))
        lhs2 = float(np.sum((w2_c / U2) * dat_h5["W_c"] * cs))
        mask_z = (Px[:, 0] == z[0]) & (Px[:, 1] == z[1])
        rhs1 = float(np.sum(sum_d1[mask_z]) / 49.0)
        rhs2 = float(np.sum(sum_d2[mask_z]) / 49.0)
        err_d1 = max(err_d1, abs(lhs1 - rhs1))
        err_d2 = max(err_d2, abs(lhs2 - rhs2))
        d1_vals.append(round(lhs1, 6))
        d2_vals.append(round(lhs2, 6))

    # 2. Verify poly deg=1..4 on M_H5, r3_min, S41-11 ORIG, S41-11 Edm, Y6_neg, th_219 Edm (and deg=5,6,7 on th_219 Edm!)
    with open(MOVE18_DIR / "route_b_sparse_and_analytic_l2_out.json") as f:
        m18 = json.load(f)
    benches = {}
    for b in m18["benchmarks"]:
        name = b["name"]
        if b["r"] >= 8:
            continue
        M = np.array(b["M"], dtype=int)
        dat = build_core_type_data(M)
        E_ct = solve_poly_ct(dat, None)
        res = {"r": b["r"], "n_Z": dat["n_Z"], "n_types": dat["n_types"], "E_ct": round(E_ct, 6), "m18_E_ct": round(b["core_type_l2"]["E_pos2_lb"], 6)}
        degs = [1, 2, 3, 4] + ([5, 6, 7] if "th_219" in name else [])
        for deg in degs:
            res[f"deg{deg}"] = round(solve_poly_ct(dat, deg), 6)
            res[f"deg{deg}_jf"] = solve_poly_ct_linearized_check(dat, deg)["beats_1"]
        benches[name] = res

    # 3. Also test r3_min AND worst core_type r=3 class AND sample/all 603 classes with fast Jensen-Farkas LP!
    with open(MOVE18_DIR / "r3_census_out.json") as f:
        r3c = json.load(f)
    M_r3min = np.array(r3c["global_min_E_pos2_rep"], dtype=int)
    dat_r3min = build_core_type_data(M_r3min)
    r3min_res = {"E_ct": round(solve_poly_ct(dat_r3min, None), 6)}
    for deg in [1, 2, 3, 4]:
        r3min_res[f"deg{deg}"] = round(solve_poly_ct(dat_r3min, deg), 6)

    # Worst core_type class in r3_census_out.json (highest core_type_rt_CS)
    all_classes = r3c["all_classes_summary"]
    worst_ct_entry = max(all_classes, key=lambda c: c["core_type_rt_CS"])
    M_worst = np.array(worst_ct_entry["rep_M"], dtype=int)
    dat_worst = build_core_type_data(M_worst)
    worst_res = {"rep_M": worst_ct_entry["rep_M"], "m18_rt_CS": worst_ct_entry["core_type_rt_CS"], "E_ct": round(solve_poly_ct(dat_worst, None), 6)}
    for deg in [1, 2, 3, 4, 5]:
        worst_res[f"deg{deg}"] = round(solve_poly_ct(dat_worst, deg), 6)

    # Check ALL 603 r=3 classes via exact Jensen-Farkas HiGHS LP (deg=1,2,3,4)!
    # (Super fast: ~1-2 s total!)
    jf_counts = {1: 0, 2: 0, 3: 0, 4: 0}
    for cl in all_classes:
        M_c = np.array(cl["rep_M"], dtype=int)
        dat_c = build_core_type_data(M_c)
        for deg in (1, 2, 3, 4):
            if solve_poly_ct_linearized_check(dat_c, deg)["beats_1"]:
                jf_counts[deg] += 1

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "M_H5_deriv_err": {"d1": err_d1, "d2": err_d2, "d1_set": sorted(set(d1_vals)), "d2_set": sorted(set(d2_vals))},
        "benchmarks": benches,
        "r3_min": r3min_res,
        "r3_worst_ct": worst_res,
        "r3_all603_jf_beats1": jf_counts,
    }


# ---------------------------------------------------------------------------
# Probe 5: T3-1 (L(a,b), 1.0^r vs 1.011972^r arithmetic bug, C_5[2,1,1,1,2]^{2,3,4})
# ---------------------------------------------------------------------------
def probe_t3_1() -> dict:
    t0 = time.perf_counter()
    def L_formula(a: float, b: float) -> float:
        if b <= a / 2.0:
            return a
        if b >= 2.0 * a:
            return b
        return 2.0 * a + 2.0 * b - 2.0 * math.sqrt(2.0 * a * b)

    M_big = 100000.0
    ab_pairs = [(1.0, 0.3), (1.0, 0.5), (1.0, 0.8), (1.0, 1.0), (1.0, 1.5), (1.0, 2.0), (1.0, 3.0)]
    L_checks = []
    for a, b in ab_pairs:
        vt, _ = solve_weighted_lovasz_c5([M_big, a, b, a, M_big])
        diff = vt - M_big
        lf = L_formula(a, b)
        L_checks.append({"a": a, "b": b, "num_diff": round(diff, 6), "formula": round(lf, 6), "err": round(abs(diff - lf), 6)})

    # Check T3-1's density threshold bug at a=b=1, r = t * L(1,1)!
    L11 = 4.0 - 2.0 * math.sqrt(2.0)
    exponent_at_D1 = L11 * (1.0 - math.log(L11))
    D_required_to_beat_trivial = L11 * math.exp(1.0 / L11 - 1.0)

    # Check C_5[2,1,1,1,2] exact vt_w and k=2,3 MWIS
    vt_21112, _ = solve_weighted_lovasz_c5([2, 1, 1, 1, 2])
    w_single = np.array([2, 1, 1, 1, 2], dtype=float)
    # Check k=3 heavy-root-free 6-word set validity
    words6 = [(0,0,1),(0,1,4),(1,4,4),(3,0,0),(4,3,0),(4,4,3)]
    def c5_adj(u, v):
        return all((u[i] - v[i]) % 5 in (0, 1, 4) for i in range(len(u)))
    valid6 = all(not c5_adj(words6[i], words6[j]) for i in range(6) for j in range(i + 1, 6))
    # Also check exact k=2 MWIS of C_5[2,1,1,1,2]^2
    def exact_mwis_c5w(k: int, w1: list[int]) -> int:
        pts = list(product(range(5), repeat=k))
        N = len(pts)
        ws = np.array([math.prod(w1[c] for c in p) for p in pts], dtype=float)
        rows, cols = [], []
        r = 0
        for i in range(N):
            pi = pts[i]
            for j in range(i + 1, N):
                pj = pts[j]
                if all((pi[c] - pj[c]) % 5 in (0, 1, 4) for c in range(k)):
                    rows.extend([r, r])
                    cols.extend([i, j])
                    r += 1
        M_sp = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
        res = milp(c=-ws, integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.ones(N)), constraints=LinearConstraint(M_sp, -np.inf, np.ones(r)))
        return int(round(-res.fun))
    mwis_k2 = exact_mwis_c5w(2, [2, 1, 1, 1, 2])
    mwis_k3 = exact_mwis_c5w(3, [2, 1, 1, 1, 2])

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "L_checks": L_checks,
        "L_1_1": round(L11, 8),
        "T3_1_density_bug": {
            "L_times_1_minus_lnL": round(exponent_at_D1, 6),
            "lt_1_loses_to_trivial": exponent_at_D1 < 1.0,
            "D_required_to_match_trivial_02k": round(D_required_to_beat_trivial, 6),
        },
        "C5_21112_vt_w": round(vt_21112, 6),
        "C5_21112_k2_mwis": mwis_k2,
        "C5_21112_k3_mwis": mwis_k3,
        "C5_21112_k3_root_v": round(mwis_k3 ** (1.0 / 3.0), 6),
        "heavy_root_free_6words_valid": valid6,
        "I2_sq_bound_k4": 100,
    }


# ---------------------------------------------------------------------------
# Probe 6: T3-2 (Period-3 chiral shear d=2, d=3 1-nb, d=3 range-2 local search!)
# ---------------------------------------------------------------------------
def lee7(a: int, b: int) -> int:
    d = (a - b) % 7
    return min(d, 7 - d)


def count_cavities(codes: list[tuple[int, ...]], n: int) -> tuple[bool, int, list[tuple[int, ...]]]:
    # Check pairwise valid
    k = len(codes)
    for i in range(k):
        ci = codes[i]
        for j in range(i + 1, k):
            cj = codes[j]
            if all(lee7(ci[d], cj[d]) <= 1 for d in range(n)):
                return False, 0, []
    # Find all cavities
    cavs = []
    for x in product(range(7), repeat=n):
        ok = True
        for c in codes:
            if all(lee7(x[d], c[d]) <= 1 for d in range(n)):
                ok = False
                break
        if ok:
            cavs.append(x)
    return True, len(cavs), cavs


def probe_t3_2() -> dict:
    t0 = time.perf_counter()
    # d=2 exact 64 binary pairs (f0, f1)
    d2_valid = 0
    d2_with_cav = []
    for m0 in range(8):
        f0 = [(m0 >> i) & 1 for i in range(3)]
        for m1 in range(8):
            f1 = [(m1 >> i) & 1 for i in range(3)]
            codes = [((2 * b0 + f0[b1]) % 7, (2 * b1 + f1[b0]) % 7) for b0 in range(3) for b1 in range(3)]
            ok, nc, cavs = count_cavities(codes, 2)
            if ok:
                d2_valid += 1
                if nc > 0:
                    d2_with_cav.append((f0, f1, nc, cavs))

    # d=3 exact 512 1-neighbor cyclic triples (f0, f1, f2)
    d3_1nb_valid = 0
    d3_1nb_max_cav = 0
    for m0 in range(8):
        f0 = [(m0 >> i) & 1 for i in range(3)]
        for m1 in range(8):
            f1 = [(m1 >> i) & 1 for i in range(3)]
            for m2 in range(8):
                f2 = [(m2 >> i) & 1 for i in range(3)]
                codes = [
                    ((2 * b0 + f0[b1]) % 7, (2 * b1 + f1[b2]) % 7, (2 * b2 + f2[b0]) % 7)
                    for b0 in range(3) for b1 in range(3) for b2 in range(3)
                ]
                ok, nc, _ = count_cavities(codes, 3)
                if ok:
                    d3_1nb_valid += 1
                    d3_1nb_max_cav = max(d3_1nb_max_cav, nc)

    # d=3 range-2 local search: psi_i(b) = f_i(b_{i+1}, b_{i+2}) in {0, 1} (3 tables of 9 bits = 27 bits!)
    # Use vectorized 343-point coverage count!
    bpts = np.array(list(product(range(3), repeat=3)), dtype=np.int32)  # (27, 3)
    xpts = np.array(list(product(range(7), repeat=3)), dtype=np.int32)  # (343, 3)
    # Precompute index map of base tuples
    idx_nb = np.empty((3, 27), dtype=np.int32)
    for i in range(3):
        j1, j2 = (i + 1) % 3, (i + 2) % 3
        idx_nb[i] = bpts[:, j1] * 3 + bpts[:, j2]
    # Precompute 343-length coverage bitmask for every possible vertex v in Z_7^3
    cov_mask = np.zeros(343, dtype=object)  # Python big ints!
    for v_i in range(343):
        pv = xpts[v_i]
        m_int = 0
        for x_i in range(343):
            px = xpts[x_i]
            if (min((px[0]-pv[0])%7, (pv[0]-px[0])%7) <= 1 and
                min((px[1]-pv[1])%7, (pv[1]-px[1])%7) <= 1 and
                min((px[2]-pv[2])%7, (pv[2]-px[2])%7) <= 1):
                m_int |= (1 << x_i)
        cov_mask[v_i] = m_int
    # Wait: fast conflict check: two base pts b, b' can only conflict if |b_i - b'_i| <= 1 for all i!
    conflict_pairs = []
    for i in range(27):
        for j in range(i + 1, 27):
            if np.all(np.abs(bpts[i] - bpts[j]) <= 1):
                conflict_pairs.append((i, j))
    # For each coord i, 2*b_i + s in {0..5}, so |c_i - c'_i| <= 1 iff |2(b_i-b'_i) + (s-s')| <= 1!
    # Check Lee7 distance <= 1 for any (s, s') in {0,1}^2
    def decode_codes(bits: np.ndarray) -> list[int]:
        # bits: (3, 9) in {0,1}
        res = []
        for k in range(27):
            c0 = (2 * int(bpts[k, 0]) + int(bits[0, idx_nb[0, k]])) % 7
            c1 = (2 * int(bpts[k, 1]) + int(bits[1, idx_nb[1, k]])) % 7
            c2 = (2 * int(bpts[k, 2]) + int(bits[2, idx_nb[2, k]])) % 7
            res.append(c0 * 49 + c1 * 7 + c2)
        return res

    def eval_bits(bits: np.ndarray) -> tuple[int, int]:
        # return (n_conflicts, n_cavities)
        cs = decode_codes(bits)
        conf = 0
        for i, j in conflict_pairs:
            ci, cj = cs[i], cs[j]
            a0, a1, a2 = ci // 49, (ci // 7) % 7, ci % 7
            b0, b1, b2 = cj // 49, (cj // 7) % 7, cj % 7
            if (min((a0-b0)%7,(b0-a0)%7) <= 1 and
                min((a1-b1)%7,(b1-a1)%7) <= 1 and
                min((a2-b2)%7,(b2-a2)%7) <= 1):
                conf += 1
        if conf > 0:
            return conf, 0
        union = 0
        for c in cs:
            union |= cov_mask[c]
        return 0, 343 - union.bit_count()

    rng = np.random.default_rng(7)
    best_r2_valid_cav = -1
    best_r2_valid_count = 0
    best_r2_bits = None
    for restart in range(20):
        bits = rng.integers(0, 2, size=(3, 9))
        conf, cav = eval_bits(bits)
        score = -100 * conf + cav
        # SA + greedy flips
        for step in range(250):
            r_i = int(rng.integers(0, 3))
            c_i = int(rng.integers(0, 9))
            bits[r_i, c_i] ^= 1
            nc, nv = eval_bits(bits)
            ns = -100 * nc + nv
            if ns >= score or (nc == conf and nv >= cav):
                conf, cav, score = nc, nv, ns
            elif step < 150 and rng.random() < math.exp((ns - score) / max(0.5, 20.0 * (1.0 - step / 150.0))):
                conf, cav, score = nc, nv, ns
            else:
                bits[r_i, c_i] ^= 1
        if conf == 0:
            best_r2_valid_count += 1
            if cav > best_r2_valid_cav:
                best_r2_valid_cav = cav
                best_r2_bits = bits.tolist()

    # Also test unconstrained general psi : {0,1,2}^3 -> {0,1}^3 (81 bits!)
    def eval_gen(sbits: np.ndarray) -> tuple[int, int]:
        cs = [((2*int(bpts[k,0])+int(sbits[k,0]))%7)*49 +
              ((2*int(bpts[k,1])+int(sbits[k,1]))%7)*7 +
              ((2*int(bpts[k,2])+int(sbits[k,2]))%7) for k in range(27)]
        conf = 0
        for i, j in conflict_pairs:
            ci, cj = cs[i], cs[j]
            a0, a1, a2 = ci // 49, (ci // 7) % 7, ci % 7
            b0, b1, b2 = cj // 49, (cj // 7) % 7, cj % 7
            if (min((a0-b0)%7,(b0-a0)%7) <= 1 and
                min((a1-b1)%7,(b1-a1)%7) <= 1 and
                min((a2-b2)%7,(b2-a2)%7) <= 1):
                conf += 1
        if conf > 0:
            return conf, 0
        union = 0
        for c in cs:
            union |= cov_mask[c]
        return 0, 343 - union.bit_count()

    # Start from all-zero shift (valid, 0 cavities) and try single/SA flips maximizing cavities
    best_gen_cav = 0
    for restart in range(10):
        sb = rng.integers(0, 2, size=(27, 3)) if restart > 0 else np.zeros((27, 3), dtype=int)
        conf, cav = eval_gen(sb)
        score = -100 * conf + cav
        for step in range(400):
            k_i = int(rng.integers(0, 27))
            d_i = int(rng.integers(0, 3))
            sb[k_i, d_i] ^= 1
            nc, nv = eval_gen(sb)
            ns = -100 * nc + nv
            if ns >= score:
                conf, cav, score = nc, nv, ns
            elif step < 250 and rng.random() < math.exp((ns - score) / max(0.5, 30.0 * (1.0 - step / 250.0))):
                conf, cav, score = nc, nv, ns
            else:
                sb[k_i, d_i] ^= 1
        if conf == 0 and cav > best_gen_cav:
            best_gen_cav = cav

    # Also verify exact max IS inside the best d=3 range-2 cavity set
    d3_r2_max_is = 0
    d3_r2_cavs = []
    if best_r2_bits is not None and best_r2_valid_cav > 0:
        from itertools import combinations
        ba = np.array(best_r2_bits)
        cs_best = [((2*int(bpts[k,0])+int(ba[0,idx_nb[0,k]]))%7,
                    (2*int(bpts[k,1])+int(ba[1,idx_nb[1,k]]))%7,
                    (2*int(bpts[k,2])+int(ba[2,idx_nb[2,k]]))%7) for k in range(27)]
        _, _, d3_r2_cavs = count_cavities(cs_best, 3)
        for r in range(1, len(d3_r2_cavs) + 1):
            for sub in combinations(d3_r2_cavs, r):
                if all(not all(lee7(sub[i][d], sub[j][d]) <= 1 for d in range(3)) for i in range(r) for j in range(i + 1, r)):
                    d3_r2_max_is = r
    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "d2_valid_of_64": d2_valid,
        "d2_with_cavities": [{"f0": x[0], "f1": x[1], "n_cav": x[2], "cavs": x[3]} for x in d2_with_cav],
        "d3_1nb_valid_of_512": d3_1nb_valid,
        "d3_1nb_max_cav": d3_1nb_max_cav,
        "d3_range2_restarts_valid": best_r2_valid_count,
        "d3_range2_max_cav": best_r2_valid_cav,
        "d3_range2_cavs": d3_r2_cavs,
        "d3_range2_max_is": d3_r2_max_is,
        "d3_range2_total_is": 27 + d3_r2_max_is,
        "d3_range2_best_bits": best_r2_bits,
        "d3_general_81bit_max_cav": best_gen_cav,
    }


# ---------------------------------------------------------------------------
# Probe 7: T4-1 (idel_witness_n7_M3910.json + Thm 15-1 + asymmetric/complex a_2 test!)
# ---------------------------------------------------------------------------
def probe_t4_1() -> dict:
    t0 = time.perf_counter()
    # 1. Verify idel_witness_n7_M3910.json 1.80x violation!
    with open(MOVE14_DIR / "idel_witness_n7_M3910.json") as f:
        jw = json.load(f)
    M = int(jw["M"])
    n = int(jw["n"])
    q = int(jw["q"])
    # Marginals on each coord j: marg[j, c] = sum_{idx: coord_j(idx)=c} val
    margs = np.zeros((n, q), dtype=float)
    # idx=0 has value M (diagonal a(0) = M)
    margs[:, 0] += M
    for idx_v, val in jw["pairs"]:
        tmp = int(idx_v)
        coords = []
        for _ in range(n):
            coords.append(tmp % q)
            tmp //= q
        coords.reverse()
        for j in range(n):
            margs[j, coords[j]] += float(val)
            margs[j, (-coords[j]) % q] += float(val)
    # Check sum of each marginal == M^2
    marg_sums = [float(margs[j].sum()) for j in range(n)]
    # Compute hat_a(k * e_j) / M^2 for k = 1, 2, 3
    hat_a = {}
    for k in (1, 2, 3):
        vals = []
        for j in range(n):
            v = sum(margs[j, c] * math.cos(2.0 * math.pi * k * c / q) for c in range(q)) / (M * M)
            vals.append(float(v))
        hat_a[f"k={k}"] = {"min": min(vals), "max": max(vals), "vals": [round(x, 6) for x in vals]}
    beta0_sq = BETA0 ** 2
    ratio_k3 = hat_a["k=3"]["max"] / beta0_sq

    # 2. Verify Lemma T4-1a on exact I_10 subset C_7^2
    I10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    ind = np.zeros((7, 7), dtype=float)
    for x, y in I10:
        ind[x, y] = 1.0
    hat_ind = np.fft.fft2(ind)
    pow_ind = np.abs(hat_ind) ** 2
    M10 = len(I10)
    # Spectral Phi_I(j=1): sum_{xi0 in {0,1,2,5,6}} W7[xi0] * |hat_1I(xi0, 3)|^2 / (M10 * vt7^2)
    core1 = [0, 1, 2, 5, 6]
    phi_spec = sum(W7[xi0] * pow_ind[xi0, 3] for xi0 in core1) / (M10 * VT7 * VT7)
    # Spatial Phi_I(j=1): x_0 in {-1, 0, 1}, x_1 over ALL Z_7!
    a10 = np.real(np.fft.ifft2(pow_ind))
    phi_spat = 0.0
    for x0 in (-1, 0, 1):
        w = 1.0 if x0 == 0 else BETA0
        for x1 in range(7):
            phi_spat += a10[x0 % 7, x1] * w * math.cos(6.0 * math.pi * x1 / 7.0)
    phi_spat /= (M10 * VT7)
    pi1 = sum(W7[xi0] * W7[s] * pow_ind[xi0, s] for xi0 in core1 for s in (1, 6)) / (M10 * VT7 * VT7)
    pi2 = sum(W7[xi0] * W7[s] * pow_ind[xi0, s] for xi0 in core1 for s in (2, 5)) / (M10 * VT7 * VT7)
    rhs = BETA0 - 0.5 * A1_COEFF * pi1 - 0.5 * A2_COEFF * pi2

    # 3. WEAKEST LEMMA TEST: Can ANY asymmetric (real, non-negative) p_2 in Delta(Z_7^2) realize a_2?!
    # Constraints on p_2 (49 real vars >= 0):
    #   sum p_2 = 1
    #   hat_p2(xi) = 0 for all xi in Core_2 \ {0} (i.e. {0,1,2,5,6}^2 \ {(0,0)})
    #   hat_p2(0,3) = hat_p2(3,0) = hat_p2(3,3) = 0 (and conjugates)
    #   |hat_p2(xi)|^2 = beta0/2 for all xi in O(1,3) (8 modes, 4 conjugate pairs!)
    #   |hat_p2(xi)|^2 = beta0^2/2 for all xi in O(2,3) (8 modes, 4 conjugate pairs!)
    F2 = build_fourier_nd(7, 2)
    pts2 = [tuple(p) for p in product(range(7), repeat=2)]
    idx2 = {p: i for i, p in enumerate(pts2)}
    zero_modes = [i for i, p in enumerate(pts2) if p != (0, 0) and p[0] in (0, 1, 2, 5, 6) and p[1] in (0, 1, 2, 5, 6)]
    zero_modes += [idx2[(0, 3)], idx2[(0, 4)], idx2[(3, 0)], idx2[(4, 0)], idx2[(3, 3)], idx2[(3, 4)], idx2[(4, 3)], idx2[(4, 4)]]
    # 4 conjugate-pair representatives for O(1,3) and 4 for O(2,3)
    o13 = [idx2[(1, 3)], idx2[(1, 4)], idx2[(3, 1)], idx2[(4, 1)]]
    o23 = [idx2[(2, 3)], idx2[(2, 4)], idx2[(3, 2)], idx2[(4, 2)]]
    # Build orthonormal basis of affine subspace {p : sum p = 1, F2[zero_modes] p = 0}
    A_lin = np.vstack([np.ones((1, 49)), np.real(F2[zero_modes]), np.imag(F2[zero_modes])])
    b_lin = np.zeros(A_lin.shape[0])
    b_lin[0] = 1.0
    U_l, S_l, Vt_l = np.linalg.svd(A_lin, full_matrices=False)
    rl = int(np.sum(S_l > 1e-10))
    # Particular solution p0 and nullspace basis N_mat (49 x d_null)
    p0 = Vt_l[:rl].T @ ((U_l[:, :rl].T @ b_lin) / S_l[:rl])
    N_mat = Vt_l[rl:].T  # 49 x (49 - rl)
    d_null = N_mat.shape[1]
    # Note: 49 - rl should be 16 (8 complex conjugate pairs -> 16 real DOF for o13 + o23!)
    # Express p directly via complex coefficients z_1..z_8 (phases theta_1..theta_8)!
    t1 = math.sqrt(BETA0 / 2.0)
    t2 = math.sqrt(BETA0 * BETA0 / 2.0)
    # Build inverse DFT matrix from the 8 modes to p(x) = (1/49) * (1 + 2 * sum_k Re(z_k e^{2pi i <xi_k, x>/7}))
    # Note: for fixed phases theta in R^8, p(x) is EXPLICITLY DETERMINED!
    # Check if there exists theta in [0, 2pi)^8 such that min_x p(x) >= 0!
    modes8 = o13 + o23
    mags8 = np.array([t1] * 4 + [t2] * 4, dtype=float)
    # P_cos[k, x] = cos(2pi <xi_k, x>/7), P_sin[k, x] = sin(...)
    # hat_p(xi_k) = mags8[k] * exp(i * theta_k)
    # p(x) = (1/49) * (1 + 2 * sum_k mags8[k] * cos(theta_k + 2pi <xi_k, x>/7))
    # (Check sign: since hat_p = F2 @ p, p = (1/49) F2^* @ hat_p)
    ang_mat = np.zeros((8, 49), dtype=float)
    for k, mi in enumerate(modes8):
        xi = pts2[mi]
        for x_i, x in enumerate(pts2):
            ang_mat[k, x_i] = 2.0 * math.pi * (xi[0] * x[0] + xi[1] * x[1]) / 7.0

    # First verify symmetric real case (theta in {0, pi}^8 -> 2^8 = 256 signs? Wait, symmetric means p(-x)=p(x) so hat_p real -> theta in {0, pi}!)
    min_p_sym = -1e9
    for mask in range(256):
        th = np.array([0.0 if ((mask >> k) & 1) == 0 else math.pi for k in range(8)])
        px = (1.0 + 2.0 * (mags8 @ np.cos(th[:, None] + ang_mat))) / 49.0
        mp = float(px.min())
        if mp > min_p_sym:
            min_p_sym = mp

    # Now optimize ASYMMETRIC / COMPLEX-PHASED theta in R^8 to maximize min_x p(x) (40 restarts, smooth log-sum-exp!)
    rng = np.random.default_rng(123)
    best_min_p_asym = min_p_sym
    best_th = None
    for beta in (100.0, 400.0):
        for r_i in range(25):
            th0 = rng.uniform(0, 2.0 * math.pi, size=8)
            def lse_obj(th):
                px = (1.0 + 2.0 * (mags8 @ np.cos(th[:, None] + ang_mat))) / 49.0
                # Minimize (1/beta) log sum_x exp(-beta * px)  ~= -min_x px
                z = -beta * px
                zm = np.max(z)
                w = np.exp(z - zm)
                val = (zm + math.log(float(w.sum()))) / beta
                w /= w.sum()
                # d(px)/d(th_k) = -2/49 * mags8[k] * sin(th_k + ang_mat[k, :])
                grad = np.zeros(8)
                for k in range(8):
                    dpx = (-2.0 / 49.0) * mags8[k] * np.sin(th[k] + ang_mat[k])
                    grad[k] = -float(w @ dpx)
                return val, grad
            res = minimize(lse_obj, th0, jac=True, method="L-BFGS-B", options={"maxiter": 200})
            px = (1.0 + 2.0 * (mags8 @ np.cos(res.x[:, None] + ang_mat))) / 49.0
            mp = float(px.min())
            if mp > best_min_p_asym:
                best_min_p_asym = mp
                best_th = res.x.tolist()

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "idel_n7_M3910": {
            "M": M, "n": n, "marg_sum_err": max(abs(s - M * M) for s in marg_sums),
            "hat_a": hat_a, "beta0_sq": round(beta0_sq, 6), "k3_violation_factor": round(ratio_k3, 4),
        },
        "thm_15_1_I10": {
            "phi_spec": round(phi_spec, 9), "phi_spat": round(phi_spat, 9), "rhs": round(rhs, 9),
            "err_spec_spat": abs(phi_spec - phi_spat), "err_spec_rhs": abs(phi_spec - rhs),
        },
        "a2_realizability": {
            "d_null": d_null,
            "symmetric_best_min_px": round(min_p_sym, 6),
            "symmetric_feasible": bool(min_p_sym >= -1e-9),
            "asymmetric_best_min_px": round(best_min_p_asym, 6),
            "asymmetric_feasible": bool(best_min_p_asym >= -1e-9),
            "best_theta": [round(x, 5) for x in best_th] if best_th else None,
        },
    }


# ---------------------------------------------------------------------------
# Probe 8: T4-2 (Halmos-Lovasz verification + scope check + Cbar_7^2 & C_7^2 SDP + C_7^3 k=36!)
# ---------------------------------------------------------------------------
def halmos_lovasz_table(A: np.ndarray, k_val: float, orbit_reps: list[tuple[str, int, int]]) -> list[dict]:
    n = A.shape[0]
    rows = []
    for label, u, v in orbit_reps:
        Nu = {w for w in range(n) if A[u, w]}
        Nv = {w for w in range(n) if A[v, w]}
        No = sorted(Nv - Nu)
        R = sorted(set(range(n)) - Nu - Nv - {u, v})
        vt_No = solve_lovasz_theta_general(A[np.ix_(No, No)]) if No else 0.0
        vt_R = solve_lovasz_theta_general(A[np.ix_(R, R)]) if R else 0.0
        gap = k_val - 2.0 - vt_R
        c_uv = float("inf") if (gap > 1e-9 and vt_No <= 1.0 + 1e-9) else (gap / (vt_No - 1.0) if (gap > 0 and vt_No > 1.0 + 1e-9) else 0.0)
        rows.append({
            "orbit": label, "n_No": len(No), "n_R": len(R),
            "vt_No": round(vt_No, 5), "vt_R": round(vt_R, 5),
            "gap": round(gap, 5),
            "c_uv": "inf" if math.isinf(c_uv) else round(c_uv, 5),
        })
    return rows


def solve_t2_pal4_with_t42_cuts(G: dict, k_test: float, c_cuts: dict[tuple[int, int], float], include_pal4: bool = False) -> dict:
    """Feasibility check of T_2^{tr} (+ optional pal4) with exact Halmos-Lovasz cuts
    m_2(a) <= (1 - c(a)) m_1(a) AND sum_v X_v = k_test I (via Var(O)=0)!
    """
    A = G["A"]
    N = G["N"]
    idx = G["idx"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    basis = [(0,)] + [(0, a) for a in non0]
    if include_pal4:
        basis += [(0, a, 0, a) for a in non0]
    cut_list = []
    for orb_pt, c_val in c_cuts.items():
        if c_val <= 0:
            continue
        ai = idx[orb_pt]
        if not A[0, ai]:
            cut_list.append(((0, ai), (0, ai, 0, ai), c_val))
    r = solve_tracial_fast(G, basis, comm=False, max_iters=3000, cuts=cut_list, k_eq=k_test)
    r["k"] = k_test
    return r


def probe_t4_2() -> dict:
    t0 = time.perf_counter()
    G_c7 = m12.make_abelian_graph("C_7", (7,), c7_edge, m12.stab_cyclic)
    G_c5sq = m12.make_abelian_graph("C_5^2", (5, 5), c5sq_edge, m12.stab_d4)
    G_c7sq = m12.make_abelian_graph("C_7^2", (7, 7), c7sq_edge, m12.stab_d4)
    G_cbar7sq = m12.make_abelian_graph("Cbar_7^2", (7, 7), cbar7sq_edge, m12.stab_d4)
    _, A24 = m12.build_g24()

    # C_7 table (k = 3.001)
    t_c7 = halmos_lovasz_table(G_c7["A"], 3.001, [("(2)", 0, 2), ("(3)", 0, 3)])
    # Also check C_7^{dist<=2} theta
    A_c7d2 = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        for j in range(7):
            if i != j and min((j - i) % 7, (i - j) % 7) <= 2:
                A_c7d2[i, j] = True
    vt_c7d2 = solve_lovasz_theta_general(A_c7d2)

    # C_5^2 table (k=5)
    t_c5sq = halmos_lovasz_table(G_c5sq["A"], 5.0, [("(0,2)", 0, G_c5sq["idx"][(0,2)]), ("(1,2)", 0, G_c5sq["idx"][(1,2)]), ("(2,2)", 0, G_c5sq["idx"][(2,2)])])

    # Cbar_7^2 table (k=4.01711)
    t_cbar7sq = halmos_lovasz_table(
        G_cbar7sq["A"], 4.01711,
        [("(0,1)", 0, G_cbar7sq["idx"][(0,1)]), ("(1,1)", 0, G_cbar7sq["idx"][(1,1)]),
         ("(1,2)", 0, G_cbar7sq["idx"][(1,2)]), ("(1,3)", 0, G_cbar7sq["idx"][(1,3)])],
    )

    # C_7^2 table (k=11)
    c7sq_orbs = [("(0,2)", (0,2)), ("(0,3)", (0,3)), ("(1,2)", (1,2)), ("(1,3)", (1,3)), ("(2,2)", (2,2)), ("(2,3)", (2,3)), ("(3,3)", (3,3))]
    t_c7sq = halmos_lovasz_table(G_c7sq["A"], 11.0, [(lbl, 0, G_c7sq["idx"][pt]) for lbl, pt in c7sq_orbs])

    # G_24 table (k=6)
    V24, _ = m12.build_g24()
    G24 = V24 @ V24.T
    j_half = next(j for j in range(1, 24) if abs(G24[0, j] ** 2 - 0.25) < 1e-9)
    j_sqrt2 = next(j for j in range(1, 24) if abs(G24[0, j] ** 2 - 0.5) < 1e-9)
    t_g24 = halmos_lovasz_table(A24, 6.0, [("ip=0.5", 0, j_half), ("ip=1/sqrt2", 0, j_sqrt2)])

    # C_7^3 table (k=36) — asymptotic survival test!
    # Check 3 key non-edge orbits: (0,0,2), (0,2,2), (2,2,2)
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    N3 = 343
    A3 = np.zeros((N3, N3), dtype=bool)
    for i, pi in enumerate(pts3):
        for j, pj in enumerate(pts3):
            if i != j and all((pj[c] - pi[c]) % 7 in (0, 1, 6) for c in range(3)):
                A3[i, j] = True
    # Use analytic bound vartheta(C_7^3[R])? No, compute exact SDP ONLY on N_o (tiny!) and check exact size & upper bound on R!
    # Wait: R(0,0,2) = C_7 x C_7 x {4,5} = C_7^2 x K_2! Exact vartheta = vt7^2 * 1 = 11.006916!
    # Actually let's compute exact theta of R for C_7^3 using vertex-transitivity of subgraphs:
    # R(0,0,2) = C_7^2 x K_2 => vt = vt7^2 = 11.006916, Wait! R = V \ (N[0] u N[v])!
    # For (0,0,2): N[0]={6,0,1}^3 (27v), N[(0,0,2)]={6,0,1}^2 x {1,2,3} (27v).
    # So R has 343 - 45 = 298 vertices! NOT C_7^2 x K_2!
    # Wait: R(0,0,2) contains (x0, x1, x2) where EITHER x0 not in {6,0,1}, OR x1 not in {6,0,1}, OR x2 in {4,5}!
    # Compute exact theta(C_7^3[R]) via cheap bound: R is a subgraph of C_7^3 minus {6,0,1}^2 x {6,0,1,2,3}!
    # Even simpler: compute exact Lovasz theta(C_7^3[R]) ONLY? 298x298 SDP is slow (>10s). Use exact Lovasz dual value (vt_3 = 36.5173) minus exact trace?
    # Better: get EXACT vt(N_o) (only 9 vertices!) and a rigorous LOWER bound on vt(R) from alpha(R) or Schur complement of C_7^3!
    # Actually, for ANY (u,v) in C_7^3, R contains C_7 x C_7 x {4,5} (wait: for (0,0,2), N[0] u N[v] has x2 in {6,0,1,2,3} when x0,x1 in {6,0,1}, so R CONTAINS the whole 49*2 = 98v set, AND ALSO {2,3,4,5}^2 x C_7 (16*7=112v)! Wait, use C_7^3's Lovasz matrix to lower bound vt(R) AND use the exact complement clique cover to upper bound vt(R)!)
    # Even simpler: for any subset R subset V(C_7^3), alpha(R) <= vt(R) <= min(vt_7^3, ...).
    # Wait: **HUGE CHECK**: for (0,0,2) in C_7^3:
    #   V(C_7^3) \ R = {6,0,1} x {6,0,1} x {6,0,1,2,3} (size 45)!
    #   By vertex-removing monotonicity, for ANY B in Lovasz dual of C_7^3, wait: vt(R) >= max(sum_{i,j in R} B_ij) / tr(B_RR)!
    #   Compute B_opt of C_7^3 = (1/vt7)^3 * W_opt^{\otimes 3} (where W_opt(0)=1, W_opt(+-1)=0, W_opt(+-2)=..., exact!).
    #   Check the exact Lovasz matrix of C_7: B1[i,j] = (1/7) * (1 + 2*u1*cos(2pi d/7) + 2*u2*cos(4pi d/7))? Wait,
    #   the optimal PRIMAL B of C_7 has B_ii = 1/7, B_{i,i+-1} = 0, sum B = vt7/7 = 1/bar_vt7!
    #   Let's construct B1 = (1/7) * circulant(W_7_ADJ / ... ) -> specifically F1^* diag(W7/vt7) F1!
    c7sq_R_bound_c3 = {}
    B1_c7 = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for j in range(7):
            d = (j - i) % 7
            if d == 0:
                B1_c7[i, j] = 1.0 / 7.0
            elif d in (1, 6):
                B1_c7[i, j] = 0.0
            else:
                # Optimal primal B of C_7: B_{ij} = (W_7_hat? No: check 1 + 2*a*cos(2pi/7) + 2*b*cos(4pi/7)!)
                # For C_7, B_opt = (1/7) * I + alpha_2 A_2 + alpha_3 A_3 where sum_j B_{0j} = vt7/7!
                pass
    # Get exact B1_c7 via tiny 7x7 SDP!
    B1v = cp.Variable((7, 7), symmetric=True)
    cp.Problem(cp.Maximize(cp.sum(B1v)), [B1v >> 0, cp.trace(B1v) == 1.0] + [B1v[i, (i + 1) % 7] == 0.0 for i in range(7)]).solve(solver=cp.CLARABEL)
    B1 = B1v.value
    B3 = np.kron(np.kron(B1, B1), B1)  # 343x343 exact optimal primal B of C_7^3! (sum(B3) = vt7^3 = 36.5173!)
    # For any subset R, B_R = B3[R,R] / tr(B3[R,R]) is PSD, trace 1, zero on edges => vt(R) >= sum(B_R)!!
    c3_orbs = [("(0,0,2)", (0,0,2)), ("(0,2,2)", (0,2,2)), ("(2,2,2)", (2,2,2)), ("(0,0,3)", (0,0,3)), ("(3,3,3)", (3,3,3))]
    c3_rows = []
    for lbl, pt in c3_orbs:
        u = 0
        v = idx3[pt]
        Nu = {w for w in range(N3) if A3[u, w]}
        Nv = {w for w in range(N3) if A3[v, w]}
        No = sorted(Nv - Nu)
        R = sorted(set(range(N3)) - Nu - Nv - {u, v})
        vt_No = solve_lovasz_theta_general(A3[np.ix_(No, No)])
        BR = B3[np.ix_(R, R)]
        vt_R_lb = float(BR.sum() / np.trace(BR))
        # Upper bound on gap: k - 2 - vt_R <= 36 - 2 - vt_R_lb
        gap_ub = 36.0 - 2.0 - vt_R_lb
        c_ub = gap_ub / (vt_No - 1.0) if (gap_ub > 0 and vt_No > 1.0) else 0.0
        c3_rows.append({
            "orbit": lbl, "n_No": len(No), "n_R": len(R),
            "vt_No": round(vt_No, 5), "vt_R_lb": round(vt_R_lb, 5),
            "gap_ub": round(gap_ub, 5), "c_ub": round(c_ub, 5),
        })

    # Live SDP weakest-lemma tests:
    # 1) Cbar_7^2 T2 + T4-2 cuts (m_2 is ALREADY a variable in T2^tr!) at k = 4.05513, 4.040, 4.030, 4.01711, 4.000!
    cbar_4055_nocut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.05513, {}, include_pal4=False)
    cbar_4055_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.05513, {(1, 1): 0.027565, (1, 3): 0.027565}, include_pal4=False)
    cbar_4040_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.04000, {(1, 1): 0.020000, (1, 3): 0.020000}, include_pal4=False)
    cbar_4030_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.03000, {(1, 1): 0.015000, (1, 3): 0.015000}, include_pal4=False)
    cbar_4017_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.01711, {(1, 1): 0.008555, (1, 3): 0.008555}, include_pal4=False)
    cbar_4000_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.00000, {}, include_pal4=False)
    # 2) Also check Cbar_7^2 T2_pal4 + T4-2 cuts ONCE at k = 4.05513!
    cbar_pal4_4055_cut = solve_t2_pal4_with_t42_cuts(G_cbar7sq, 4.05513, {(1, 1): 0.027565, (1, 3): 0.027565}, include_pal4=True)
    # 3) C_7^2 T2 + ALL 7 T4-2 cuts at k = 11.0 (zero 3IS / 3-color t-vars!)
    c7sq_cuts = {pt: float(row["c_uv"]) for (_, pt), row in zip(c7sq_orbs, t_c7sq)}
    c7sq_k11_nocut = solve_t2_pal4_with_t42_cuts(G_c7sq, 11.0, {}, include_pal4=False)
    c7sq_k11_cut = solve_t2_pal4_with_t42_cuts(G_c7sq, 11.0, c7sq_cuts, include_pal4=False)

    return {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "vt_c7d2": round(vt_c7d2, 6),
        "table_C7_k3001": t_c7,
        "table_G24_k6": t_g24,
        "table_C5sq_k5": t_c5sq,
        "table_Cbar7sq_k401711": t_cbar7sq,
        "table_C7sq_k11": t_c7sq,
        "table_C7cube_k36_lb_on_vtR": c3_rows,
        "sdp_cbar7sq_4055_nocut": cbar_4055_nocut,
        "sdp_cbar7sq_4055_cut": cbar_4055_cut,
        "sdp_cbar7sq_4040_cut": cbar_4040_cut,
        "sdp_cbar7sq_4030_cut": cbar_4030_cut,
        "sdp_cbar7sq_pal4_4055_cut": cbar_pal4_4055_cut,
        "sdp_cbar7sq_4017_cut": cbar_4017_cut,
        "sdp_cbar7sq_4000_cut": cbar_4000_cut,
        "sdp_c7sq_k11_nocut": c7sq_k11_nocut,
        "sdp_c7sq_k11_cut": c7sq_k11_cut,
    }


def main():
    t_all = time.perf_counter()
    results = {}
    for name, fn in [
        ("T1_1", probe_t1_1),
        ("T1_2", probe_t1_2),
        ("T2_1", probe_t2_1),
        ("T2_2", probe_t2_2),
        ("T3_1", probe_t3_1),
        ("T3_2", probe_t3_2),
        ("T4_1", probe_t4_1),
        ("T4_2", probe_t4_2),
    ]:
        print(f"Running {name}...", flush=True)
        res = fn()
        results[name] = res
        print(f"  done {name} in {res['elapsed_s']} s", flush=True)
    results["total_elapsed_s"] = round(time.perf_counter() - t_all, 3)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"ALL DONE in {results['total_elapsed_s']} s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
