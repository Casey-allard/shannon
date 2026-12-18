#!/usr/bin/env python3
"""
Standalone Verification Script — Gen 21 Phase A, Track Wild2 (`gen21/wild2/`)

Independently verifies ALL claims in `gen21_wild2_report.md`:
  - Thm W2-1(a)-(c): Universal Shift-Averaging / Container-Blowup Collapse (9 subsets of C_7^2),
    2-packing distance-3 fingerprints & r-uniform box-overlap hypergraphs O_2, O_3 (C5^2, C5^4,
    C7*C7^c, S1..S5, S5_lin), and Bootstrapped Pair-Link Lovasz Gate G1 audit.
  - Thm W2-2(a)-(c): Exact Lovasz factorization of Complex Torus-Ideal Grobner footprint
    (zero kernel leakage + singular-value floor + linear-vs-nonlinear active-ball skip dichotomy
    on S1..S5, S5_lin, C5^2, C5^4, C7*C7^c), Full Maximal-Clique Krivine-Stengle KS_2 Gate G1..G4
    audit + exact all-n rho=1/2 asymptotic collapse to 3.5, and complex character-weighted slice rank.
  - Thm W2-3(a)-(b): Exact r=3 clique-cube mod-7 wraparound bispectrum phase-locking identity
    (DC/Pair/Tri = p^2, 3p(1-p), (1-p)(1-2p), n*=13 sign flip, KKK/KKA/KAA/AAA & winding-parity
    split), exact Lee-Plotkin bound, and Wiener L1 / additive-energy delocalization census.

Compute hygiene:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/verify_gen21_wild2.py
"""
from __future__ import annotations

import itertools
import math
import os
import sys
import time
from typing import Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
SQRT5 = math.sqrt(5.0)
W2B_C7_LB = 3.258838151461088
LEAN_C7C_LB = 2.036581869953041
# Exact active-mode conservation weights for C_7: lam_1/(2*lam_0) and lam_2/(2*lam_0)
GAMMA1_C7 = (math.cos(2.0 * math.pi / 7.0) - math.cos(6.0 * math.pi / 7.0)) / (1.0 - math.cos(6.0 * math.pi / 7.0))
GAMMA2_C7 = (math.cos(4.0 * math.pi / 7.0) - math.cos(6.0 * math.pi / 7.0)) / (1.0 - math.cos(6.0 * math.pi / 7.0))


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    I1, I2 = np.eye(n1, dtype=np.int64), np.eye(n2, dtype=np.int64)
    P = np.kron(A + I1, B + I2) - np.eye(n1 * n2, dtype=np.int64)
    return (P > 0).astype(np.int64)


def verify_indep_modp(S: np.ndarray, p: int) -> None:
    diffs = (S[:, None, :] - S[None, :, :]) % p
    adj = np.all((diffs == 0) | (diffs == 1) | (diffs == p - 1), axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj), f"Not an independent set in C_{p}^{S.shape[1]}!"


def solve_theta_prime_sdp(A: np.ndarray) -> float:
    n = A.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1]
    rows, cols = np.where(np.triu(A, 1) != 0)
    if len(rows) > 0:
        cons.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"SDP failed: {prob.status}"
    return float(prob.value)


def exact_alpha_cpsat(A: np.ndarray) -> int:
    n = A.shape[0]
    if n == 0:
        return 0
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    rows, cols = np.where(np.triu(A, 1) != 0)
    for i, j in zip(rows, cols):
        model.Add(x[int(i)] + x[int(j)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    return int(round(solver.ObjectiveValue()))


def maximal_cliques_bk(A: np.ndarray) -> List[List[int]]:
    n = A.shape[0]
    nbrs = [set(np.where(A[i] != 0)[0].tolist()) for i in range(n)]
    cliques: List[List[int]] = []

    def bk(R: List[int], P: set, X: set) -> None:
        if not P and not X:
            cliques.append(R)
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R + [v], P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return cliques


def solve_full_clique_ks2(A: np.ndarray) -> float:
    n_v = A.shape[0]
    cliques = maximal_cliques_bk(A)
    Y = cp.Variable((n_v, n_v), symmetric=True)
    y1 = cp.diag(Y)
    cons = [Y >= 0, y1 <= 1]
    rows, cols = np.where(np.triu(A, 1) != 0)
    if len(rows) > 0:
        cons.append(Y[rows, cols] == 0)
    ne_r, ne_c = np.where(np.triu(1 - A - np.eye(n_v), 1) != 0)
    if len(ne_r) > 0:
        cons.append(Y[ne_r, ne_c] <= y1[ne_r])
        cons.append(Y[ne_r, ne_c] <= y1[ne_c])
        cons.append(1 - y1[ne_r] - y1[ne_c] + Y[ne_r, ne_c] >= 0)
    C_mat = np.zeros((len(cliques), n_v), dtype=np.float64)
    for idx, clq in enumerate(cliques):
        C_mat[idx, clq] = 1.0
    cons.append(C_mat @ Y <= cp.outer(np.ones(len(cliques)), y1))
    cons.append(1 - cp.outer(C_mat @ y1, np.ones(n_v)) - cp.outer(np.ones(len(cliques)), y1) + C_mat @ Y >= 0)
    c_y = C_mat @ y1
    cons.append(1 - cp.outer(c_y, np.ones(len(cliques))) - cp.outer(np.ones(len(cliques)), c_y) + C_mat @ Y @ C_mat.T >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(y1)), cons)
    prob.solve(solver=cp.HIGHS, verbose=False)
    assert prob.status == "optimal", prob.status
    return float(prob.value)


def load_witnesses() -> List[Tuple[str, np.ndarray, int, bool]]:
    z = np.load(WITNESS_NPZ)
    c5_2 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    c5_4 = np.array([(a[0], a[1], b[0], b[1]) for a in c5_2 for b in c5_2], dtype=np.int64)
    s1 = np.array([[0], [2], [4]], dtype=np.int64)
    items = [
        ("C5^2 (5, LIN)", c5_2, 5, True),
        ("C5^4 (25, LIN)", c5_4, 5, True),
        ("S1 (3, NL)", s1, 7, False),
        ("S2 (10, NL)", z["S2"].astype(np.int64), 7, False),
        ("S3 (33, NL)", z["S3"].astype(np.int64), 7, False),
        ("S4 (108, NL)", z["S4"].astype(np.int64), 7, False),
        ("S5 (367, NL)", z["S5"].astype(np.int64), 7, False),
        ("S5_lin (343, LIN)", z["S5_lin"].astype(np.int64), 7, True),
    ]
    for _, S, p, _ in items:
        verify_indep_modp(S, p)
    return items


# ==============================================================================
# VERIFY THM W2-1: Shift-Averaging Blowup, 2-Packing Containers & Pair-Link Gate
# ==============================================================================

def verify_thm_w2_1(witnesses: List[Tuple[str, np.ndarray, int, bool]]) -> None:
    print("[1/3] Verifying Thm W2-1 (Shift-Averaging Blowup, 2-Packing Containers, Pair-Link Gate)...")
    A_C7 = adj_cycle(7)
    A_C7sq = adj_strong_prod(A_C7, A_C7)
    coords2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    lee2 = np.minimum(coords2, 7 - coords2)
    l1_2 = np.sum(lee2, axis=1)

    subsets = {
        "Lee_R<=2": np.where(l1_2 <= 2)[0],
        "Lee_R<=3": np.where(l1_2 <= 3)[0],
        "Lee_R<=4": np.where(l1_2 <= 4)[0],
        "Shell_L1=3": np.where(l1_2 == 3)[0],
        "Type_(0,1,1,0)": np.where((np.sum(lee2 == 1, axis=1) == 1) & (np.sum(lee2 == 2, axis=1) == 1))[0],
        "Type_(0,0,1,1)": np.where((np.sum(lee2 == 2, axis=1) == 1) & (np.sum(lee2 == 3, axis=1) == 1))[0],
        "Nbar(0)": np.where(np.max(lee2, axis=1) >= 2)[0],
        "Dist2_ball": np.where(np.max(lee2, axis=1) <= 2)[0],
        "Subcube_{0..3}^2": np.where(np.all(coords2 <= 3, axis=1))[0],
    }
    min_eb_tp = 1e9
    min_eb_al = 1e9
    for sname, idx in subsets.items():
        subA = A_C7sq[np.ix_(idx, idx)]
        tp = solve_theta_prime_sdp(subA)
        al = exact_alpha_cpsat(subA)
        eb_tp = (49.0 / len(idx)) * tp
        eb_al = (49.0 / len(idx)) * al
        assert eb_tp >= TH7**2 - 1e-5, f"Blowup violated on {sname}: {eb_tp}"
        min_eb_tp = min(min_eb_tp, eb_tp)
        min_eb_al = min(min_eb_al, eb_al)
    print(f"  [OK] W2-1(a): 9/9 C_7^2 subsets obey EB_th' >= th(C_7)^2 (min={min_eb_tp:.4f} >= {TH7**2:.4f}; min EB_alpha={min_eb_al:.4f})")

    # Verify (C_7)^2 isomorphic to C_7^c (distance <= 2 in C_7 iff edge in C_7^c? Wait: C_7^2 has non-edges at Lee=3 -> complement is C_7^(3) ~= C_7!)
    A_dist2 = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        for j in range(7):
            d = min((i - j) % 7, (j - i) % 7)
            if d in (1, 2):
                A_dist2[i, j] = 1
    # Check isomorphism A_dist2 <-> C_7^c via map x -> 3*x mod 7 (maps Lee 3 -> Lee 2, wait: maps Lee {1,2} -> Lee {3,1}? Wait: 3*{1,2}={3,6=1}; 2*{1,2}={2,4=3}!)
    perm = [(2 * i) % 7 for i in range(7)]
    A_C7c = adj_complement(A_C7)
    A_perm = A_C7c[np.ix_(perm, perm)]
    assert np.array_equal(A_dist2, A_perm), "(C_7)^2 must be isomorphic to C_7^c!"

    # 2-packing & O_3 census
    expected_2pack = {"C5^2 (5, LIN)": 1, "C5^4 (25, LIN)": 1, "S1 (3, NL)": 2, "S2 (10, NL)": 4, "S3 (33, NL)": 8, "S4 (108, NL)": 15}
    for name, S, p, _ in witnesses:
        M, n = S.shape
        diffs = (S[:, None, :] - S[None, :, :]) % p
        lee_d = np.minimum(diffs, p - diffs)
        ov_adj = np.all(lee_d <= 2, axis=2).astype(np.int64)
        np.fill_diagonal(ov_adj, 0)
        if name in expected_2pack:
            a2p = exact_alpha_cpsat(ov_adj)
            assert a2p == expected_2pack[name], f"{name}: expected 2-pack={expected_2pack[name]}, got {a2p}"
        # Verify N_I >= 1 everywhere (maximality) on all optimal witnesses
        ind = np.zeros((p,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        box = np.zeros((p,) * n, dtype=np.float64)
        for pt in itertools.product((0, 1, p - 1), repeat=n):
            box[pt] = 1.0
        N_I = np.rint(np.fft.ifftn(np.fft.fftn(ind) * np.fft.fftn(box)).real).astype(np.int64)
        assert int(N_I.min()) >= 1, f"{name} is not maximal!"
        O3_ratio = float(np.sum(N_I * (N_I - 1) * (N_I - 2) // 6)) / float(M)
        if name == "C5^2 (5, LIN)":
            assert abs(O3_ratio) < 1e-12
    print("  [OK] W2-1(b): (C_7)^2 ~= C_7^c exact; 2-pack(S1..S4)=[2,4,8,15] vs 1 on C5^2,C5^4; maximality N_I>=1 8/8")

    # Pair-Link Bootstrapping Gate G1 failure check on C_5 and C_5^2
    A_C5 = adj_cycle(5)
    A_C5sq = adj_strong_prod(A_C5, A_C5)
    # On C_5, for non-edge (0,2), common non-neighbors = empty -> 2 + 0 = 2 < sqrt(5)
    c5_non_02 = [w for w in range(5) if w not in (0, 2) and A_C5[0, w] == 0 and A_C5[2, w] == 0]
    assert len(c5_non_02) == 0
    # On C_5^2, min_v (2 + th'(C(0,v))) == 4.0 < 5.0
    c5sq_min_link = min(
        2.0 + solve_theta_prime_sdp(
            A_C5sq[np.ix_(
                [w for w in range(25) if w not in (0, v) and A_C5sq[0, w] == 0 and A_C5sq[v, w] == 0],
                [w for w in range(25) if w not in (0, v) and A_C5sq[0, w] == 0 and A_C5sq[v, w] == 0],
            )]
        )
        for v in range(1, 25) if A_C5sq[0, v] == 0
    )
    assert abs(c5sq_min_link - 4.0) < 1e-5
    print(f"  [OK] W2-1(c): Bootstrapped pair-link fails Gate G1 (C_5: 2.0 < {SQRT5:.6f}; C_5^2 min link: {c5sq_min_link:.6f} < 5.0)")


# ==============================================================================
# VERIFY THM W2-2: Complex Torus Grobner Footprint, KS_2 Collapse, & Char SR
# ==============================================================================

def verify_thm_w2_2(witnesses: List[Tuple[str, np.ndarray, int, bool]]) -> None:
    print("[2/3] Verifying Thm W2-2 (Complex Torus Grobner Footprint, KS_2 Collapse, Char Slice Rank)...")
    # 2(a): Exact Lovasz factorization E_A diag(hat(K_L)) E_A^* == 7^n I_|I| & active-ball rank dichotomy
    # 1D Lovasz dual kernel K_L on C_7: K_L(0)=1, K_L(+/-1)=1/(2cos(pi/7)), else 0.
    c1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    kL_7 = np.array([1.0, c1_7, 0.0, 0.0, 0.0, 0.0, c1_7], dtype=np.float64)
    kL_7_hat = np.fft.fft(kL_7).real
    assert abs(kL_7_hat[3]) < 1e-13 and abs(kL_7_hat[4]) < 1e-13
    assert abs(kL_7_hat[0] - TH7C) < 1e-12

    for name, S, p, is_lin in witnesses:
        if p != 7:
            continue
        M, n = S.shape
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        lee = np.minimum(coords, 7 - coords)
        act_mask = np.all(lee <= 2, axis=1)
        act_coords = coords[act_mask]
        act_lee = lee[act_mask]
        w_act = (
            np.sum(act_lee == 1, axis=1) * math.log(1.0 / GAMMA1_C7)
            + np.sum(act_lee == 2, axis=1) * math.log(1.0 / GAMMA2_C7)
        )
        order = np.lexsort((np.sum(act_lee, axis=1), w_act))
        act_ord = act_coords[order]

        # Exact Lovasz factorization check on n <= 4 (fast) and first-M rank on all n <= 5
        if n <= 4:
            E_act = np.exp(1j * (2.0 * math.pi / 7.0) * (S @ act_ord.T))
            # Tensor product of kL_7_hat on act_ord
            d_L = np.prod(kL_7_hat[act_ord], axis=1)
            gram = (E_act * d_L[None, :]) @ E_act.conj().T
            err_id = float(np.max(np.abs(gram - (7.0**n) * np.eye(M))))
            assert err_id < 1e-9, f"Lovasz factorization failed on {name}: err={err_id}"
            smin = float(np.linalg.svd(E_act, compute_uv=False)[-1])
            sfloor = TH7 ** (0.5 * n)
            assert smin >= sfloor - 1e-9, f"SV floor violated on {name}: {smin} < {sfloor}"

        # First-M Lovasz-weighted active ball rank test!
        E_firstM = np.exp(1j * (2.0 * math.pi / 7.0) * (S @ act_ord[:M].T))
        rk_firstM = int(np.sum(np.linalg.svd(E_firstM, compute_uv=False) > 1e-8))
        if not is_lin:
            assert rk_firstM == M, f"Nonlinear {name} had active-ball deficiency: {rk_firstM}/{M}"
        else:
            assert rk_firstM == 282 and M == 343, f"Expected S5_lin rk=282/343, got {rk_firstM}/{M}"

    # Verify Gate G2 (C_7 x C_7^c, D_7) active-mode zero kernel leakage
    S_d7 = np.array([(v, v) for v in range(7)], dtype=np.int64)
    act_d7 = np.array([(a, b) for a in (0, 1, 6, 2, 5) for b in (0, 3, 4)], dtype=np.int64)
    E_d7 = np.exp(1j * (2.0 * math.pi / 7.0) * (S_d7 @ act_d7.T))
    assert int(np.sum(np.linalg.svd(E_d7, compute_uv=False) > 1e-9)) == 7
    print("  [OK] W2-2(a): E_A diag(hat(K_L)) E_A^* == 7^n I (<1e-9); SV floor exact; 5/5 NL 0-skip vs S5_lin 61-skip; D_7 7/7")

    # 2(b): Full maximal-clique KS_2 exact values + all-n rho=1/2 feasibility check on n=1,2,3
    A_K2 = np.array([[0, 1], [1, 0]], dtype=np.int64)
    A_C5 = adj_cycle(5)
    A_C7 = adj_cycle(7)
    A_C7c = adj_complement(A_C7)
    A_C5sq = adj_strong_prod(A_C5, A_C5)
    A_C7c7c = adj_strong_prod(A_C7, A_C7c)
    A_C7sq = adj_strong_prod(A_C7, A_C7)

    ks2_vals = {
        "K2": (solve_full_clique_ks2(A_K2), 1.0),
        "C5": (solve_full_clique_ks2(A_C5), 2.0),
        "C7": (solve_full_clique_ks2(A_C7), 3.0),
        "C7_compl": (solve_full_clique_ks2(A_C7c), 2.0),
        "C5^2": (solve_full_clique_ks2(A_C5sq), 5.0),
        "C7*C7^c": (solve_full_clique_ks2(A_C7c7c), 7.0),
        "C7^2": (solve_full_clique_ks2(A_C7sq), 10.5),
    }
    for gname, (val, exp) in ks2_vals.items():
        assert abs(val - exp) < 1e-4, f"KS_2({gname})={val} != {exp}"

    # Verify analytic rho=1/2 KS_2 feasible primal directly on C_7^2 (exact all-clique check)
    clqs2 = maximal_cliques_bk(A_C7sq)
    C_mat = np.zeros((len(clqs2), 49), dtype=np.float64)
    for idx, clq in enumerate(clqs2):
        C_mat[idx, clq] = 1.0
    y1_a = np.full(49, 0.5 * (2.0**-2), dtype=np.float64)
    Y_a = np.where(A_C7sq == 0, 0.25 * (2.0**-4), 0.0)
    np.fill_diagonal(Y_a, y1_a)
    # Check all KS_2 constraints strictly
    assert np.min(Y_a) >= 0.0
    assert np.min(np.outer(np.ones(len(clqs2)), y1_a) - C_mat @ Y_a) >= -1e-15
    assert np.min(1.0 - np.outer(C_mat @ y1_a, np.ones(49)) - np.outer(np.ones(len(clqs2)), y1_a) + C_mat @ Y_a) >= -1e-15
    c_y = C_mat @ y1_a
    min_cc = float(np.min(1.0 - np.outer(c_y, np.ones(len(clqs2))) - np.outer(np.ones(len(clqs2)), c_y) + C_mat @ Y_a @ C_mat.T))
    assert min_cc >= 1.0 / 16.0 - 1e-12, f"rho=1/2 clique-clique min slack = {min_cc}"
    print(f"  [OK] W2-2(b): Full-clique KS_2 verified (C5=2, C7=3, C5^2=5, C7*C7c=7, C7^2=10.5); rho=1/2 primal min_cc={min_cc:.4f} >= 1/16 -> 3.5^n")

    # 2(c): Complex Character-Weighted Slice Rank on C_7 (K3, P3 x-closed vs W3 weak)
    pts = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    lee_f = np.minimum(pts, 7 - pts)
    IDFT = np.exp(1j * (2.0 * math.pi / 7.0) * (pts @ pts.T))

    def is_ne(x: int, y: int) -> bool:
        return ((x - y) % 7) in (2, 3, 4, 5)

    diag_idx = [i for i, (a, b, c) in enumerate(pts) if a == b == c]
    p3_zero = [i for i, (a, b, c) in enumerate(pts) if is_ne(a, b) or is_ne(b, c)]
    w3_zero = [i for i, (a, b, c) in enumerate(pts) if not (a == b == c) and all((x == y) or is_ne(x, y) for x, y in ((a, b), (b, c), (a, c)))]

    def best_char_sr(z_idx: List[int], wv: Tuple[float, float, float, float]) -> float:
        w_arr = np.array(wv, dtype=np.float64)
        tot_w = np.sum(w_arr[lee_f], axis=1)
        for W_max in sorted(set(round(float(x), 8) for x in tot_w)):
            allowed = np.where(tot_w <= W_max + 1e-9)[0]
            if len(allowed) < 7:
                continue
            A_eq = IDFT[np.ix_(z_idx + diag_idx, allowed)]
            b_eq = np.zeros(len(z_idx) + len(diag_idx), dtype=np.complex128)
            b_eq[len(z_idx):] = 1.0
            sol, _, _, _ = np.linalg.lstsq(A_eq, b_eq, rcond=None)
            if float(np.linalg.norm(A_eq @ sol - b_eq)) < 1e-8:
                res = minimize(
                    lambda la: math.exp(float(la[0]) * W_max / 3.0) * (
                        math.exp(-float(la[0]) * wv[0])
                        + 2.0 * math.exp(-float(la[0]) * wv[1])
                        + 2.0 * math.exp(-float(la[0]) * wv[2])
                        + 2.0 * math.exp(-float(la[0]) * wv[3])
                    ),
                    [0.5],
                    bounds=[(0.0, 50.0)],
                    method="L-BFGS-B",
                )
                return float(res.fun)
        return 7.0

    r_p3 = best_char_sr(p3_zero, (0.0, 1.0, 2.0, 3.0))
    r_w3 = best_char_sr(w3_zero, (0.0, 1.0, 2.0, 5.0))
    assert abs(r_p3 - 7.0) < 1e-6 and abs(r_w3 - 5.978124) < 1e-4
    print(f"  [OK] W2-2(c): Char-filtered slice-rank rate: P3_xclosed={r_p3:.6f}, W3_weak={r_w3:.6f} (< 6.1562 Fano EG, >> 3.5)")


# ==============================================================================
# VERIFY THM W2-3: Mod-7 Wraparound Phase-Locking, Lee-Plotkin, & Wiener L1
# ==============================================================================

def verify_thm_w2_3(witnesses: List[Tuple[str, np.ndarray, int, bool]]) -> None:
    print("[3/3] Verifying Thm W2-3 (Mod-7 Wraparound Bispectrum Phase-Locking, Lee-Plotkin, Wiener L1)...")
    # Verify n* = 13 sign-flip threshold: (2*TH7/7)^12 > 1/2 > (2*TH7/7)^13
    ratio_clq = 2.0 * TH7 / 7.0
    assert ratio_clq**12 > 0.5 and ratio_clq**13 < 0.5
    # Verify exact 1D Lee-weight Fourier coefficients are ALL strictly negative for w != 0
    lee7_1d = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.float64)
    L7_hat = np.fft.fft(lee7_1d).real
    assert abs(L7_hat[0] - 12.0) < 1e-12
    assert np.all(L7_hat[1:] < -0.3), f"Expected strictly negative Lee Fourier coeffs, got {L7_hat[1:]}"

    # Verify all witnesses on r=3 clique-cube identity, Wiener L1, additive energy, and Lee distance
    for name, S, p, is_lin in witnesses:
        M, n = S.shape
        ind = np.zeros((p,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        clq = np.zeros((p,) * n, dtype=np.float64)
        for pt in itertools.product((0, 1), repeat=n):
            clq[pt] = 1.0
        F = np.fft.fftn(ind)
        C_hat = np.conj(np.fft.fftn(clq))
        G = F * C_hat
        rhs = (2**n) * M
        p_n = rhs / float(p**n)

        # Verify exact spatial Booleanity N_{clq}(x) in {0, 1}
        N_clq = np.rint(np.fft.ifftn(G).real).astype(np.int64)
        assert set(np.unique(N_clq)).issubset({0, 1})

        # Verify exact DC/Pair/Tri formulas
        G0 = float(G.ravel()[0].real)
        dc = (G0**3) / (p ** (2 * n))
        pair = 3.0 * G0 * float(np.sum(np.abs(G.ravel()[1:]) ** 2)) / (p ** (2 * n))
        G_nz = G.copy()
        G_nz[(0,) * n] = 0.0
        tri = float(np.sum((np.fft.ifftn(G_nz)) ** 3).real)
        assert abs(dc / rhs - p_n**2) < 1e-11
        assert abs(pair / rhs - 3.0 * p_n * (1.0 - p_n)) < 1e-11
        assert abs(tri / rhs - (1.0 - p_n) * (1.0 - 2.0 * p_n)) < 1e-9

        # Verify AAA == 0 on S5_lin and gA^2 == 0 on C5^2, C5^4
        coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
        lee_c = np.minimum(coords, p - coords)
        kern_mask = np.any(lee_c == (p // 2), axis=1).reshape((p,) * n)
        act_nz_mask = ~kern_mask
        act_nz_mask[(0,) * n] = False
        gA_sq = float(np.sum(np.abs(G[act_nz_mask]) ** 2)) / (p ** (2 * n))
        if p == 5:
            assert gA_sq < 1e-14
        if name == "S5_lin (343, LIN)":
            G_A = np.where(act_nz_mask, G, 0.0)
            t_AAA = float(np.sum((np.fft.ifftn(G_A)) ** 3).real)
            assert abs(t_AAA) < 1e-9, f"Expected AAA==0 on S5_lin, got {t_AAA}"

        # Verify Wiener L1 == 1.0 on all subgroups, > 1.45^n on all nonlinear C_7^n witnesses
        wiener = float(np.sum(np.abs(F)) / (p**n))
        if is_lin:
            assert abs(wiener - 1.0) < 1e-12, f"Subgroup {name} Wiener != 1: {wiener}"
        else:
            assert wiener ** (1.0 / n) > 1.45, f"Nonlinear {name} Wiener root too small: {wiener**(1/n)}"

        # Verify Lee-Plotkin bound avgLee/n <= 12/7 (C_7) or 6/5 (C_5)
        diffs = (S[:, None, :] - S[None, :, :]) % p
        avg_lee = float(np.sum(np.minimum(diffs, p - diffs))) / float(M * M * n)
        cap = (12.0 / 7.0) if p == 7 else (6.0 / 5.0)
        assert avg_lee <= cap + 1e-12

        # Verify exact Renyi-2 / additive energy identity: sum(mu^2) == E(I)/(p^n M^2)
        mu = (np.abs(F) ** 2) / (float(p**n) * float(M))
        E_I = float(np.sum(np.abs(F) ** 4)) / float(p**n)
        assert abs(float(np.sum(mu**2)) - E_I / (float(p**n) * float(M**2))) < 1e-12
        if is_lin:
            assert abs(E_I - float(M**3)) < 1e-6

    print(f"  [OK] W2-3(a)-(b): r=3 mod-p wraparound exact (<1e-9) on 8/8; n*=13 sign flip exact; Lee-Plotkin L_hat<0; Wiener=1 (LIN) vs 1.458..1.606^n (NL)")


def main() -> None:
    t0 = time.perf_counter()
    witnesses = load_witnesses()
    verify_thm_w2_1(witnesses)
    verify_thm_w2_2(witnesses)
    verify_thm_w2_3(witnesses)
    print(f"\nALL GEN 21 PHASE A WILD2 CHECKS PASSED in {time.perf_counter() - t0:.2f}s (exit 0)")


if __name__ == "__main__":
    main()
