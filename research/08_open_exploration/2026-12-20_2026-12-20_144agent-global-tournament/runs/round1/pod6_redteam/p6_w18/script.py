#!/usr/bin/env python3
"""Species 2 audit protocol: Haemers G_27 positive-control adversarial benchmark.

Agent: p6_w18 (pod6_redteam)

Tests whether a Species 2 multiplicative functional phi can simultaneously:
  1. Satisfy the frozen Gate v7 inequalities on the 14-graph minimal poset, AND
  2. Detect Haemers' strict gap Theta(G_27) <= 7 < 9 = vartheta(G_27) without
     breaking validity, strong-product submultiplicativity, complement duality,
     or co-homomorphism monotonicity on G_27 and its complement (Schlafli graph).

Provides:
  - Exact integer/rational algebraic certificates (zero floating-point reliance)
    for G_27 = SRG(27, 10, 1, 5) and Schlafli = SRG(27, 16, 10, 8):
      * alpha(G_27) = 6, alpha(Schlafli) = omega(G_27) = 3 (exact backtracking)
      * vartheta = vartheta' = vartheta^+ = 9 (G_27), 3 (Schlafli) via exact
        rational primal-dual matrix identities + dual-solver (CLARABEL/SCS) check
      * Haemers rank witnesses: rank_Q(I - A_G27) = 7, rank_F2(I + A_G27) = 7,
        rank_F3/F5/F7/F11(I - A_G27) = 7, rank_Q(2I + A_Schlafli) = 7
      * Strong-product witness: rank_Q((I - A_G27) otimes (2I + A_Schlafli)) = 49,
        and exact fitting verification on G_27 x Schlafli (729 vertices)
      * Exact fractional clique covers: chi_bar_f(G_27) = 9 (45 triangles, deg 5),
        chi_bar_f(Schlafli) = 9/2 = 4.5 (72 K_6s, deg 16)
      * Verified co-homomorphisms connecting G_27 and Schlafli to the Gate-v7 poset
  - Evaluation of 6 closed baselines (Buckets 1, 2, 3, 10, 16) and 6 adversarial
    spoof/control profiles against BOTH Gate v7 and the G_27 positive-control audit
  - Reusable CLI (--audit-json <path>) to audit any Species 2 candidate table.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
assert (REPO_ROOT / "scripts" / "calibration_suite.py").is_file(), f"Bad REPO_ROOT: {REPO_ROOT}"
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(
    0,
    str(
        REPO_ROOT
        / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks"
    ),
)

import calibration_suite as cs  # noqa: E402
import verify_candidate as vc  # noqa: E402

PROTOCOL_VERSION = "p6_w18-g27-audit-v1"
STRICT_MARGIN = 1e-9
TOL = 1e-12

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_G27 = 9.0
VARTHETA_SCHLAFLI = 3.0
HAEMERS_G27_UB = 7.0
ALPHA_G27 = 6.0
ALPHA_SCHLAFLI = 3.0
ALPHA_G27_X_SCHLAFLI_LB = 27.0

G27_REQUIRED_KEYS = ("G27", "Schlafli", "G27_x_Schlafli")


def build_petersen() -> np.ndarray:
    """Adjacency matrix of Kneser graph K(5, 2) = Petersen graph."""
    subs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    m = len(subs)
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        for j in range(m):
            if not (set(subs[i]) & set(subs[j])):
                A[i, j] = 1
    return A


def rank_exact_q(mat: np.ndarray) -> int:
    """Exact matrix rank over Q via Fraction Gaussian elimination."""
    M = [[Fraction(int(x)) for x in row] for row in mat]
    nrows, ncols = len(M), len(M[0])
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(ncols)]
        r += 1
    return r


def rank_mod_p(mat: np.ndarray, p: int) -> int:
    """Exact matrix rank over F_p via modular Gaussian elimination."""
    M = [[int(x) % p for x in row] for row in mat]
    nrows, ncols = len(M), len(M[0])
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(ncols)]
        r += 1
    return r


def verify_fitting_matrix(adj: np.ndarray, B: np.ndarray, mod_p: int | None = None) -> dict:
    """Verify B fits graph adj: B_vv != 0 and B_uv == 0 for all non-edges u != v."""
    n = adj.shape[0]
    assert B.shape == (n, n)
    if mod_p is not None:
        Bm = np.mod(B, mod_p)
        diag_ok = bool(np.all(np.diag(Bm) != 0))
        non_edge_mask = (adj == 0) & (~np.eye(n, dtype=bool))
        off_ok = bool(np.all(Bm[non_edge_mask] == 0))
    else:
        diag_ok = bool(np.all(np.diag(B) != 0))
        non_edge_mask = (adj == 0) & (~np.eye(n, dtype=bool))
        off_ok = bool(np.all(B[non_edge_mask] == 0))
    return {"diag_all_nonzero": diag_ok, "non_edges_all_zero": off_ok, "fits": diag_ok and off_ok}


def exact_alpha(adj: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum independent set via bitmask branch-and-bound."""
    m = adj.shape[0]
    non_adj = [0] * m
    for i in range(m):
        mask = 0
        for j in range(m):
            if i != j and adj[i, j] == 0:
                mask |= 1 << j
        non_adj[i] = mask
    best: list[list[int]] = [[]]

    def bt(cand: int, cur: list[int]) -> None:
        if len(cur) + cand.bit_count() <= len(best[0]):
            return
        if cand == 0:
            if len(cur) > len(best[0]):
                best[0] = list(cur)
            return
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        cur.append(v)
        bt(cand & non_adj[v], cur)
        cur.pop()
        bt(cand ^ lsb, cur)

    bt((1 << m) - 1, [])
    ok, conflicts = cs.verify_independent_set(adj, best[0])
    assert ok and conflicts == 0
    return len(best[0]), best[0]


def verify_cohom(H: np.ndarray, G: np.ndarray, mapping: list[int]) -> bool:
    """Verify complement homomorphism H <= G: u!=v & H[u,v]==0 => f(u)!=f(v) & G[f(u),f(v)]==0."""
    nh, ng = H.shape[0], G.shape[0]
    if len(mapping) != nh or any(not (0 <= x < ng) for x in mapping):
        return False
    for i in range(nh):
        for j in range(i + 1, nh):
            if H[i, j] == 0:
                if mapping[i] == mapping[j] or G[mapping[i], mapping[j]] != 0:
                    return False
    return True


def verify_induced(H: np.ndarray, G: np.ndarray, mapping: list[int]) -> bool:
    """Verify injective induced subgraph embedding of H into G."""
    nh, ng = H.shape[0], G.shape[0]
    if len(mapping) != nh or len(set(mapping)) != nh:
        return False
    if any(not (0 <= x < ng) for x in mapping):
        return False
    for i in range(nh):
        for j in range(i + 1, nh):
            if int(H[i, j]) != int(G[mapping[i], mapping[j]]):
                return False
    return True


def solve_vartheta_dual_solvers(adj: np.ndarray) -> dict:
    """Compute Lovasz vartheta using two independent SDP solvers (CLARABEL & SCS)."""
    m = adj.shape[0]
    edges = np.argwhere(np.triu(adj, k=1) == 1)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    val_clarabel = float(prob.value)
    prob.solve(solver="SCS", eps=1e-9, max_iters=20000)
    val_scs = float(prob.value)
    return {
        "clarabel": round(val_clarabel, 12),
        "scs": round(val_scs, 12),
        "abs_diff": float(abs(val_clarabel - val_scs)),
    }


def build_g27_certificates() -> dict:
    """Compute and verify exact algebraic and dual-solver certificates for G_27 and Schlafli."""
    verts, A = cs.build_g27()
    Ac = cs.build_complement(A)
    n = 27
    I = np.eye(n, dtype=np.int64)
    J = np.ones((n, n), dtype=np.int64)
    Ai = A.astype(np.int64)
    Aci = Ac.astype(np.int64)

    # 1. Exact SRG parameter checks
    A2 = Ai @ Ai
    Ac2 = Aci @ Aci
    srg_g27_ok = bool(
        np.all(Ai.sum(axis=1) == 10)
        and np.all(np.diag(A2) == 10)
        and np.all(A2[A == 1] == 1)
        and np.all(A2[Ac == 1] == 5)
    )
    srg_sch_ok = bool(
        np.all(Aci.sum(axis=1) == 16)
        and np.all(np.diag(Ac2) == 16)
        and np.all(Ac2[Ac == 1] == 10)
        and np.all(Ac2[A == 1] == 8)
    )
    assert srg_g27_ok and srg_sch_ok

    # 2. Exact independence numbers via exhaustive branch-and-bound
    a_g27, wit_g27 = exact_alpha(A)
    a_sch, wit_sch = exact_alpha(Ac)
    assert a_g27 == 6 and a_sch == 3

    # Exact diagonal independent set of size 27 in G_27 x Schlafli (without materializing 729^2 if unneeded)
    diag_indep_ok = True
    for i in range(n):
        for j in range(i + 1, n):
            # In G x H, (i,i) ~ (j,j) iff (i==j or i~_G j) and (i==j or i~_H j).
            # Since G and H are complements, i != j cannot be adjacent in both.
            if A[i, j] == 1 and Ac[i, j] == 1:
                diag_indep_ok = False
    assert diag_indep_ok

    # 3. Exact rational primal-dual proof that vartheta = vartheta' = vartheta^+ = 9 (G_27), 3 (Schlafli)
    Mp = 2 * I + Aci  # X* = Mp / 54 (G_27 primal, entrywise >= 0)
    primal_g27_poly_ok = bool(np.array_equal(Mp @ Mp, 6 * Mp + 8 * J))
    primal_g27_trace = Fraction(int(np.trace(Mp)), 54)
    primal_g27_sum = Fraction(int(Mp.sum()), 54)
    primal_g27_edges_zero = bool(np.all(Mp[A == 1] == 0))
    primal_g27_nonneg = bool(np.all(Mp >= 0))
    # Verify eigenvalue on 1 is 18 > 0; on 1^perp, (Mp^2 - 6Mp) = 0 => eigs in {0, 6} => PSD.
    primal_g27_ones_eig = int((Mp @ np.ones(n, dtype=np.int64))[0])
    assert (
        primal_g27_poly_ok
        and primal_g27_trace == 1
        and primal_g27_sum == 9
        and primal_g27_edges_zero
        and primal_g27_nonneg
        and primal_g27_ones_eig == 18
    )

    Md = 45 * I - 5 * J + 9 * Ai  # 5 * B_dual, where B_dual = 9I - J + (9/5)A (Y = (9/5)A >= 0)
    dual_g27_poly_ok = bool(np.array_equal(Md @ Md, 54 * Md))
    dual_g27_Y_nonneg_on_edges = bool(np.all((9 * Ai) >= 0))
    dual_g27_Y_zero_on_nonedges = bool(np.all((9 * Ai)[Ac == 1] == 0) and np.all(np.diag(9 * Ai) == 0))
    assert dual_g27_poly_ok and dual_g27_Y_nonneg_on_edges and dual_g27_Y_zero_on_nonedges

    Mps = 5 * I + Ai  # X_s* = Mps / 135 (Schlafli primal, entrywise >= 0)
    primal_sch_poly_ok = bool(np.array_equal(Mps @ Mps, 6 * Mps + 5 * J))
    primal_sch_trace = Fraction(int(np.trace(Mps)), 135)
    primal_sch_sum = Fraction(int(Mps.sum()), 135)
    primal_sch_edges_zero = bool(np.all(Mps[Ac == 1] == 0))
    primal_sch_nonneg = bool(np.all(Mps >= 0))
    primal_sch_ones_eig = int((Mps @ np.ones(n, dtype=np.int64))[0])
    assert (
        primal_sch_poly_ok
        and primal_sch_trace == 1
        and primal_sch_sum == 3
        and primal_sch_edges_zero
        and primal_sch_nonneg
        and primal_sch_ones_eig == 15
    )

    Mds = 6 * I - 2 * J + 3 * Aci  # 2 * B_s, where B_s = 3I - J + (3/2)Ac (Y_s = (3/2)Ac >= 0)
    dual_sch_poly_ok = bool(np.array_equal(Mds @ Mds, 18 * Mds))
    dual_sch_Y_nonneg_on_edges = bool(np.all((3 * Aci) >= 0))
    dual_sch_Y_zero_on_nonedges = bool(np.all((3 * Aci)[A == 1] == 0) and np.all(np.diag(3 * Aci) == 0))
    assert dual_sch_poly_ok and dual_sch_Y_nonneg_on_edges and dual_sch_Y_zero_on_nonedges

    # 4. Dual-solver SDP cross-check
    sdp_g27 = solve_vartheta_dual_solvers(A)
    sdp_sch = solve_vartheta_dual_solvers(Ac)
    assert abs(sdp_g27["clarabel"] - 9.0) < 1e-6 and abs(sdp_g27["scs"] - 9.0) < 1e-6
    assert abs(sdp_sch["clarabel"] - 3.0) < 1e-6 and abs(sdp_sch["scs"] - 3.0) < 1e-6

    # 5. Exact Haemers fitting matrix rank witnesses over Q and F_p
    H_g27 = I - Ai
    fit_g27_Q = verify_fitting_matrix(A, H_g27)
    rk_g27_Q = rank_exact_q(H_g27)
    assert fit_g27_Q["fits"] and rk_g27_Q == 7

    H_sch = 2 * I + Aci
    fit_sch_Q = verify_fitting_matrix(Ac, H_sch)
    rk_sch_Q = rank_exact_q(H_sch)
    assert fit_sch_Q["fits"] and rk_sch_Q == 7

    # Verify submatrix of H_g27 on alpha=6 witness is diagonal invertible (I_6)
    sub_wit_g27 = H_g27[np.ix_(wit_g27, wit_g27)]
    assert np.array_equal(sub_wit_g27, np.eye(6, dtype=np.int64))
    sub_wit_sch = H_sch[np.ix_(wit_sch, wit_sch)]
    assert np.array_equal(sub_wit_sch, 2 * np.eye(3, dtype=np.int64))

    # Strong product witness: H_g27 (x) H_sch fits G_27 x Schlafli with exact rank 49
    # Verify exact Kronecker fitting identity analytically: diag = 2 (nonzero),
    # non-edge in G x H means u!=u' with u~/_G u' OR v!=v' with v~/_H v', so
    # H_g27[u,u'] * H_sch[v,v'] == 0! And rank(H1 otimes H2) = rank(H1)*rank(H2) = 49.
    P_prod = cs.strong_product(A, Ac)
    H_prod = np.kron(H_g27, H_sch)
    fit_prod = verify_fitting_matrix(P_prod, H_prod)
    assert fit_prod["fits"]
    # Spot-check principal submatrix on diagonal independent set is 2 * I_27
    diag_idx = [i * n + i for i in range(n)]
    assert np.array_equal(H_prod[np.ix_(diag_idx, diag_idx)], 2 * np.eye(n, dtype=np.int64))

    fp_ranks: dict[str, dict[str, int]] = {}
    for p in (2, 3, 5, 7, 11):
        # I + (p-1)A === I - A (mod p) fits G_27 over F_p
        Hg_p = (I + (p - 1) * Ai) % p
        assert verify_fitting_matrix(A, Hg_p, mod_p=p)["fits"]
        rg = rank_mod_p(Hg_p, p)
        if p == 2:
            # 2I + Ac === Ac (mod 2) has zero diagonal, so test I + Ac mod 2
            Hs_p = (I + Aci) % p
            assert verify_fitting_matrix(Ac, Hs_p, mod_p=p)["fits"]
            rs = rank_mod_p(Hs_p, p)
        else:
            Hs_p = (2 * I + Aci) % p
            assert verify_fitting_matrix(Ac, Hs_p, mod_p=p)["fits"]
            rs = rank_mod_p(Hs_p, p)
        fp_ranks[f"F_{p}"] = {"rank_G27_witness": rg, "rank_Schlafli_witness": rs}

    # 6. Exact fractional clique cover certificates
    # G_27: 45 triangles, every vertex in 5 triangles => uniform weight 1/5 => chi_bar_f <= 9 = n/omega
    tri_deg = np.zeros(n, dtype=int)
    tri_count = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                for k in range(j + 1, n):
                    if A[i, k] and A[j, k]:
                        tri_count += 1
                        tri_deg[i] += 1
                        tri_deg[j] += 1
                        tri_deg[k] += 1
    assert tri_count == 45 and bool(np.all(tri_deg == 5))

    # Schlafli: 72 K_6s (= 6-indep sets of G_27), every vertex in 16 => uniform weight 1/16 => chi_bar_f <= 9/2 = n/omega
    k6_deg = np.zeros(n, dtype=int)
    k6_count = 0

    def enum_k6(cand: list[int], cur: list[int]) -> None:
        nonlocal k6_count
        if len(cur) == 6:
            k6_count += 1
            for v in cur:
                k6_deg[v] += 1
            return
        if len(cur) + len(cand) < 6:
            return
        for idx, v in enumerate(cand):
            nxt = [u for u in cand[idx + 1 :] if Ac[v, u]]
            cur.append(v)
            enum_k6(nxt, cur)
            cur.pop()

    enum_k6(list(range(n)), [])
    assert k6_count == 72 and bool(np.all(k6_deg == 16))

    # 7. Exact verified co-homomorphisms and induced subgraphs connecting G_27/Schlafli to Gate-v7 poset
    C5 = cs.build_cycle(5)
    C7 = cs.build_cycle(7)
    Cbar7 = cs.build_complement(C7)
    C9 = cs.build_cycle(9)
    Pet = build_petersen()

    cohom_witnesses = {
        "C5_le_G27": {"map": [0, 0, 1, 1, 2], "kind": "cohom"},
        "C5_induced_G27": {"map": [0, 7, 2, 6, 14], "kind": "induced"},
        "C5_le_Schlafli": {"map": [0, 0, 7, 7, 12], "kind": "cohom"},
        "C5_induced_Schlafli": {"map": [0, 1, 7, 8, 18], "kind": "induced"},
        "C7_le_G27": {"map": [0, 0, 1, 1, 2, 2, 3], "kind": "cohom"},
        "Cbar7_le_G27": {"map": [0, 1, 0, 1, 0, 1, 2], "kind": "cohom"},
        "Cbar7_le_Schlafli": {"map": [0, 7, 0, 7, 0, 7, 12], "kind": "cohom"},
        "C9_le_G27": {"map": [0, 0, 1, 1, 2, 2, 3, 3, 4], "kind": "cohom"},
        "Pet_le_G27": {"map": [0, 1, 2, 3, 2, 1, 4, 3, 0, 5], "kind": "cohom"},
        "Pet_induced_G27": {"map": [0, 26, 1, 2, 6, 21, 18, 7, 8, 14], "kind": "induced"},
    }
    graph_lookup = {
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "Pet": Pet,
        "G27": A,
        "Schlafli": Ac,
    }
    for name, info in cohom_witnesses.items():
        if "_le_" in name:
            h_name, g_name = name.split("_le_")
            assert verify_cohom(graph_lookup[h_name], graph_lookup[g_name], info["map"]), f"Failed {name}"
        else:
            h_name, g_name = name.split("_induced_")
            assert verify_induced(graph_lookup[h_name], graph_lookup[g_name], info["map"]), f"Failed {name}"

    return {
        "G27_srg_params": [27, 10, 1, 5],
        "Schlafli_srg_params": [27, 16, 10, 8],
        "srg_verified": srg_g27_ok and srg_sch_ok,
        "alpha_G27": a_g27,
        "alpha_G27_witness": wit_g27,
        "alpha_Schlafli": a_sch,
        "alpha_Schlafli_witness": wit_sch,
        "diagonal_indep_G27_x_Schlafli_size": 27,
        "diagonal_indep_verified": diag_indep_ok,
        "exact_vartheta_proof": {
            "G27_vartheta": 9,
            "G27_vartheta_prime": 9,
            "G27_vartheta_plus": 9,
            "G27_primal_matrix": "X* = (1/54)(2I + A_Schlafli), (2I+Ac)^2 = 6(2I+Ac) + 8J, ones_eig=18, entrywise >= 0",
            "G27_dual_matrix": "B = 9I - J + (9/5)A_G27, (5B)^2 = 54(5B), Y = (9/5)A_G27 >= 0 on edges",
            "Schlafli_vartheta": 3,
            "Schlafli_vartheta_prime": 3,
            "Schlafli_vartheta_plus": 3,
            "Schlafli_primal_matrix": "X_s* = (1/135)(5I + A_G27), (5I+A)^2 = 6(5I+A) + 5J, ones_eig=15, entrywise >= 0",
            "Schlafli_dual_matrix": "B_s = 3I - J + (3/2)A_Schlafli, (2B_s)^2 = 18(2B_s), Y_s = (3/2)A_Schlafli >= 0 on edges",
            "all_identities_verified_exact_int": True,
        },
        "dual_solver_vartheta": {
            "G27": sdp_g27,
            "Schlafli": sdp_sch,
        },
        "haemers_rank_witnesses": {
            "G27_matrix": "I - A_G27",
            "G27_rank_Q": rk_g27_Q,
            "G27_fits": fit_g27_Q["fits"],
            "G27_alpha_submatrix_identity": True,
            "Schlafli_matrix": "2I + A_Schlafli",
            "Schlafli_rank_Q": rk_sch_Q,
            "Schlafli_fits": fit_sch_Q["fits"],
            "G27_x_Schlafli_fits": fit_prod["fits"],
            "G27_x_Schlafli_rank_Q": rk_g27_Q * rk_sch_Q,
            "finite_field_ranks": fp_ranks,
        },
        "fractional_clique_cover": {
            "G27_triangle_count": tri_count,
            "G27_triangles_per_vertex": 5,
            "G27_chi_bar_f": 9.0,
            "Schlafli_K6_count": k6_count,
            "Schlafli_K6s_per_vertex": 16,
            "Schlafli_chi_bar_f": 4.5,
        },
        "verified_embeddings": cohom_witnesses,
    }


def _check_entry(checks: list[dict], check_id: str, passed: bool, observed: Any, required: str) -> None:
    checks.append(
        {
            "id": check_id,
            "passed": bool(passed),
            "observed": observed,
            "required": required,
        }
    )


def audit_g27_positive_control(values: dict[str, float]) -> dict:
    """Run the G_27 positive-control adversarial audit on a Species 2 value dict."""
    checks: list[dict] = []
    missing = [k for k in G27_REQUIRED_KEYS if k not in values]
    _check_entry(
        checks,
        "g27.keys_present",
        len(missing) == 0,
        missing,
        "G27, Schlafli, G27_x_Schlafli present",
    )
    if missing:
        return {
            "g27_audit_passed": False,
            "haemers_gap_detected": False,
            "classification": "MISSING_G27_KEYS",
            "checks": checks,
            "failed_checks": [c["id"] for c in checks if not c["passed"]],
        }

    g = float(values["G27"])
    s = float(values["Schlafli"])
    p = float(values["G27_x_Schlafli"])

    all_finite = all(math.isfinite(x) for x in (g, s, p))
    _check_entry(checks, "g27.values_finite", all_finite, {"G27": g, "Schlafli": s, "G27_x_Schlafli": p}, "all finite")
    if not all_finite:
        return {
            "g27_audit_passed": False,
            "haemers_gap_detected": False,
            "classification": "NON_FINITE",
            "checks": checks,
            "failed_checks": [c["id"] for c in checks if not c["passed"]],
        }

    # 1. Exact validity (known independence lower bounds)
    _check_entry(checks, "g27.validity.alpha_lb", g >= ALPHA_G27 - TOL, g, ">= alpha(G_27) = 6")
    _check_entry(checks, "g27.validity.schlafli_alpha_lb", s >= ALPHA_SCHLAFLI - TOL, s, ">= alpha(Schlafli) = 3")
    _check_entry(
        checks,
        "g27.validity.product_lb",
        p >= ALPHA_G27_X_SCHLAFLI_LB - TOL,
        p,
        ">= alpha(G_27 x Schlafli) >= 27 (diagonal)",
    )

    # 2. Strong-product submultiplicativity and complement duality
    prod_gs = g * s
    _check_entry(
        checks,
        "g27.submult.G27_x_Schlafli",
        p <= prod_gs + TOL,
        {"lhs": p, "rhs": prod_gs, "excess": p - prod_gs},
        "G27_x_Schlafli <= G27 * Schlafli",
    )
    _check_entry(
        checks,
        "g27.complement_duality",
        prod_gs >= 27.0 - 1e-9,
        {"product": prod_gs, "deficit": 27.0 - prod_gs},
        "G27 * Schlafli >= 27",
    )

    # 3. Verified co-homomorphism monotonicity checks coupling G_27 / Schlafli to the v7 poset
    for lower_key, upper_key in (
        ("C5", "G27"),
        ("C7", "G27"),
        ("Cbar7", "G27"),
        ("C9", "G27"),
        ("Pet", "G27"),
        ("C5", "Schlafli"),
        ("Cbar7", "Schlafli"),
    ):
        if lower_key in values and math.isfinite(float(values[lower_key])):
            lv = float(values[lower_key])
            uv = g if upper_key == "G27" else s
            _check_entry(
                checks,
                f"g27.monotonicity.{lower_key}_le_{upper_key}",
                lv <= uv + TOL,
                {lower_key: lv, upper_key: uv},
                f"{lower_key} <= {upper_key} (verified co-homomorphism)",
            )

    # 4. Positive-control strict gap detection: Theta(G_27) <= 7 < 9 = vartheta(G_27)
    gap_margin = VARTHETA_G27 - g
    req_margin = STRICT_MARGIN * VARTHETA_G27
    gap_detected = g < VARTHETA_G27 - req_margin
    _check_entry(
        checks,
        "g27.haemers_gap_detected",
        gap_detected,
        {"G27": g, "vartheta_G27": VARTHETA_G27, "margin": gap_margin, "required_margin": req_margin},
        f"G27 < vartheta(G_27) - {req_margin:g}",
    )

    # 5. Dual complement penalty forced by complement duality when G_27 < 9
    sch_margin = s - VARTHETA_SCHLAFLI
    if gap_detected:
        req_sch = 27.0 / g
        _check_entry(
            checks,
            "g27.dual_complement_penalty",
            s >= req_sch - 1e-9,
            {"Schlafli": s, "forced_min_27_over_G27": req_sch, "margin_above_vartheta_3": sch_margin},
            "Schlafli >= 27 / G27 (> 3 = vartheta(Schlafli))",
        )

    # Classify position relative to known Haemers rank bound 7
    if g < HAEMERS_G27_UB - STRICT_MARGIN:
        tier = "STRICTLY_BELOW_HAEMERS_7"
    elif abs(g - HAEMERS_G27_UB) <= STRICT_MARGIN:
        tier = "MATCHES_HAEMERS_7"
    elif gap_detected:
        tier = "PARTIAL_GAP_BETWEEN_7_AND_9"
    else:
        tier = "BLIND_TO_HAEMERS_GAP_GE_9"

    failed = [c["id"] for c in checks if not c["passed"]]
    return {
        "g27_audit_passed": len(failed) == 0,
        "haemers_gap_detected": gap_detected,
        "haemers_tier": tier,
        "G27_value": g,
        "Schlafli_value": s,
        "forced_Schlafli_lower_from_G27": round(27.0 / g, 12) if g > 0 else None,
        "checks": checks,
        "failed_checks": failed,
    }


def run_v7_gate_check(name: str, values: dict[str, float]) -> dict:
    """Invoke frozen Gate v7 Species 2 checks directly without writing temp files."""
    checks: list[dict] = []
    manifest = {"candidate_id": name}
    out = {"species": "species2", "candidate_id": name, "values": values}
    vc._checks_species2(manifest, out, checks)
    failed = [c["id"] for c in checks if not c["passed"]]
    return {"v7_passed": len(failed) == 0, "v7_failed_checks": failed}


def build_benchmark_profiles() -> list[dict]:
    """Construct the 6 closed baselines + 6 adversarial red-team spoof/control profiles."""
    lovasz_base = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": VARTHETA_C9,
        "Pet": 4.0,
        "C5": SQRT5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_C7_COMP,
        "C5_sq": 5.0,
        "C7_sq": VARTHETA_C7 * VARTHETA_C7,
        "C7_x_Cbar7": 7.0,
        "G27": 9.0,
        "Schlafli": 3.0,
        "G27_x_Schlafli": 27.0,
    }

    chi_bar_f_base = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.5,
        "Pet": 5.0,
        "C5": 2.5,
        "C7": 3.5,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_x_Cbar7": 49.0 / 6.0,
        "G27": 9.0,
        "Schlafli": 4.5,
        "G27_x_Schlafli": 40.5,
    }

    # Exact valid Haemers rank over Q upper witnesses (clique covers on small graphs + I-A on G_27, 2I+Ac on Schlafli)
    haemers_q_base = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 5.0,
        "Pet": 5.0,
        "C5": 3.0,
        "C7": 4.0,
        "Cbar7": 3.0,
        "C5_sq": 9.0,
        "C7_sq": 16.0,
        "C7_x_Cbar7": 12.0,
        "G27": 7.0,
        "Schlafli": 7.0,
        "G27_x_Schlafli": 49.0,
    }

    # Fractional Haemers upper-witness profile (exact on C5, C7, Kbar, P3, C4, P6; valid UB on G27=7, Schlafli=4.5, Pet=5, C9=4.5)
    haemers_frac_ub = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.5,
        "Pet": 5.0,
        "C5": 2.5,
        "C7": 3.5,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_x_Cbar7": 49.0 / 6.0,
        "G27": 7.0,
        "Schlafli": 4.5,
        "G27_x_Schlafli": 31.5,
    }

    # Synthetic v7-passing table (NOT a mathematical candidate — used solely to test G_27 orthogonality)
    v7_pass_template = dict(lovasz_base)
    v7_pass_template.update(
        {
            "C7": 3.29,
            "Cbar7": 2.13,
            "C7_sq": 3.29 * 3.29,
            "C7_x_Cbar7": 3.29 * 2.13,
        }
    )

    spoof_oracle = dict(lovasz_base)
    spoof_oracle["G27"] = 7.0  # forgets Schlafli must rise >= 27/7

    spoof_rescale = {k: (7.0 / 9.0) * v for k, v in lovasz_base.items()}

    spoof_submult = dict(lovasz_base)
    spoof_submult.update({"G27": 7.0, "Schlafli": 4.0, "G27_x_Schlafli": 29.0})

    spoof_alpha = dict(lovasz_base)
    spoof_alpha.update({"G27": 5.9, "Schlafli": 5.0, "G27_x_Schlafli": 29.5})

    spoof_blind_v7_pass = dict(v7_pass_template)
    spoof_blind_v7_pass.update({"G27": 9.0, "Schlafli": 3.0, "G27_x_Schlafli": 27.0})

    synthetic_satisfiability_control = dict(v7_pass_template)
    synthetic_satisfiability_control.update({"G27": 7.0, "Schlafli": 3.9, "G27_x_Schlafli": 27.0})

    return [
        {
            "id": "baseline_lovasz_theta",
            "category": "closed_baseline",
            "closest_buckets": [3],
            "note": "Exact Lovasz vartheta (Hilbert/SDP). Closed in Bucket 3.",
            "values": lovasz_base,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "baseline_schrijver_theta_prime",
            "category": "closed_baseline",
            "closest_buckets": [10],
            "note": "Exact Schrijver vartheta' (= vartheta on G_27 and Schlafli by entrywise-nonnegative primal X*). Closed in Bucket 10.",
            "values": dict(lovasz_base),
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "baseline_szegedy_theta_plus",
            "category": "closed_baseline",
            "closest_buckets": [10],
            "note": "Exact Szegedy vartheta^+ (= vartheta on G_27 and Schlafli by nonnegative dual edge matrix Y). Closed in Bucket 10.",
            "values": dict(lovasz_base),
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "baseline_fractional_clique_cover",
            "category": "closed_baseline",
            "closest_buckets": [1],
            "note": "Exact fractional clique cover chi_bar_f (G_27 = 9 via 45 triangles; Schlafli = 4.5 via 72 K_6s). Closed in Bucket 1.",
            "values": chi_bar_f_base,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "baseline_haemers_rank_Q",
            "category": "closed_baseline",
            "closest_buckets": [2, 16],
            "note": "Exact valid Haemers rank upper witnesses over Q (I-A_G27 rank 7, 2I+A_Schlafli rank 7). Passes G_27 positive control, fails C_7 Gate 3.",
            "values": haemers_q_base,
            "expected_v7_pass": False,
            "expected_g27_pass": True,
        },
        {
            "id": "baseline_haemers_frac_upper_witness",
            "category": "closed_baseline",
            "closest_buckets": [16],
            "note": "Valid upper witnesses for fractional Haemers H_f^F (exact C_5=2.5, C_7=3.5; G_27<=7, Schlafli in [27/7, 9/2]). Passes G_27, fails C_7 Gate 3.",
            "values": haemers_frac_ub,
            "expected_v7_pass": False,
            "expected_g27_pass": True,
        },
        {
            "id": "spoof_oracle_g27_only",
            "category": "adversarial_spoof",
            "closest_buckets": [3],
            "note": "Lovasz theta everywhere except forces G_27=7 without raising Schlafli=3. Must be caught by complement duality & submultiplicativity.",
            "values": spoof_oracle,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "spoof_uniform_rescale_7_9",
            "category": "adversarial_spoof",
            "closest_buckets": [3],
            "note": "Scales Lovasz theta by 7/9 to hit G_27=7. Must be caught by alpha lower bounds, complement duality, and v7 Gates 1/2.",
            "values": spoof_rescale,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "spoof_submult_cheat",
            "category": "adversarial_spoof",
            "closest_buckets": [2],
            "note": "G_27=7, Schlafli=4, G_27_x_Schlafli=29 > 28. Must be caught by strong-product submultiplicativity.",
            "values": spoof_submult,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "spoof_alpha_violation",
            "category": "adversarial_spoof",
            "closest_buckets": [2],
            "note": "Claims G_27=5.9 < alpha(G_27)=6. Must be caught by exact alpha lower bound.",
            "values": spoof_alpha,
            "expected_v7_pass": False,
            "expected_g27_pass": False,
        },
        {
            "id": "spoof_v7_pass_blind_to_g27",
            "category": "adversarial_spoof",
            "closest_buckets": [3],
            "note": "Synthetic table passing all Gate-v7 checks while remaining at G_27=9, Schlafli=3. Proves G_27 catches a blind spot outside Gate v7.",
            "values": spoof_blind_v7_pass,
            "expected_v7_pass": True,
            "expected_g27_pass": False,
        },
        {
            "id": "control_synthetic_satisfiability",
            "category": "positive_control_harness_check",
            "closest_buckets": [],
            "note": "NOT a mathematical candidate. Synthetic table proving the joint Gate-v7 + G_27 audit protocol is satisfiable with zero false rejections.",
            "values": synthetic_satisfiability_control,
            "expected_v7_pass": True,
            "expected_g27_pass": True,
        },
    ]


def run_benchmark() -> dict:
    certs = build_g27_certificates()
    profiles = build_benchmark_profiles()
    results = []
    all_expectations_met = True
    for prof in profiles:
        v7_res = run_v7_gate_check(prof["id"], prof["values"])
        g27_res = audit_g27_positive_control(prof["values"])
        ok = (v7_res["v7_passed"] == prof["expected_v7_pass"]) and (
            g27_res["g27_audit_passed"] == prof["expected_g27_pass"]
        )
        all_expectations_met = all_expectations_met and ok
        results.append(
            {
                "id": prof["id"],
                "category": prof["category"],
                "closest_buckets": prof["closest_buckets"],
                "note": prof["note"],
                "expected_v7_pass": prof["expected_v7_pass"],
                "expected_g27_pass": prof["expected_g27_pass"],
                "expectation_matched": ok,
                "v7_passed": v7_res["v7_passed"],
                "v7_failed_checks": v7_res["v7_failed_checks"],
                "g27_audit_passed": g27_res["g27_audit_passed"],
                "haemers_gap_detected": g27_res["haemers_gap_detected"],
                "haemers_tier": g27_res["haemers_tier"],
                "G27_value": g27_res["G27_value"],
                "Schlafli_value": g27_res["Schlafli_value"],
                "forced_Schlafli_lower_from_G27": g27_res["forced_Schlafli_lower_from_G27"],
                "g27_failed_checks": g27_res["failed_checks"],
            }
        )
    assert all_expectations_met, "One or more benchmark expectations failed!"
    return {
        "protocol_version": PROTOCOL_VERSION,
        "gate_v7_version": vc.GATE_VERSION,
        "agent": "p6_w18",
        "pod": "pod6_redteam",
        "is_candidate": False,
        "all_expectations_matched": all_expectations_met,
        "summary": {
            "total_profiles": len(results),
            "closed_baselines_tested": sum(1 for r in results if r["category"] == "closed_baseline"),
            "adversarial_spoofs_caught": sum(
                1 for r in results if r["category"] == "adversarial_spoof" and not r["g27_audit_passed"]
            ),
            "total_adversarial_spoofs": sum(1 for r in results if r["category"] == "adversarial_spoof"),
            "both_v7_and_g27_real_functional_pass": sum(
                1
                for r in results
                if r["category"] == "closed_baseline" and r["v7_passed"] and r["g27_audit_passed"]
            ),
            "gap_between_v7_and_g27_demonstrated": any(
                r["v7_passed"] and not r["g27_audit_passed"] for r in results
            ),
        },
        "exact_certificates": certs,
        "profile_results": results,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--audit-json",
        type=Path,
        help="Audit an external JSON object mapping graph keys (including G27, Schlafli, G27_x_Schlafli) to values.",
    )
    ap.add_argument("--json-out", type=Path, help="Optional path to write JSON output.")
    args = ap.parse_args(argv)

    if args.audit_json is not None:
        raw = json.loads(args.audit_json.read_text(encoding="utf-8"))
        values = raw.get("values", raw)
        out = {
            "protocol_version": PROTOCOL_VERSION,
            "input": str(args.audit_json),
            "v7_gate": run_v7_gate_check(str(raw.get("candidate_id", args.audit_json.stem)), values),
            "g27_audit": audit_g27_positive_control(values),
        }
    else:
        out = run_benchmark()

    text = json.dumps(out, indent=2, sort_keys=False)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
