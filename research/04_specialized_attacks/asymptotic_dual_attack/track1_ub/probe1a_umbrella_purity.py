#!/usr/bin/env python3
"""
Probe 1A: Exact Lovasz Umbrella Geometry, Bipartite Purity Spectrum of Extremal
Independent Sets (d=2..7), and Quantum-Marginal / Pure-Umbrella-State SDP Audit.

Outputs: track1_ub/probe1a_out.json
"""

import json
import math
import os
import time
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np

from w323_gate_harness import (
    SQRT5,
    VART_C7,
    VART_C7C,
    adj_complement,
    adj_cycle,
    lovasz_vartheta,
    strong_product,
)

OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track1_ub/probe1a_out.json"


def build_lovasz_umbrella(graph_name: str) -> Dict:
    """
    Construct the exact minimal-dimension optimal Lovasz orthonormal representation
    {|phi_u> in R^r} and unit handle |h> in R^r such that:
      - ||phi_u|| = 1 for all u
      - <phi_u | phi_v> = 0 for all NON-EDGES (u != v, A[u,v] == 0)
      - |<h | phi_u>|^2 = 1 / vartheta(G) for all u.

    Mathematical fact verified here:
      - For C_5:   r = 3 (exact 3D umbrella in R^3).
      - For C_7^c: r = 3 (exact 3D umbrella in R^3).
      - For C_7:   r = 5 (minimal rank of optimal Lovasz OR is 5; no OR exists in R^3).
    """
    if graph_name == "C_5":
        n = 5
        A = adj_cycle(5)
        vart = SQRT5
        # Gram matrix G = I + a * A_{C_5}, min eig at k=+-2 is 1 + 2a cos(4pi/5) = 0
        a = -1.0 / (2.0 * math.cos(4.0 * math.pi / 5.0))
        G = np.eye(n) + a * A.astype(float)
    elif graph_name == "C_7":
        n = 7
        A = adj_cycle(7)
        vart = VART_C7
        # Gram matrix G = I + a * A_{C_7}, min eig at k=+-3 is 1 + 2a cos(6pi/7) = 0
        a = -1.0 / (2.0 * math.cos(6.0 * math.pi / 7.0))
        G = np.eye(n) + a * A.astype(float)
    elif graph_name == "C_7^c":
        n = 7
        A = adj_complement(adj_cycle(7))
        vart = VART_C7C
        # Non-edges of C_7^c are edges of C_7 (dist +-1).
        # 3D umbrella: |phi_u> = (sin(th) cos(6pi u/7), sin(th) sin(6pi u/7), cos(th))
        cos2_th = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
        sin2_th = 1.0 - cos2_th
        G = np.zeros((n, n), dtype=float)
        for u in range(n):
            for v in range(n):
                G[u, v] = cos2_th + sin2_th * math.cos(6.0 * math.pi * (u - v) / 7.0)
    else:
        raise ValueError(f"Unknown graph: {graph_name}")

    # Eigendecomposition of G (sorted descending)
    eigvals, eigvecs = np.linalg.eigh(G)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]

    # Keep strictly positive eigenvalues
    pos = eigvals > 1e-12
    r = int(np.sum(pos))
    # Ensure first eigenvector is the constant DC vector (all positive)
    if eigvecs[0, 0] < 0:
        eigvecs[:, 0] = -eigvecs[:, 0]

    Phi = np.diag(np.sqrt(eigvals[pos])) @ eigvecs[:, pos].T  # shape (r, n)
    # Handle |h> = e_0 (DC mode)
    h = np.zeros(r, dtype=float)
    h[0] = 1.0

    # Verify all conditions to < 1e-13
    G_rec = Phi.T @ Phi
    diag_err = float(np.max(np.abs(np.diag(G_rec) - 1.0)))
    non_edge_mask = (A == 0) & (~np.eye(n, dtype=bool))
    non_edge_err = float(np.max(np.abs(G_rec[non_edge_mask])))
    overlaps = (h @ Phi) ** 2
    handle_err = float(np.max(np.abs(overlaps - 1.0 / vart)))

    assert diag_err < 1e-13, f"diag_err={diag_err}"
    assert non_edge_err < 1e-13, f"non_edge_err={non_edge_err}"
    assert handle_err < 1e-13, f"handle_err={handle_err}"

    # Compute exact G^{1/2} (n x n symmetric PSD)
    G_sqrt = eigvecs[:, pos] @ np.diag(np.sqrt(eigvals[pos])) @ eigvecs[:, pos].T

    return {
        "graph": graph_name,
        "n": n,
        "rank_r": r,
        "vartheta": vart,
        "eigvals": [float(x) for x in eigvals],
        "Phi": Phi,
        "h": h,
        "G": G,
        "G_sqrt": G_sqrt,
        "verify": {
            "max_norm_err": diag_err,
            "max_non_edge_inner_prod": non_edge_err,
            "max_handle_fidelity_err": handle_err,
        },
    }


def load_txt_witness(path: str) -> List[Tuple[int, ...]]:
    pts = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def verify_independent_set(pts: List[Tuple[int, ...]], moduli: List[int], complement_flags: List[bool]) -> None:
    """Verify pts is a valid independent set in the strong product of cycles/complements."""
    d = len(moduli)
    V = np.array(pts, dtype=np.int16)
    assert V.shape[1] == d
    # Check uniqueness
    assert len(set(pts)) == len(pts), "Duplicate vertices in witness!"
    # For large sets (n <= 4000), check in chunks to be fast and exact
    m = len(pts)
    chunk = 512
    for i0 in range(0, m, chunk):
        V1 = V[i0 : i0 + chunk]  # (c, d)
        # Compare against all V[i0:]
        V2 = V[i0:]
        adj = np.ones((len(V1), len(V2)), dtype=bool)
        for j in range(d):
            n_j = moduli[j]
            diff = np.abs(V1[:, None, j] - V2[None, :, j])
            dist = np.minimum(diff, n_j - diff)
            if not complement_flags[j]:
                # Cycle C_n: closed neighborhood is dist <= 1
                adj &= dist <= 1
            else:
                # Complement C_n^c: closed neighborhood is dist == 0 or dist >= 2
                adj &= (dist == 0) | (dist >= 2)
        # Zero out diagonal
        for k in range(len(V1)):
            adj[k, k] = False
        if np.any(adj):
            raise AssertionError(f"Witness is NOT an independent set! Found edge near chunk {i0}")


def apply_kron_power_left(G_half: np.ndarray, M: np.ndarray, d1: int) -> np.ndarray:
    r"""Compute (G_half^{\otimes d1}) @ M without forming the full Kronecker matrix."""
    n = G_half.shape[0]
    cols = M.shape[1]
    T = M.reshape([n] * d1 + [cols])
    for axis in range(d1):
        T = np.tensordot(G_half, T, axes=([1], [axis]))
        T = np.moveaxis(T, 0, axis)
    return T.reshape(n ** d1, cols)


def apply_kron_power_right(M: np.ndarray, G_half: np.ndarray, d2: int) -> np.ndarray:
    r"""Compute M @ (G_half^{\otimes d2}) without forming the full Kronecker matrix."""
    return apply_kron_power_left(G_half, M.T, d2).T


def compute_bipartite_purity(
    pts: List[Tuple[int, ...]],
    G1_half: np.ndarray,
    d1: int,
    G2_half: np.ndarray,
    d2: int,
    vart_prod: float,
    label: str,
) -> Dict:
    """
    Compute exact reduced density matrix spectrum spec(rho_S), purity P_2,
    effective rank R_eff, von Neumann entropy S_1, handle fidelity F_h,
    and excess purity gap P_2 - F_h^2 via SVD of G1^{1/2} M_I G2^{1/2}.
    """
    n1 = G1_half.shape[0]
    n2 = G2_half.shape[0]
    size = len(pts)
    M = np.zeros((n1 ** d1, n2 ** d2), dtype=np.float64)
    scale = 1.0 / math.sqrt(size)
    for p in pts:
        idx1 = 0
        for j in range(d1):
            idx1 = idx1 * n1 + p[j]
        idx2 = 0
        for j in range(d1, d1 + d2):
            idx2 = idx2 * n2 + p[j]
        M[idx1, idx2] += scale

    # Exact A = (G1_half^{\otimes d1}) M (G2_half^{\otimes d2})
    A = apply_kron_power_left(G1_half, M, d1)
    A = apply_kron_power_right(A, G2_half, d2)

    svals = np.linalg.svd(A, compute_uv=False)
    lams = svals ** 2
    lams = lams[lams > 1e-14]

    tr = float(np.sum(lams))
    assert abs(tr - 1.0) < 1e-11, f"{label}: tr(rho_S)={tr} != 1"

    p2 = float(np.sum(lams ** 2))
    r_eff = 1.0 / p2
    s1_nats = float(-np.sum(lams * np.log(lams)))
    s1_bits = s1_nats / math.log(2.0)
    f_h = size / vart_prod
    excess_gap = p2 - f_h ** 2

    return {
        "label": label,
        "size": size,
        "bipartition": f"{d1}+{d2}",
        "vartheta_prod": vart_prod,
        "handle_fidelity": f_h,
        "tr_rho_S": tr,
        "schmidt_rank": int(len(lams)),
        "lambda_max": float(lams[0]),
        "top10_spectrum": [float(x) for x in lams[:10]],
        "purity_P2": p2,
        "effective_rank_Reff": r_eff,
        "von_neumann_S1_nats": s1_nats,
        "von_neumann_S1_bits": s1_bits,
        "excess_purity_gap": excess_gap,
        "purity_over_Fh2": p2 / (f_h ** 2),
    }


def partial_transpose_expr(rho: cp.Expression, r1: int, r2: int) -> cp.Expression:
    """Partial transpose of (r1*r2) x (r1*r2) CVXPY expression on subsystem 2."""
    blocks = []
    for i in range(r1):
        row_blocks = []
        for j in range(r1):
            blk = rho[i * r2 : (i + 1) * r2, j * r2 : (j + 1) * r2]
            row_blocks.append(blk.T)
        blocks.append(row_blocks)
    return cp.bmat(blocks)


def solve_quantum_marginal_sdps() -> Dict:
    """
    Solve and compare Quantum-Marginal / Pure-Umbrella-State SDPs vs
    Lovasz vartheta, Schrijver vartheta', and Lasserre Las_2 on
    C_5, C_7^c, C_7, C_5^2, C_7^2.
    """
    umb_c5 = build_lovasz_umbrella("C_5")
    umb_c7 = build_lovasz_umbrella("C_7")
    umb_c7c = build_lovasz_umbrella("C_7^c")

    out = {}

    # Helper: Schrijver vartheta' (Las_1)
    def solve_vartheta_prime(A: np.ndarray) -> float:
        n = A.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        rows, cols = np.where(np.triu(A, k=1) == 1)
        cons = [X >> 0, X >= 0, cp.trace(X) == 1]
        if len(rows) > 0:
            cons.append(X[rows, cols] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        return float(prob.value)

    # Helper: Exact Las_2 for small graphs (n <= 10)
    def solve_las2_small(A: np.ndarray) -> float:
        n = A.shape[0]
        # Basis: {empty} U {i} U {i<j : non-edge (i,j)}
        basis = [()]
        for i in range(n):
            basis.append((i,))
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    basis.append((i, j))
        # Map every independent subset of size <= 4 to a scalar variable
        var_map = {}

        def is_indep(S: Tuple[int, ...]) -> bool:
            for a in range(len(S)):
                for b in range(a + 1, len(S)):
                    if A[S[a], S[b]] == 1:
                        return False
            return True

        m = len(basis)
        M = cp.Variable((m, m), symmetric=True)
        cons = [M >> 0, M[0, 0] == 1]
        # Enforce moment structure: M[I, J] depends only on I U J, and == 0 if I U J not indep
        canon_first = {}
        for a in range(m):
            for b in range(a, m):
                U = tuple(sorted(set(basis[a]) | set(basis[b])))
                if not is_indep(U):
                    cons.append(M[a, b] == 0)
                else:
                    if U not in canon_first:
                        canon_first[U] = (a, b)
                    else:
                        a0, b0 = canon_first[U]
                        cons.append(M[a, b] == M[a0, b0])
        obj = cp.sum([M[0, i + 1] for i in range(n)])
        prob = cp.Problem(cp.Maximize(obj), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        return float(prob.value)

    # 1. Single-copy graphs: C_5, C_7^c, C_7
    # Test 2-point Umbrella Projector SDP:
    #   max sum_x y_x
    #   s.t. M1 = [[1, y^T], [y, Y]] >> 0, Y >= 0, Y_{xx} = y_x, Y_{xy} = 0 on edges,
    #        Pi_1 = sum_x y_x |phi_x><phi_x| << I_r,
    #        Pi_2 = sum_{x,y} Y_{xy} (|phi_x><phi_x| \otimes |phi_y><phi_y|) << I_{r^2}
    for gname, umb, A, alpha in [
        ("C_5", umb_c5, adj_cycle(5), 2),
        ("C_7^c", umb_c7c, adj_complement(adj_cycle(7)), 2),
        ("C_7", umb_c7, adj_cycle(7), 3),
    ]:
        n = umb["n"]
        r = umb["rank_r"]
        Phi = umb["Phi"]  # (r, n)
        vart = umb["vartheta"]
        vp = solve_vartheta_prime(A)
        las2 = solve_las2_small(A)

        # Solve 2-point Umbrella Projector SDP
        y = cp.Variable(n, nonneg=True)
        Y = cp.Variable((n, n), symmetric=True)
        M1 = cp.bmat([[np.ones((1, 1)), cp.reshape(y, (1, n), order="C")], [cp.reshape(y, (n, 1), order="C"), Y]])
        cons = [M1 >> 0, Y >= 0, cp.diag(Y) == y]
        rows, cols = np.where(np.triu(A, k=1) == 1)
        if len(rows) > 0:
            cons.append(Y[rows, cols] == 0)

        # 1-site projector: Pi_1 = Phi @ diag(y) @ Phi^T << I_r
        Pi_1 = Phi @ cp.diag(y) @ Phi.T
        cons.append(Pi_1 << np.eye(r))

        # 2-site projector: Pi_2 = sum_{x,y} Y_{xy} (|phi_x><phi_x| \otimes |phi_y><phi_y|) << I_{r^2}
        # Precompute P_x = |phi_x><phi_x| (r x r)
        P_list = [np.outer(Phi[:, i], Phi[:, i]) for i in range(n)]
        Pi_2_terms = []
        for i in range(n):
            for j in range(n):
                if i == j or A[i, j] == 0:
                    Pi_2_terms.append(Y[i, j] * np.kron(P_list[i], P_list[j]))
        Pi_2 = cp.sum(Pi_2_terms)
        cons.append(Pi_2 << np.eye(r * r))

        prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        umb_proj2_val = float(prob.value)

        out[gname] = {
            "alpha": alpha,
            "vartheta": vart,
            "vartheta_prime": vp,
            "umbrella_proj2_sdp": umb_proj2_val,
            "las_2_exact": las2,
        }

    # 2. Product graphs: C_5^2 and C_7^2
    # Test:
    #  (a) Pure-Umbrella-State SDP WITHOUT PPT (equals vartheta / vartheta')
    #  (b) Pure-Umbrella-State SDP WITH PPT rho^{T_2} >> 0 (UNSOUND test!)
    #  (c) Sound 1-site/2-site Umbrella-Projector + Moment SDP (Pi_1 << I_{r^2} + M1 >> 0)
    for gname, umb, A1, alpha, las2_ref in [
        ("C_5^2", umb_c5, adj_cycle(5), 5, 5.0),
        ("C_7^2", umb_c7, adj_cycle(7), 10, 10.0086),
    ]:
        n1 = umb["n"]
        r1 = umb["rank_r"]
        A2 = strong_product(A1, A1)
        n = n1 * n1
        r = r1 * r1
        Phi2 = np.kron(umb["Phi"], umb["Phi"])  # (r, n)
        h2 = np.kron(umb["h"], umb["h"])  # (r,)
        vart2 = umb["vartheta"] ** 2
        vp2 = solve_vartheta_prime(A2)

        # (b) Pure-Umbrella-State SDP WITH PPT:
        # max vart^2 * <h2 | rho | h2>
        # s.t. rho = Phi2 Y Phi2^T, Y >> 0, Y >= 0, tr(Y) = 1, Y_{xy} = 0 on edges, rho^{T_2} >> 0
        Y = cp.Variable((n, n), symmetric=True)
        rows, cols = np.where(np.triu(A2, k=1) == 1)
        cons = [Y >> 0, Y >= 0, cp.trace(Y) == 1]
        if len(rows) > 0:
            cons.append(Y[rows, cols] == 0)
        rho = Phi2 @ Y @ Phi2.T
        rho_pt = partial_transpose_expr(rho, r1, r1)
        cons.append(rho_pt >> 0)
        obj = vart2 * cp.quad_form(h2, rho)  # linear in Y via h2^T rho h2
        # Rewrite linearly for speed: h2^T Phi2 Y Phi2^T h2 = (1/vart2) * sum(Y)
        prob_ppt = cp.Problem(cp.Maximize(cp.sum(Y)), cons)
        prob_ppt.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        ppt_val = float(prob_ppt.value)

        # (b2) Pure-Umbrella-State SDP WITH PPT (without Y >= 0, i.e. pure vartheta + PPT)
        Y_no_nn = cp.Variable((n, n), symmetric=True)
        cons_no_nn = [Y_no_nn >> 0, cp.trace(Y_no_nn) == 1]
        if len(rows) > 0:
            cons_no_nn.append(Y_no_nn[rows, cols] == 0)
        rho_no_nn = Phi2 @ Y_no_nn @ Phi2.T
        cons_no_nn.append(partial_transpose_expr(rho_no_nn, r1, r1) >> 0)
        prob_ppt_no_nn = cp.Problem(cp.Maximize(cp.sum(Y_no_nn)), cons_no_nn)
        prob_ppt_no_nn.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        ppt_no_nn_val = float(prob_ppt_no_nn.value)

        # (c) Sound Umbrella-Projector + Moment SDP (M1 >> 0, Y >= 0, Pi = Phi2 diag(y) Phi2^T << I)
        y = cp.Variable(n, nonneg=True)
        Ys = cp.Variable((n, n), symmetric=True)
        M1 = cp.bmat([[np.ones((1, 1)), cp.reshape(y, (1, n), order="C")], [cp.reshape(y, (n, 1), order="C"), Ys]])
        cons_s = [M1 >> 0, Ys >= 0, cp.diag(Ys) == y]
        if len(rows) > 0:
            cons_s.append(Ys[rows, cols] == 0)
        cons_s.append(Phi2 @ cp.diag(y) @ Phi2.T << np.eye(r))
        prob_s = cp.Problem(cp.Maximize(cp.sum(y)), cons_s)
        prob_s.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        sound_proj_val = float(prob_s.value)

        out[gname] = {
            "alpha": alpha,
            "vartheta": vart2,
            "vartheta_prime": vp2,
            "pure_umbrella_ppt_no_nn": ppt_no_nn_val,
            "pure_umbrella_ppt_with_nn": ppt_val,
            "ppt_sound": bool(ppt_no_nn_val >= alpha - 1e-5),
            "sound_umbrella_proj1_plus_M1": sound_proj_val,
            "las_2_reference": las2_ref,
        }

    return out


def main():
    t0 = time.time()
    print("=== Probe 1A: Exact Lovasz Umbrellas ===")
    umb_c5 = build_lovasz_umbrella("C_5")
    umb_c7 = build_lovasz_umbrella("C_7")
    umb_c7c = build_lovasz_umbrella("C_7^c")

    for u in (umb_c5, umb_c7c, umb_c7):
        print(
            f"  {u['graph']:<5}: n={u['n']}, minimal_rank_r={u['rank_r']}, "
            f"vartheta={u['vartheta']:.10f}, "
            f"errs={u['verify']}"
        )

    # Load certified witnesses
    w_c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    # C_5^3 (10): product I_5 x {0, 2}
    w_c5_3_prod = [(a, b, c) for (a, b) in w_c5_2 for c in (0, 2)]
    # C_7 x C_7^c (7): diagonal
    w_c7_c7c = [(x, x) for x in range(7)]
    # C_7^2 (10)
    w_c7_2 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    # C_7^3 (33)
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json") as f:
        j3 = json.load(f)
    w_c7_3 = [tuple(coord) for h, coord in j3["vertices"] if h in (0, 1)]
    w_c7_4 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    w_c7_5 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
    w_c7_6 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")
    w_c7_7 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")
    w_c7_7_chiral = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt"
    )

    print("\n=== Verifying all certified witnesses ===")
    verify_independent_set(w_c5_2, [5, 5], [False, False])
    verify_independent_set(w_c5_3_prod, [5, 5, 5], [False, False, False])
    verify_independent_set(w_c7_c7c, [7, 7], [False, True])
    verify_independent_set(w_c7_2, [7, 7], [False, False])
    verify_independent_set(w_c7_3, [7] * 3, [False] * 3)
    verify_independent_set(w_c7_4, [7] * 4, [False] * 4)
    verify_independent_set(w_c7_5, [7] * 5, [False] * 5)
    verify_independent_set(w_c7_6, [7] * 6, [False] * 6)
    verify_independent_set(w_c7_7, [7] * 7, [False] * 7)
    verify_independent_set(w_c7_7_chiral, [7] * 7, [False] * 7)
    print("  All 10 witnesses verified as exact independent sets!")

    print("\n=== Computing Exact Bipartite Purity Spectra ===")
    cases = [
        ("C_5^2 (5)", w_c5_2, umb_c5["G_sqrt"], 1, umb_c5["G_sqrt"], 1, SQRT5 ** 2),
        ("C_5^3 (10, prod)", w_c5_3_prod, umb_c5["G_sqrt"], 1, umb_c5["G_sqrt"], 2, SQRT5 ** 3),
        ("C_7 x C_7^c (7)", w_c7_c7c, umb_c7["G_sqrt"], 1, umb_c7c["G_sqrt"], 1, 7.0),
        ("C_7^2 (10)", w_c7_2, umb_c7["G_sqrt"], 1, umb_c7["G_sqrt"], 1, VART_C7 ** 2),
        ("C_7^3 (33)", w_c7_3, umb_c7["G_sqrt"], 1, umb_c7["G_sqrt"], 2, VART_C7 ** 3),
        ("C_7^4 (108)", w_c7_4, umb_c7["G_sqrt"], 2, umb_c7["G_sqrt"], 2, VART_C7 ** 4),
        ("C_7^5 (367)", w_c7_5, umb_c7["G_sqrt"], 2, umb_c7["G_sqrt"], 3, VART_C7 ** 5),
        ("C_7^6 (1109)", w_c7_6, umb_c7["G_sqrt"], 3, umb_c7["G_sqrt"], 3, VART_C7 ** 6),
        ("C_7^7 (3686)", w_c7_7, umb_c7["G_sqrt"], 3, umb_c7["G_sqrt"], 4, VART_C7 ** 7),
        ("C_7^7/Z_7 chiral (3426)", w_c7_7_chiral, umb_c7["G_sqrt"], 3, umb_c7["G_sqrt"], 4, VART_C7 ** 7),
    ]

    purity_results = []
    print(
        f"{'Witness':<24} {'|I|':>5} {'Split':>5} {'Rank':>5} {'F_h':>9} "
        f"{'P_2':>9} {'R_eff':>8} {'S_1(b)':>8} {'P_2-F_h^2':>10}"
    )
    for label, pts, g1, d1, g2, d2, vp in cases:
        res = compute_bipartite_purity(pts, g1, d1, g2, d2, vp, label)
        purity_results.append(res)
        print(
            f"{label:<24} {res['size']:>5} {res['bipartition']:>5} {res['schmidt_rank']:>5} "
            f"{res['handle_fidelity']:>9.6f} {res['purity_P2']:>9.6f} {res['effective_rank_Reff']:>8.3f} "
            f"{res['von_neumann_S1_bits']:>8.4f} {res['excess_purity_gap']:>10.6f}"
        )

    print("\n=== Solving Quantum-Marginal / Pure-Umbrella-State SDPs ===")
    sdp_results = solve_quantum_marginal_sdps()
    for gname, d in sdp_results.items():
        print(f"  {gname}: {json.dumps(d)}")

    out_data = {
        "umbrellas": {
            k: {
                "n": u["n"],
                "minimal_rank_r": u["rank_r"],
                "vartheta": u["vartheta"],
                "eigvals": u["eigvals"],
                "verify": u["verify"],
            }
            for k, u in [("C_5", umb_c5), ("C_7^c", umb_c7c), ("C_7", umb_c7)]
        },
        "c7_r3_impossibility": (
            "No orthonormal representation of C_7 exists in R^3: any 3-independent set {0,2,4} "
            "must form an ONB of R^3, forcing |phi_6>=+-|phi_0>, |phi_1>=+-|phi_2>, |phi_3>=+-|phi_4>, "
            "leaving |phi_5> orthogonal to all of R^3 (contradiction). Optimal Lovasz OR of C_7 has exact rank 5."
        ),
        "bipartite_purity": purity_results,
        "quantum_marginal_sdps": sdp_results,
        "elapsed_s": round(time.time() - t0, 3),
    }

    with open(OUT_PATH, "w") as f:
        json.dump(out_data, f, indent=2)
    print(f"\nSaved {OUT_PATH} in {out_data['elapsed_s']}s")


if __name__ == "__main__":
    main()
