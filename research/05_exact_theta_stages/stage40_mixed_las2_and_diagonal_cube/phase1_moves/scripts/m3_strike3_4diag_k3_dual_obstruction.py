r"""Stage 40 Move 3 - Strike 3.3:
Exact 4-Diagonal Spoke Exclusivity Audit, Combinatorial Diagonal- vs. Axis-Slab Capacities
(alpha & Lovasz theta), 2-Point Schrijver theta' + Exact Slab Integrality Cuts, and
Exact B_3-Block-Diagonal 3-Point (S_3-3pt) SDP on C_7^3 and C_5^3 (Gate G1).

Outputs JSON receipt: m3_strike3_4diag_k3_dual_obstruction.json
"""

from __future__ import annotations

import itertools
import json
import math
import pathlib
import time
from typing import Any

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "m3_strike3_4diag_k3_dual_obstruction.json"

EPS4 = np.array(
    [
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [-1, 1, 1],
    ],
    dtype=np.int16,
)


def build_B3_group() -> list[np.ndarray]:
    """Return all 48 signed permutation matrices of B_3 = ({+-1}^3 rtimes S_3)."""
    mats = []
    for perm in itertools.permutations(range(3)):
        P = np.zeros((3, 3), dtype=np.int16)
        for i, p in enumerate(perm):
            P[i, p] = 1
        for signs in itertools.product([-1, 1], repeat=3):
            S = np.diag(np.array(signs, dtype=np.int16))
            mats.append(S @ P)
    assert len(mats) == 48
    return mats


def cyclic_dist(a: np.ndarray, q: int) -> np.ndarray:
    a = np.mod(a, q)
    return np.minimum(a, q - a)


def verify_4diag_spoke_exclusivity(q: int) -> dict[str, Any]:
    """Exhaustively audit Phi_4 edge vs non-edge cyclic-distance multisets & spoke exclusivity on C_q^3."""
    coords = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)
    nz = coords[np.any(coords != 0, axis=1)]
    cd = cyclic_dist(nz, q)
    is_edge = np.all(cd <= 1, axis=1)

    phi4 = (nz @ EPS4.T) % q
    phi4_d = cyclic_dist(phi4, q)  # (q^3 - 1, 4)
    max_d = (q - 1) // 2

    edge_multisets: dict[str, int] = {}
    nonedge_multisets: dict[str, int] = {}
    max_spokes_on_edge = 0
    edge_spoke_count_hist: dict[int, int] = {}

    for i in range(len(nz)):
        ms = tuple(sorted(phi4_d[i].tolist(), reverse=True))
        key = str(ms)
        if is_edge[i]:
            edge_multisets[key] = edge_multisets.get(key, 0) + 1
            n_spokes = int(np.sum(phi4_d[i] == max_d))
            max_spokes_on_edge = max(max_spokes_on_edge, n_spokes)
            edge_spoke_count_hist[n_spokes] = edge_spoke_count_hist.get(n_spokes, 0) + 1
        else:
            nonedge_multisets[key] = nonedge_multisets.get(key, 0) + 1

    # Check exact tight-frame Parseval sum_a <eps_a, u>^2 = 4 ||u||_2^2 on {-1,0,1}^3
    signed_edges = np.array(list(itertools.product([-1, 0, 1], repeat=3)), dtype=np.int16)
    signed_edges = signed_edges[np.any(signed_edges != 0, axis=1)]
    lhs = np.sum((signed_edges @ EPS4.T) ** 2, axis=1)
    rhs = 4 * np.sum(signed_edges**2, axis=1)
    assert np.array_equal(lhs, rhs), "Tight frame identity failed!"

    overlap_multisets = sorted(set(edge_multisets.keys()) & set(nonedge_multisets.keys()))
    return {
        "q": q,
        "n_edges_of_0": int(np.sum(is_edge)),
        "n_nonedges_of_0": int(np.sum(~is_edge)),
        "max_dist_half_q": max_d,
        "max_diagonals_at_max_dist_on_edge": int(max_spokes_on_edge),
        "edge_spoke_count_hist": edge_spoke_count_hist,
        "edge_phi4_multisets": edge_multisets,
        "nonedge_phi4_multisets": nonedge_multisets,
        "edge_nonedge_multiset_collisions": overlap_multisets,
        "tight_frame_parseval_exact": True,
    }


def solve_induced_alpha_and_theta(pts: np.ndarray, q: int, compute_theta: bool = True) -> dict[str, Any]:
    """Compute exact alpha(H) via CP-SAT and exact Lovasz theta(H) via SDP + eigvalsh certification."""
    m = len(pts)
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    cd = np.minimum(diff, q - diff)
    adj = np.all(cd <= 1, axis=-1)
    np.fill_diagonal(adj, False)

    # Exact alpha(H) via CP-SAT (add cliques or edges; for m <= 196, edges + triangles is fast)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(m)]
    # Cover edges greedily by maximal cliques or pairs
    edges = np.argwhere(np.triu(adj, 1))
    # Build clique cover from 2x2x2 boxes restricted to pts for speed!
    p3 = np.array([q * q, q, 1], dtype=np.int64)
    pt_to_local = {int(c): i for i, c in enumerate((pts.astype(np.int64) @ p3).tolist())}
    shifts = np.array(list(itertools.product([0, 1], repeat=3)), dtype=np.int16)
    seen_cliques: set[tuple[int, ...]] = set()
    covered_edges: set[tuple[int, int]] = set()
    all_coords = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)
    for base in all_coords:
        box = (base[None, :] + shifts) % q
        codes = (box.astype(np.int64) @ p3).tolist()
        clq = sorted(pt_to_local[c] for c in codes if c in pt_to_local)
        if len(clq) >= 2:
            t_clq = tuple(clq)
            if t_clq not in seen_cliques:
                seen_cliques.add(t_clq)
                model.Add(sum(x[i] for i in clq) <= 1)
                for a_i in range(len(clq)):
                    for b_i in range(a_i + 1, len(clq)):
                        covered_edges.add((clq[a_i], clq[b_i]))
    # Ensure 100% of edges are covered
    for u, v in edges:
        if (int(u), int(v)) not in covered_edges:
            model.Add(x[int(u)] + x[int(v)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 2
    solver.parameters.max_time_in_seconds = 60.0
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, f"CP-SAT not optimal: {status}"
    alpha_val = int(round(solver.ObjectiveValue()))
    # Independently verify witness
    sel = [i for i in range(m) if solver.Value(x[i]) == 1]
    assert len(sel) == alpha_val
    for a_i in range(len(sel)):
        for b_i in range(a_i + 1, len(sel)):
            assert not adj[sel[a_i], sel[b_i]]

    out: dict[str, Any] = {
        "n_vertices": m,
        "n_edges": int(len(edges)),
        "alpha_exact": alpha_val,
        "cyclic_bound_q3_over_m_times_alpha": float((q**3) * alpha_val / m),
    }

    if compute_theta and m <= 150:
        # Lovasz theta dual: min t s.t. t*I - Z >= 0 (Wait: min lambda_max(J + W) where W_ij = 0 on non-edges & diag)
        # Equivalently: min t s.t. t*I - (J + W) >> 0, W supported on edges!
        # Let's solve dual directly and verify via eigvalsh!
        t_var = cp.Variable()
        # Only need variables on edges (and symmetric)
        n_e = len(edges)
        w_vec = cp.Variable(n_e)
        # Build sparse symmetric matrix via index list
        # Actually for m <= 147, dense symmetric matrix M with M[i,j] == 1 for non-edges & diag is super clean!
        M = cp.Variable((m, m), symmetric=True)
        non_adj = ~adj  # includes diagonal
        cons = [M[non_adj] == 1.0, t_var * np.eye(m) - M >> 0]
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=500)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        M_val = 0.5 * (M.value + M.value.T)
        # Project exactly onto non-edge=1 constraint so bound is 100% certified!
        M_cert = M_val.copy()
        M_cert[non_adj] = 1.0
        lmax = float(np.linalg.eigvalsh(M_cert)[-1])
        out["theta_certified_eigvalsh"] = lmax
        out["cyclic_theta_bound"] = float((q**3) * lmax / m)
    return out


def solve_2pt_lp_with_slab_cuts(
    q: int,
    slabs: dict[str, tuple[np.ndarray, int]],
) -> dict[str, Any]:
    """Solve exact 2-point theta, Schrijver theta', and theta' + slab capacity & integrality cuts."""
    n_v = q**3
    coords = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)
    p3 = np.array([q * q, q, 1], dtype=np.int64)
    B3 = build_B3_group()

    # Partition Z_q^3 into B_3 orbits
    orb_id = np.full(n_v, -1, dtype=np.int32)
    orbits: list[list[int]] = []
    for idx in range(n_v):
        if orb_id[idx] != -1:
            continue
        oid = len(orbits)
        u = coords[idx]
        members = set()
        for g in B3:
            gu = (g @ u) % q
            members.add(int(gu.astype(np.int64) @ p3))
        mlist = sorted(members)
        for m_idx in mlist:
            orb_id[m_idx] = oid
        orbits.append(mlist)
    n_orb = len(orbits)
    orb_sizes = np.array([len(o) for o in orbits], dtype=np.float64)

    # Identify zero orbit, edge orbits, non-edge orbits
    zero_orb = int(orb_id[0])
    edge_orbs = []
    nonedge_orbs = []
    for oid, mlist in enumerate(orbits):
        if oid == zero_orb:
            continue
        u = coords[mlist[0]]
        if np.all(cyclic_dist(u, q) <= 1):
            edge_orbs.append(oid)
        else:
            nonedge_orbs.append(oid)

    # Build character matrix C[xi_orb, u_orb] = sum_{u in u_orb} cos(2*pi*<xi_rep, u>/q)
    C_mat = np.zeros((n_orb, n_orb), dtype=np.float64)
    for i_xi in range(n_orb):
        xi = coords[orbits[i_xi][0]].astype(np.float64)
        for j_u in range(n_orb):
            us = coords[orbits[j_u]].astype(np.float64)
            angles = (2.0 * math.pi / q) * (us @ xi)
            C_mat[i_xi, j_u] = float(np.sum(np.cos(angles)))

    # Precompute slab autocorrelation r_H(u_orb) = sum_{u in u_orb} |H cap (H - u)|
    # Note: for a subset H subset Z_q^3, sum_{u in Z_q^3} |H cap (H - u)| Y_u
    # = sum_{oid} (sum_{u in oid} |H cap (H - u)|) * Y_val[oid]
    slab_coeffs: dict[str, tuple[np.ndarray, int, int]] = {}
    for name, (H_pts, alpha_H) in slabs.items():
        H_ind = np.zeros((q, q, q), dtype=np.float64)
        H_ind[H_pts[:, 0], H_pts[:, 1], H_pts[:, 2]] = 1.0
        # Autocorrelation via FFT: r_H(u) = sum_x 1_H(x) 1_H(x + u)
        F = np.fft.fftn(H_ind)
        r_H = np.rint(np.fft.ifftn(F * np.conj(F)).real).astype(np.int64).reshape(-1)
        # Verify r_H[0] == |H|
        assert int(r_H[0]) == len(H_pts)
        coeff = np.array([float(np.sum(r_H[o])) for o in orbits], dtype=np.float64)
        slab_coeffs[name] = (coeff, len(H_pts), alpha_H)

    # Helper to solve in variables Y_orb (representing average Y_u on orbit, so Y_0 = N = |C|!)
    # Wait: in Y_orb variables:
    # - Y_orb[zero_orb] = N (maximize N!)
    # - Y_orb[e] == 0 for edge orbits e
    # - sum_o orb_sizes[o] * Y_orb[o] >= N^2  (exact Schur/DC cone: [[1, N], [N, sum]] >> 0!)
    # - C_mat @ Y_orb >= 0  (exact Fourier PSD on Z_q^3!)
    # - (for theta'): Y_orb >= 0
    # - For each slab H with size |H| and exact alpha(H):
    #     (1) 1-pt: |H| * N <= q^3 * alpha(H)
    #     (2) 2-pt upper: coeff @ Y_orb <= alpha(H) * |H| * N
    #     (3) 2-pt integrality for all m in 1..alpha(H):
    #           coeff @ Y_orb - (2*m - 1) * |H| * N + q^3 * m * (m - 1) >= 0
    def run_variant(nonneg: bool, active_slabs: list[str]) -> dict[str, Any]:
        Y = cp.Variable(n_orb)
        N_var = Y[zero_orb]
        total_Y = orb_sizes @ Y
        cons = [
            cp.bmat([[np.ones((1, 1)), cp.reshape(N_var, (1, 1), order="C")],
                     [cp.reshape(N_var, (1, 1), order="C"), cp.reshape(total_Y, (1, 1), order="C")]]) >> 0,
            C_mat @ Y >= 0,
        ]
        for e in edge_orbs:
            cons.append(Y[e] == 0)
        if nonneg:
            cons.append(Y >= 0)
        for sname in active_slabs:
            coeff, m_H, a_H = slab_coeffs[sname]
            scale = float(m_H * a_H)
            cons.append((m_H / n_v) * N_var <= a_H)
            cons.append((coeff / scale) @ Y <= N_var)
            for m_int in range(max(1, a_H // 3), a_H + 1):
                sc_m = float(max(1.0, m_H * (2 * m_int - 1)))
                cons.append((coeff / sc_m) @ Y - (m_H * (2 * m_int - 1) / sc_m) * N_var + (n_v * m_int * (m_int - 1) / sc_m) >= 0)
        prob = cp.Problem(cp.Maximize(N_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Status {prob.status}"
        return {
            "opt_val": float(prob.value),
            "status": str(prob.status),
            "min_fourier_residual": float(np.min(C_mat @ Y.value)),
        }

    diag_slabs = [k for k in slabs.keys() if k.startswith("diag_")]
    axis_slabs = [k for k in slabs.keys() if k.startswith("axis_")]
    all_slabs = list(slabs.keys())

    res = {
        "n_B3_orbits": n_orb,
        "theta_2pt": run_variant(nonneg=False, active_slabs=[]),
        "theta_prime_2pt": run_variant(nonneg=True, active_slabs=[]),
        "theta_prime_plus_diag_slabs": run_variant(nonneg=True, active_slabs=diag_slabs),
        "theta_prime_plus_axis_slabs": run_variant(nonneg=True, active_slabs=axis_slabs),
        "theta_prime_plus_all_slabs": run_variant(nonneg=True, active_slabs=all_slabs),
    }
    return res


def solve_exact_B3_3pt_sdp(
    q: int,
    slabs: dict[str, tuple[np.ndarray, int]],
) -> dict[str, Any]:
    """Solve exact B_3-invariant 3-point (S_3-3pt / Schrijver-Bachoc) SDP on C_q^3
    with exact block-diagonalization via B_3 group algebra, and test adding diagonal-slab
    and axis-slab integrality cuts!
    """
    t0 = time.perf_counter()
    n_v = q**3
    coords = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)
    p3 = np.array([q * q, q, 1], dtype=np.int64)
    B3 = build_B3_group()

    # Vertices non-adjacent to 0 (and != 0): M = q^3 - 27
    is_close0 = np.all(cyclic_dist(coords, q) <= 1, axis=1)
    non_nbr_global = np.flatnonzero(~is_close0)
    M = len(non_nbr_global)
    global_to_local = {int(g): i for i, g in enumerate(non_nbr_global.tolist())}

    # Precompute non-edge adjacency among non_nbr_global
    pts_M = coords[non_nbr_global]
    diff_M = np.abs(pts_M[:, None, :] - pts_M[None, :, :])
    cd_M = np.minimum(diff_M, q - diff_M)
    adj_M = np.all(cd_M <= 1, axis=-1)
    np.fill_diagonal(adj_M, False)

    # Build B_3 permutation action on non_nbr_global (0..M-1)
    # Also compute exact B_3 orbits on pairs (u in non_nbr) and on independent triples {0, u, v}!
    # Wait: for S_3-3pt SDP:
    # Variables:
    #   y_0 = N / n_v   (probability 0 in C, so N = n_v * y_0 -> let's scale by n_v so Y_0 = N!)
    #   Y_u = n_v * P(0, u in C) for u in non_nbr (constant on B_3-orbits of non_nbr)
    #   Z_{u,v} = n_v * P(0, u, v in C) for u, v in non_nbr, u != v, u not~ v
    #            (and Z_{u,u} = Y_u!)
    # Exact S_3 triple symmetry:
    #   P(0, u, v in C) = P(0, -u, v-u in C) = P(0, -v, u-v in C) = P(0, v, u in C)
    #   and B_3 symmetry: P(0, g u, g v in C) = P(0, u, v in C)!
    # Exact PSD moment matrices (Schrijver 3-point / Lovasz-Schrijver N_+ lifted to k=3):
    #   (1) Pairwise Fourier PSD (on Z_q^3, using Y_0 and Y_u):
    #         [[1, Y_0], [Y_0, Y_0 + sum_u Y_u]] >> 0   and   Fourier(Y)(xi) >= 0!
    #   (2) Conditioned-on-(0 in C) matrix M_in of size (M+1) x (M+1) on {0} U non_nbr:
    #         M_in = [[Y_0,  Y^T],
    #                 [Y,    Z  ]]  >> 0
    #       where Z[u,u] = Y_u, Z[u,v] = 0 if u ~ v, Z[u,v] = Z_{u,v} >= 0 if u not~ v!
    #   (3) Conditioned-on-(0 not in C) matrix M_out of size M x M on non_nbr:
    #         Wait: P(u, v in C AND 0 not in C) = P(u, v in C) - P(0, u, v in C)
    #                                           = (Y_{v-u} - Z_{u,v}) / n_v!
    #       And including the constant "1" row for (0 not in C):
    #         P(0 not in C) = 1 - Y_0 / n_v  =>  scaled by n_v: (n_v - Y_0)!
    #         P(u in C, 0 not in C) = (Y_0 - Y_u) / n_v  => scaled: (Y_0 - Y_u)!
    #         So M_out = [[n_v - Y_0,        (Y_0 - Y)^T     ],
    #                     [Y_0 - Y,    Y_diff - Z            ]] >> 0!!
    #       WHERE Y_diff[u, v] = Y_{v - u} (with Y_diff[u,u] = Y_0, and Y_{v-u} = 0 if u ~ v)!!
    # HOLD ON! CHECK THAT!
    #   M_in  = n_v * E[ 1_{0 in C}     * [1, 1_C(non_nbr)] [1, 1_C(non_nbr)]^T ] >> 0!
    #   M_out = n_v * E[ 1_{0 not in C} * [1, 1_C(non_nbr)] [1, 1_C(non_nbr)]^T ] >> 0!
    #   Notice M_in + M_out = [[n_v, Y_0 1^T], [Y_0 1, Y_diff]] >> 0 automatically!
    #   AND notice BOTH M_in and M_out are B_3-INVARIANT (fixing the 0-th "constant" coordinate)!
    #   So we can block-diagonalize M_in (size M+1) and M_out (size M+1) SIMULTANEOUSLY using
    #   an EXACT ORTHOGONAL CHANGE OF BASIS U for the B_3 representation on R^{M+1}!!

    # Step 1: Build B_3 orbits on non_nbr (0..M-1) and on independent unordered triples {0, u, v}
    perm_B3 = []
    for g in B3:
        imgs = (pts_M @ g.T) % q
        codes = (imgs.astype(np.int64) @ p3).tolist()
        perm = np.array([global_to_local[c] for c in codes], dtype=np.int32)
        perm_B3.append(perm)

    # Pair orbits on non_nbr (u in 0..M-1)
    u_orb = np.full(M, -1, dtype=np.int32)
    u_orbits: list[list[int]] = []
    for i in range(M):
        if u_orb[i] != -1:
            continue
        oid = len(u_orbits)
        members = sorted(set(int(p[i]) for p in perm_B3))
        for m_i in members:
            u_orb[m_i] = oid
        u_orbits.append(members)
    n_u_orb = len(u_orbits)

    # Map every global diff w in Z_q^3 to its u_orb (or -1 for edge, -2 for zero)
    global_to_uorb = np.full(n_v, -1, dtype=np.int32)
    global_to_uorb[0] = -2
    for i, g_idx in enumerate(non_nbr_global):
        global_to_uorb[g_idx] = u_orb[i]

    # Triple orbits on ordered pairs (i, j) in non_nbr x non_nbr with i != j and not adj_M[i, j]
    # Enforce BOTH B_3 symmetry AND S_3 symmetry {0, u, v} ~ {0, -u, v-u} ~ {0, -v, u-v} ~ {0, v, u}!
    triple_orb = np.full((M, M), -1, dtype=np.int32)
    n_t_orb = 0
    for i in range(M):
        for j in range(i + 1, M):
            if adj_M[i, j] or triple_orb[i, j] != -1:
                continue
            oid = n_t_orb
            n_t_orb += 1
            u0 = pts_M[i]
            v0 = pts_M[j]
            # Generate all 6 S_3-equivalent ordered pairs (a, b) of the triple {0, u0, v0}
            s3_pairs = [
                (u0, v0),
                (v0, u0),
                ((-u0) % q, (v0 - u0) % q),
                ((v0 - u0) % q, (-u0) % q),
                ((-v0) % q, (u0 - v0) % q),
                ((u0 - v0) % q, (-v0) % q),
            ]
            for a_vec, b_vec in s3_pairs:
                ia = global_to_local[int(a_vec.astype(np.int64) @ p3)]
                ib = global_to_local[int(b_vec.astype(np.int64) @ p3)]
                for p in perm_B3:
                    pa, pb = int(p[ia]), int(p[ib])
                    triple_orb[pa, pb] = oid
                    triple_orb[pb, pa] = oid

    # Step 2: Exact numerical orthogonal block-diagonalization of the B_3 commutant on R^{M+1}!
    # Trick (exact & 100% deterministic): build a generic random symmetric B_3-invariant matrix R_sym
    # on R^{M+1} (average of G^T A G over g in B_3)! By Schur's lemma, its eigenspaces split R^{M+1}
    # into irreducible/isotypic subspaces cleanly; even better, we know the 10 exact irreps of B_3
    # (character table of B_3 = S_4 x Z_2!), so we construct the 10 EXACT isotypic projectors
    # P_rho = (d_rho / 48) sum_{g in B_3} chi_rho(g) rho_perm(g)!!
    # Let's build the exact character table of B_3 programmatically via conjugacy classes or exact irreps!
    # Even cleaner: B_3 = {+-I} x S_4 (wait: det(g) and sign product? No, B_3 = C_2 x S_4, where C_2 = {+I, -I}
    # is the center, and B_3 / {+-I} = SO(3)_oct = S_4!!).
    # YES! B_3 = {+I, -I} x SO_oct(3), where SO_oct(3) = {g in B_3 : det(g) = +1} is isomorphic to S_4!
    # The 5 irreps of S_4 have degrees 1, 1, 2, 3, 3, and multiplying by {+1, -1} on {-I} gives all 10 irreps of B_3!
    # Let's verify exact conjugacy classes of SO_oct(3) (~ S_4) by trace & order!
    so_mats = [g for g in B3 if int(round(np.linalg.det(g))) == 1]
    assert len(so_mats) == 24

    def s4_class_of_so(g: np.ndarray) -> str:
        tr = int(np.trace(g))
        if tr == 3:
            return "1"      # identity (1)
        if tr == 0:
            return "3"      # 3-cycle / 120-deg body-diag rotation (8)
        if tr == 1:
            return "4"      # 4-cycle / 90-deg axis rotation (6)
        # tr == -1: distinguish 180-deg axis rotation (double transposition, class 2+2, 3 elems)
        # from 180-deg edge-midpoint rotation (transposition, class 2, 6 elems)!
        # Double transposition is a diagonal matrix diag(1,-1,-1) (all off-diag = 0)!
        if np.all(g - np.diag(np.diag(g)) == 0):
            return "22"     # 3 elements
        return "2"          # 6 elements

    cls_counts: dict[str, int] = {}
    for g in so_mats:
        c = s4_class_of_so(g)
        cls_counts[c] = cls_counts.get(c, 0) + 1
    assert cls_counts == {"1": 1, "2": 6, "22": 3, "3": 8, "4": 6}, f"Bad S4 classes: {cls_counts}"

    # Exact S_4 character table: {irrep_name: (deg, {class: chi})}
    s4_chars = {
        "triv": (1, {"1": 1, "2": 1, "22": 1, "3": 1, "4": 1}),
        "sgn":  (1, {"1": 1, "2": -1, "22": 1, "3": 1, "4": -1}),
        "std2": (2, {"1": 2, "2": 0, "22": 2, "3": -1, "4": 0}),
        "std3": (3, {"1": 3, "2": 1, "22": -1, "3": 0, "4": -1}),
        "sgn3": (3, {"1": 3, "2": -1, "22": -1, "3": 0, "4": 1}),
    }
    # Build permutation matrices on R^{M+1} (index 0 = fixed trivial coordinate, 1..M = non_nbr)
    dim = M + 1
    # For each irrep (s4_name, parity in {+1, -1}), build exact isotypic projector P_rho
    # and extract an exact orthonormal basis of ONE copy of each irrep inside its isotypic component!
    # Wait: for a d_rho-dimensional irrep with multiplicity m_rho, we want the REDUCED m_rho x m_rho block
    # (not the full (d_rho * m_rho) x (d_rho * m_rho) isotypic block, which has d_rho identical copies!).
    # Using exact irreducible matrix representations rho(g) of S_4 (and parity * rho(g) for B_3),
    # the matrix-element projector E_{1,1}^rho = (d_rho / 48) sum_g rho_{1,1}(g) * Perm(g)
    # projects onto a SINGLE multiplicity space of dimension EXACTLY m_rho (so ALL blocks have size m_rho <= 15!!)!
    # Let's construct exact orthogonal matrix reps for the 5 irreps of SO_oct(3) ~ S_4:
    # - triv: [1]
    # - sgn: [1 if cls in (1,22,3) else -1]
    # - std3: the 3x3 matrix g itself! (Wait: check traces of g: tr(1)=3, tr(2)=-1, tr(22)=-1, tr(3)=0, tr(4)=1 -> that's sgn3!)
    #   Wait: check sgn(g) * g: tr(1)=3, tr(2)=+1, tr(22)=-1, tr(3)=0, tr(4)=-1 -> THAT'S std3!!
    # - std2: action of S_4 on the 3 pairs of opposite faces {+-e1, +-e2, +-e3} restricted to {v1+v2+v3=0}!
    #   Specifically, |g| (entrywise abs of g) is a 3x3 permutation matrix! Restrict |g| to u^perp using (ea, eb)!
    ea = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    eb = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
    Q2 = np.column_stack([ea, eb])  # 3x2 orthonormal

    def rho_11(irrep_name: str, parity: int, g: np.ndarray) -> float:
        det_g = int(round(np.linalg.det(g)))  # +1 if g in SO_oct, -1 if g = (-I)*h
        h = g if det_g == 1 else -g
        par_val = 1.0 if (det_g == 1 or parity == 1) else -1.0
        cls = s4_class_of_so(h)
        sgn_h = 1.0 if cls in ("1", "22", "3") else -1.0
        if irrep_name == "triv":
            val = 1.0
        elif irrep_name == "sgn":
            val = sgn_h
        elif irrep_name == "std2":
            R2 = Q2.T @ np.abs(h).astype(np.float64) @ Q2
            val = float(R2[0, 0])
        elif irrep_name == "sgn3":
            val = float(h[0, 0])
        elif irrep_name == "std3":
            val = float(sgn_h * h[0, 0])
        else:
            raise ValueError(irrep_name)
        return par_val * val

    # Compute exact reduced bases Q_block (dim x m_rho) for all 10 irreps of B_3!
    blocks: list[tuple[str, int, np.ndarray]] = []
    total_reconstructed_dim = 0
    for s4_name, (deg, _) in s4_chars.items():
        for parity in (1, -1):
            # Build E_{1,1}^rho on R^{M+1}
            E11 = np.zeros((dim, dim), dtype=np.float64)
            for g, perm in zip(B3, perm_B3):
                w = (deg / 48.0) * rho_11(s4_name, parity, g)
                if abs(w) < 1e-15:
                    continue
                E11[0, 0] += w
                E11[1 + perm, 1 + np.arange(M)] += w
            # E11 is an exact symmetric orthogonal projector of rank m_rho!
            evals, evecs = np.linalg.eigh(0.5 * (E11 + E11.T))
            keep = evals > 0.5
            m_rho = int(np.sum(keep))
            # Sanity check eigenvalues are strictly 0 or 1
            assert np.all((evals < 1e-10) | (evals > 1.0 - 1e-10)), f"Non-projector evals for {s4_name}_{parity}"
            if m_rho > 0:
                Q_blk = evecs[:, keep]  # (dim, m_rho)
                blocks.append((f"{s4_name}_p{parity:+d}", deg, Q_blk))
                total_reconstructed_dim += deg * m_rho
    assert total_reconstructed_dim == dim, f"Wedderburn dim mismatch: {total_reconstructed_dim} != {dim}"

    # Precompute Fourier character matrix on B_3 orbits of Z_q^3 (for 2-pt Fourier PSD & slab cuts)
    # Build full Z_q^3 B_3-orbit table cleanly
    full_orb_id = np.full(n_v, -1, dtype=np.int32)
    full_orbits: list[list[int]] = []
    for idx in range(n_v):
        if full_orb_id[idx] != -1:
            continue
        oid = len(full_orbits)
        u = coords[idx]
        mlist = sorted(set(int(((g @ u) % q).astype(np.int64) @ p3) for g in B3))
        for m_i in mlist:
            full_orb_id[m_i] = oid
        full_orbits.append(mlist)
    n_full_orb = len(full_orbits)
    C_full = np.zeros((n_full_orb, n_full_orb), dtype=np.float64)
    for i_xi in range(n_full_orb):
        xi = coords[full_orbits[i_xi][0]].astype(np.float64)
        for j_u in range(n_full_orb):
            us = coords[full_orbits[j_u]].astype(np.float64)
            C_full[i_xi, j_u] = float(np.sum(np.cos((2.0 * math.pi / q) * (us @ xi))))
    # Map each full_orb -> (-2 if zero, -1 if edge, else u_orb index)
    full_to_uorb = [int(global_to_uorb[o[0]]) for o in full_orbits]

    # Precompute slab coefficients in terms of (Y_0, Y_u_orb)
    slab_u_coeffs: dict[str, tuple[float, np.ndarray, int, int]] = {}
    for sname, (H_pts, alpha_H) in slabs.items():
        H_ind = np.zeros((q, q, q), dtype=np.float64)
        H_ind[H_pts[:, 0], H_pts[:, 1], H_pts[:, 2]] = 1.0
        F = np.fft.fftn(H_ind)
        r_H = np.rint(np.fft.ifftn(F * np.conj(F)).real).astype(np.int64).reshape(-1)
        c0 = float(r_H[0])
        cu = np.zeros(n_u_orb, dtype=np.float64)
        for u_oid, mlist in enumerate(u_orbits):
            g_idxs = non_nbr_global[mlist]
            cu[u_oid] = float(np.sum(r_H[g_idxs]))
        slab_u_coeffs[sname] = (c0, cu, len(H_pts), alpha_H)

    # Precompute projected basis matrices in each Wedderburn block for:
    # - M_in(Y_0, Y_u, Z_t):
    #     const_00 = e_0 e_0^T -> coefficient of Y_0
    #     A_u_in[u_oid]: symmetric matrix with 1 at (0, 1+i), (1+i, 0), and (1+i, 1+i) for i in u_orbits[u_oid]
    #     B_t_in[t_oid]: symmetric matrix with 1 at (1+i, 1+j) for triple_orb[i,j] == t_oid
    # - M_out(Y_0, Y_u, Z_t):
    #     const_out = n_v * e_0 e_0^T  (constant term!)
    #     A0_out: -e_0 e_0^T + sum_i (e_0 e_{1+i}^T + e_{1+i} e_0^T + e_{1+i} e_{1+i}^T)  -> coeff of Y_0
    #     A_u_out[u_oid]: -sum_{i in u_oid} (e_0 e_{1+i}^T + e_{1+i} e_0^T)
    #                     + sum_{(i,j): u_orb(v_j - v_i) == u_oid} e_{1+i} e_{1+j}^T   -> coeff of Y_u
    #     B_t_out[t_oid] = -B_t_in[t_oid]                                              -> coeff of Z_t
    # Precompute (v_j - v_i) -> u_orb matrix of shape (M, M)
    diff_idx = (pts_M[None, :, :] - pts_M[:, None, :]) % q  # (M, M, 3)
    diff_codes = diff_idx.astype(np.int64) @ p3
    diff_uorb = global_to_uorb[diff_codes]  # (M, M) with -2 on diag, -1 on edges, 0..n_u_orb-1 on non-edges

    # Build dense basis matrices ONCE and project into every Wedderburn block (fast & clean!)
    # Note: for q=7, M=316, n_u_orb=16, n_t_orb ~ 200-350 -> projecting Q^T B Q takes ~0.5s total!
    # Wait: use sparse indexing Q[rows, :].T @ Q[cols, :] so we NEVER allocate 300 dense 317x317 arrays!
    t_pairs: list[tuple[np.ndarray, np.ndarray]] = []
    for t_oid in range(n_t_orb):
        rr, cc = np.nonzero(triple_orb == t_oid)
        t_pairs.append((rr + 1, cc + 1))

    diff_u_pairs: list[tuple[np.ndarray, np.ndarray]] = []
    for u_oid in range(n_u_orb):
        rr, cc = np.nonzero(diff_uorb == u_oid)
        diff_u_pairs.append((rr + 1, cc + 1))

    proj_blocks = []
    for bname, deg, Q in blocks:
        m_rho = Q.shape[1]
        q0 = Q[0:1, :]  # (1, m_rho)
        q0_outer = q0.T @ q0  # (m_rho, m_rho)
        q_rest = Q[1:, :]  # (M, m_rho)
        q_rest_sum = np.sum(q_rest, axis=0, keepdims=True)  # (1, m_rho)
        # Identity on 1..M projected: q_rest.T @ q_rest
        q_rest_gram = q_rest.T @ q_rest

        # M_in coeffs
        in_y0 = q0_outer
        in_yu = []
        out_yu = []
        for u_oid, mlist in enumerate(u_orbits):
            q_u = Q[1 + np.array(mlist), :]  # (|o|, m_rho)
            q_u_sum = np.sum(q_u, axis=0, keepdims=True)
            cross = q0.T @ q_u_sum + q_u_sum.T @ q0
            diag_u = q_u.T @ q_u
            in_yu.append(0.5 * ((cross + diag_u) + (cross + diag_u).T))

            rr, cc = diff_u_pairs[u_oid]
            diff_mat = Q[rr, :].T @ Q[cc, :]
            mat_out = -cross + diff_mat
            out_yu.append(0.5 * (mat_out + mat_out.T))

        in_zt = []
        for t_oid in range(n_t_orb):
            rr, cc = t_pairs[t_oid]
            mat = Q[rr, :].T @ Q[cc, :]
            in_zt.append(0.5 * (mat + mat.T))

        out_const = float(n_v) * q0_outer
        out_y0 = -q0_outer + (q0.T @ q_rest_sum + q_rest_sum.T @ q0) + q_rest_gram
        out_y0 = 0.5 * (out_y0 + out_y0.T)

        proj_blocks.append(
            {
                "name": bname,
                "deg": deg,
                "m_rho": m_rho,
                "Q": Q,
                "in_y0": in_y0,
                "in_yu": in_yu,
                "in_zt": in_zt,
                "out_const": out_const,
                "out_y0": out_y0,
                "out_yu": out_yu,
            }
        )

    def solve_3pt_variant(active_slabs: list[str], use_out_block: bool = True) -> dict[str, Any]:
        Y0 = cp.Variable(nonneg=True)
        Yu = cp.Variable(n_u_orb, nonneg=True)
        Zt = cp.Variable(n_t_orb, nonneg=True)

        # Pairwise Fourier PSD + DC Schur cone
        u_sizes = np.array([len(o) for o in u_orbits], dtype=np.float64)
        total_Y = Y0 + u_sizes @ Yu
        cons = [
            cp.bmat([[np.ones((1, 1)), cp.reshape(Y0, (1, 1), order="C")],
                     [cp.reshape(Y0, (1, 1), order="C"), cp.reshape(total_Y, (1, 1), order="C")]]) >> 0
        ]
        # Fourier nonnegativity on all full orbits
        # Build expression vector Y_full
        Y_full_exprs = []
        for f_oid in range(n_full_orb):
            tag = full_to_uorb[f_oid]
            if tag == -2:
                Y_full_exprs.append(Y0)
            elif tag == -1:
                Y_full_exprs.append(0.0)
            else:
                Y_full_exprs.append(Yu[tag])
        Y_full_vec = cp.hstack(Y_full_exprs)
        cons.append(C_full @ Y_full_vec >= 0)

        # Wedderburn PSD blocks for M_in and M_out
        for blk in proj_blocks:
            # Build linear combination cleanly using vectorized flattened basis!
            m_r = blk["m_rho"]
            # Flatten symmetric matrices to speed up CVXPY canonicalization!
            in_yu_stack = np.stack([A.reshape(-1) for A in blk["in_yu"]], axis=1)  # (m_r^2, n_u_orb)
            in_zt_stack = np.stack([A.reshape(-1) for A in blk["in_zt"]], axis=1)  # (m_r^2, n_t_orb)
            M_in_flat = blk["in_y0"].reshape(-1) * Y0 + in_yu_stack @ Yu + in_zt_stack @ Zt
            M_in_blk = cp.reshape(M_in_flat, (m_r, m_r), order="C")
            cons.append(M_in_blk >> 0)
            if use_out_block:
                out_yu_stack = np.stack([A.reshape(-1) for A in blk["out_yu"]], axis=1)
                M_out_flat = (
                    blk["out_const"].reshape(-1)
                    + blk["out_y0"].reshape(-1) * Y0
                    + out_yu_stack @ Yu
                    - in_zt_stack @ Zt
                )
                M_out_blk = cp.reshape(M_out_flat, (m_r, m_r), order="C")
                cons.append(M_out_blk >> 0)

        # Add well-conditioned normalized slab capacity & integrality cuts
        for sname in active_slabs:
            c0, cu, m_H, a_H = slab_u_coeffs[sname]
            scale = float(m_H * a_H)
            quad_H_norm = (c0 / scale) * Y0 + (cu / scale) @ Yu
            cons.append((m_H / n_v) * Y0 <= a_H)
            cons.append(quad_H_norm <= Y0)
            # Only add tightest integrality parabolas around expected occupancy (avoids redundant ill-conditioning)
            exp_m = int(round(m_H * (36.0 if q == 7 else 11.0) / n_v))
            m_lo = max(1, exp_m - 2)
            m_hi = min(a_H, exp_m + 3)
            for m_int in range(m_lo, m_hi + 1):
                sc_m = float(max(1.0, m_H * (2 * m_int - 1)))
                cons.append(
                    (c0 / sc_m) * Y0
                    + (cu / sc_m) @ Yu
                    - ((2 * m_int - 1) * m_H / sc_m) * Y0
                    + (n_v * m_int * (m_int - 1) / sc_m)
                    >= 0
                )

        prob = cp.Problem(cp.Maximize(Y0), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=500)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"3pt status {prob.status}"

        # Independently verify minimum eigenvalue of every primal block via eigvalsh
        y0_v = float(Y0.value)
        yu_v = np.asarray(Yu.value, dtype=np.float64)
        zt_v = np.asarray(Zt.value, dtype=np.float64)
        min_in_eval = float("inf")
        min_out_eval = float("inf")
        for blk in proj_blocks:
            M_in_num = blk["in_y0"] * y0_v + sum(blk["in_yu"][k] * yu_v[k] for k in range(n_u_orb)) + sum(
                blk["in_zt"][k] * zt_v[k] for k in range(n_t_orb)
            )
            min_in_eval = min(min_in_eval, float(np.linalg.eigvalsh(0.5 * (M_in_num + M_in_num.T))[0]))
            if use_out_block:
                M_out_num = (
                    blk["out_const"]
                    + blk["out_y0"] * y0_v
                    + sum(blk["out_yu"][k] * yu_v[k] for k in range(n_u_orb))
                    - sum(blk["in_zt"][k] * zt_v[k] for k in range(n_t_orb))
                )
                min_out_eval = min(min_out_eval, float(np.linalg.eigvalsh(0.5 * (M_out_num + M_out_num.T))[0]))

        return {
            "opt_val": float(prob.value),
            "status": str(prob.status),
            "min_M_in_eigvalsh": float(min_in_eval),
            "min_M_out_eigvalsh": float(min_out_eval) if use_out_block else None,
            "dual_gap_abs": float(abs(prob.value - prob.solver_stats.extra_stats.get("dual_obj", prob.value)))
            if isinstance(prob.solver_stats.extra_stats, dict) and "dual_obj" in prob.solver_stats.extra_stats
            else None,
        }

    diag_slabs = [k for k in slabs.keys() if k.startswith("diag_")]
    axis_slabs = [k for k in slabs.keys() if k.startswith("axis_")]
    all_slabs = list(slabs.keys())

    res_in_only = solve_3pt_variant([], use_out_block=False)
    res_full_3pt = solve_3pt_variant([], use_out_block=True)
    res_3pt_diag = solve_3pt_variant(diag_slabs, use_out_block=True)
    res_3pt_axis = solve_3pt_variant(axis_slabs, use_out_block=True)
    res_3pt_all = solve_3pt_variant(all_slabs, use_out_block=True)

    return {
        "q": q,
        "M_non_neighbors": M,
        "n_pair_orbits": n_u_orb,
        "n_triple_orbits_S3_B3": n_t_orb,
        "wedderburn_block_dims": [(b["name"], b["deg"], b["m_rho"]) for b in proj_blocks],
        "S3_3pt_M_in_only": res_in_only,
        "S3_3pt_full_M_in_M_out": res_full_3pt,
        "S3_3pt_plus_diag_slabs": res_3pt_diag,
        "S3_3pt_plus_axis_slabs": res_3pt_axis,
        "S3_3pt_plus_all_slabs": res_3pt_all,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def run_for_q(q: int) -> dict[str, Any]:
    coords = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)
    s0 = np.sum(coords, axis=1) % q
    s1 = (coords[:, 0] + coords[:, 1] - coords[:, 2]) % q

    # Define diagonal slabs, 4-diagonal intersections, and axis slabs
    raw_slabs: dict[str, np.ndarray] = {
        "diag_S0": coords[s0 == 0],
        "diag_S01": coords[(s0 == 0) | (s0 == 1)],
        "diag_S02": coords[(s0 == 0) | (s0 == 2)],
        "diag_S012": coords[(s0 == 0) | (s0 == 1) | (s0 == 2)],
        "diag_S01_cap_S01_eps1": coords[((s0 == 0) | (s0 == 1)) & ((s1 == 0) | (s1 == 1))],
        "axis_A0": coords[coords[:, 0] == 0],
        "axis_A01": coords[(coords[:, 0] == 0) | (coords[:, 0] == 1)],
        "axis_A012": coords[(coords[:, 0] == 0) | (coords[:, 0] == 1) | (coords[:, 0] == 2)],
    }
    if q == 7:
        raw_slabs["diag_S03_spoke"] = coords[(s0 == 0) | (s0 == 3)]
        raw_slabs["diag_S024"] = coords[(s0 == 0) | (s0 == 2) | (s0 == 4)]
        raw_slabs["diag_S0123"] = coords[(s0 == 0) | (s0 == 1) | (s0 == 2) | (s0 == 3)]

    print(f"\n=== [q={q}] 1. 4-Diagonal Spoke Exclusivity Audit ===")
    spoke_audit = verify_4diag_spoke_exclusivity(q)
    print(
        f"q={q}: edges={spoke_audit['n_edges_of_0']}, max_spokes_on_edge={spoke_audit['max_diagonals_at_max_dist_on_edge']}, "
        f"edge_multisets={spoke_audit['edge_phi4_multisets']}, collisions={spoke_audit['edge_nonedge_multiset_collisions']}"
    )

    print(f"=== [q={q}] 2. Induced Diagonal & Axis Slab Capacities (alpha & theta) ===")
    slab_stats: dict[str, Any] = {}
    slabs_with_alpha: dict[str, tuple[np.ndarray, int]] = {}
    for name, pts in raw_slabs.items():
        st = solve_induced_alpha_and_theta(pts, q, compute_theta=(len(pts) <= 150))
        slab_stats[name] = st
        slabs_with_alpha[name] = (pts, st["alpha_exact"])
        th_str = f"{st['theta_certified_eigvalsh']:.4f}" if "theta_certified_eigvalsh" in st else "n/a"
        print(
            f"  {name:24s} |V|={st['n_vertices']:3d} alpha={st['alpha_exact']:2d} "
            f"theta={th_str:8s} cyclic_bd={st['cyclic_bound_q3_over_m_times_alpha']:.4f}"
        )

    print(f"=== [q={q}] 3. 2-Point theta / theta' + Slab Cuts ===")
    res_2pt = solve_2pt_lp_with_slab_cuts(q, slabs_with_alpha)
    for k in ["theta_2pt", "theta_prime_2pt", "theta_prime_plus_diag_slabs", "theta_prime_plus_axis_slabs", "theta_prime_plus_all_slabs"]:
        print(f"  {k:30s}: {res_2pt[k]['opt_val']:.6f}")

    print(f"=== [q={q}] 4. Exact B_3-Block-Diagonal 3-Point (S_3-3pt) SDP + Slab Cuts ===", flush=True)
    res_3pt = solve_exact_B3_3pt_sdp(q, slabs_with_alpha)
    print(f"  n_pair_orbits={res_3pt['n_pair_orbits']}, n_triple_orbits={res_3pt['n_triple_orbits_S3_B3']}, elapsed={res_3pt['elapsed_s']}s")
    for k in ["S3_3pt_M_in_only", "S3_3pt_full_M_in_M_out", "S3_3pt_plus_diag_slabs", "S3_3pt_plus_axis_slabs", "S3_3pt_plus_all_slabs"]:
        print(
            f"  {k:30s}: {res_3pt[k]['opt_val']:.6f} "
            f"(min_in={res_3pt[k]['min_M_in_eigvalsh']:.2e}, min_out={res_3pt[k]['min_M_out_eigvalsh']})"
        )

    return {
        "q": q,
        "spoke_exclusivity_audit": spoke_audit,
        "slab_capacities": slab_stats,
        "two_point_hierarchy": res_2pt,
        "three_point_S3_hierarchy": res_3pt,
    }


def main() -> None:
    t0 = time.perf_counter()
    out = {
        "gate_g1_C5_cube": run_for_q(5),
        "target_C7_cube": run_for_q(7),
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\n=== Strike 3.3 Done in {out['total_elapsed_s']}s -> {OUT_JSON} ===")


if __name__ == "__main__":
    main()
