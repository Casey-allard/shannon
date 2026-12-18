#!/usr/bin/env python3
r"""Stage 38 Phase 3 — Audit B (Zero-Shared-Code Independent Replay)
Part 3: Doors 3 & 4
  - Door 3:
      * Thm H6-BALANCE & H6-PORT-SCALING: exact CLARABEL weighted Lovasz on H_6 for
        C_7^2 ([9,7,2,1,1,1]), C_7^3 ([32,30,1,2,1,1]), baseR5 ([359,322,19,26,8,8]),
        d_0=7 3,686 ([3685,3671,10,5,1,1]), and H_6^{boxtimes 2} (36v)
      * Thm RIGID-343: exact blocking-degree histogram {3:4,4:12,5:18,6:8,7:4,8:2}
        across all 48 nonzero cosets (16,464 external vertices) of optimal linear B_343 in Z_7^5
      * Thm CLEAN-LIN: independent full 2,391,484-vector ternary enumeration on raw A matrix of
        best_w2_23_14.json, exact 7 bad vectors, 5D F_7 span + dependencies, exact 5D FFT
        Cayley lambda_min = -9.899772, Hoffman 0.414220, upper bound 3.146080
  - Door 4:
      * Exact #725 slice formula verification (max_err < 1e-15) & Thm RD-1 rho_rms(C_5, C_7)
      * Independent C_5^4 sequential rounding (vertex + slice) & C_7^3 zero-T MAP = 27
      * Opus Door 7b: independent check of C_7^7_chiral_3426 witness (0 edges, KL/7, relL2, support)
      * Gate F B_d-orbit LP on C_7^{1..5}: min(N2/N3) over C_{theta'} & snap-back at d*=3 for N2/N3 <= 1.40
"""

import itertools
import json
import math
import time
from collections import Counter

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog


# =============================================================================
# DOOR 3: Thm H6-BALANCE, Thm RIGID-343, Thm CLEAN-LIN
# =============================================================================

def weighted_lovasz_sdp(adj: np.ndarray, weights: np.ndarray) -> float:
    """Exact GLS weighted Lovasz theta_w(G; w) via CLARABEL SDP (max-weight normalized)."""
    n = adj.shape[0]
    w_arr = np.asarray(weights, dtype=np.float64)
    w_max = float(np.max(w_arr))
    sw = np.sqrt(w_arr / w_max)
    W_mat = np.outer(sw, sw)
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    rows, cols = np.where(np.triu(adj, 1) > 0)
    if len(rows) > 0:
        constraints.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"weighted_lovasz status={prob.status}"
    return float(prob.value) * w_max


def audit_door3_h6_balance() -> dict:
    # H_6 vertices ordered [B, N, A, D, H, V] = [0, 1, 2, 3, 4, 5]
    # Edges: C_5(B, A, V, H, D) = (0,2),(2,5),(5,4),(4,3),(3,0) + pendant (B, N) = (0,1)
    A_H6 = np.zeros((6, 6), dtype=int)
    for u, v in [(0, 1), (0, 2), (0, 3), (2, 5), (3, 4), (4, 5)]:
        A_H6[u, v] = 1
        A_H6[v, u] = 1

    cases = [
        ("C7^2_10", 2, 10, [9, 7, 2, 1, 1, 1]),
        ("C7^3_33", 3, 33, [32, 30, 1, 2, 1, 1]),
        ("baseR5_367", 5, 367, [359, 322, 19, 26, 8, 8]),
        ("NEW_orb0_b5_367", 5, 367, [362, 342, 5, 20, 5, 5]),
        ("d7_3686_0dbl", 7, 3686, [3685, 3671, 10, 5, 1, 1]),
    ]
    out = {}
    for name, d0, M, w in cases:
        thw = weighted_lovasz_sdp(A_H6, np.array(w, dtype=np.float64))
        out[name] = {
            "d0": d0,
            "M": M,
            "weights": w,
            "theta_w": thw,
            "lift_Delta": thw - M,
            "rate": thw ** (1.0 / d0),
        }
    # Check H_6^{boxtimes 2} (36 vertices) for baseR5
    A_H6_sq = (np.kron(A_H6 + np.eye(6, dtype=int), A_H6 + np.eye(6, dtype=int)) - np.eye(36, dtype=int) > 0).astype(int)
    w_r5 = np.array([359, 322, 19, 26, 8, 8], dtype=np.float64)
    w_sq = np.kron(w_r5, w_r5)
    thw_sq = weighted_lovasz_sdp(A_H6_sq, w_sq)
    out["H6_sq_baseR5_d10"] = {
        "d0": 10,
        "theta_w": thw_sq,
        "rate": thw_sq ** 0.1,
        "product_check_err": abs(thw_sq - out["baseR5_367"]["theta_w"] ** 2),
    }
    return out


def audit_door3_rigid_343() -> dict:
    """Construct optimal [5,3]_7 linear code B_343 in Z_7^5 from scratch and compute exact
    blocking-degree histogram across all 48 nonzero cosets (16,464 external vertices)."""
    # Find H = [I_2 | M | b3] with M = [[1, 1], [2, 4]] and b3 in Z(M) (distinct-subset-sum in F_7^2)
    T1_5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    # Remove 0
    T1_5_nz = T1_5[np.any(T1_5 != 0, axis=1)]
    H_found = None
    for b30 in range(7):
        for b31 in range(7):
            H = np.array([[1, 0, 1, 1, b30], [0, 1, 2, 4, b31]], dtype=np.int32)
            syn = (T1_5_nz @ H.T) % 7
            if not np.any(np.all(syn == 0, axis=1)):
                H_found = H
                break
        if H_found is not None:
            break
    assert H_found is not None

    # All 7^5 = 16,807 vertices of Z_7^5
    # Since B_343 = ker(H) is a subgroup, every vertex v in a coset S = {v : H v = s} has the EXACT SAME
    # blocking degree: number of u in B_343 such that v - u in {-1, 0, 1}^5
    # <=> number of e in {-1, 0, 1}^5 such that H e == H v = s (mod 7)!!
    # Verify that directly on all 243 = 3^5 neighborhood offsets e in {-1, 0, 1}^5!
    syn_all_T1 = (T1_5 @ H_found.T) % 7  # (243, 2)
    coset_deg = Counter()
    for row in syn_all_T1:
        coset_deg[(int(row[0]), int(row[1]))] += 1
    assert coset_deg[(0, 0)] == 1, "B_343 is NOT independent!"
    # Nonzero cosets: all 48 pairs (s0, s1) != (0, 0)
    nz_degs = [coset_deg[(s0, s1)] for s0 in range(7) for s1 in range(7) if (s0, s1) != (0, 0)]
    assert len(nz_degs) == 48
    hist = dict(sorted(Counter(nz_degs).items()))
    min_deg = min(nz_degs)
    # Also check (2 -> 3) polymers directly: can removing 2 codewords {0, u} (u in B_343 \ {0})
    # free >= 3 external vertices?! An external vertex x is freed by removing {0, u} ONLY IF
    # its ENTIRE neighborhood in B_343 is a subset of {0, u}, hence blocking_degree(x) <= 2!
    # Since min_blocking_degree == 3 across ALL 16,464 external vertices, ZERO external vertices
    # can EVER be freed by removing 0, 1, or 2 codewords!!
    return {
        "H_5": H_found.tolist(),
        "code_size": 343,
        "external_vertices": 48 * 343,
        "coset_blocking_hist": hist,
        "min_blocking_degree": min_deg,
        "max_2_to_3_pool": 0 if min_deg >= 3 else -1,
    }


def audit_door3_clean_lin() -> dict:
    """Zero-shared-code verification of Thm CLEAN-LIN on raw matrix A from best_w2_23_14.json."""
    path = "/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_23_14.json"
    with open(path) as f:
        raw = json.load(f)
    A = np.array(raw["A"], dtype=np.int32)  # shape (9, 14)
    assert A.shape == (9, 14)

    # Independently enumerate ALL (3^14 - 1)/2 = 2,391,484 projective ternary vectors delta in {-1,0,1}^14 \ {0}
    # Split into prefix of 7 coords (3^7 = 2,187) and suffix of 7 coords (3^7 = 2,187), vectorized!
    # Projective canonical rule: first nonzero coordinate is +1.
    # For prefix != 0: keep only canonical prefixes ((3^7 - 1)/2 = 1,093) paired with ALL 2,187 suffixes -> 2,390,391.
    # For prefix == 0: keep only canonical suffixes (1,093) -> total 2,391,484!
    T7 = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int8)  # 2187 x 7
    canon_mask = []
    for row in T7:
        nz = np.nonzero(row)[0]
        canon_mask.append(len(nz) > 0 and row[nz[0]] == 1)
    T7_canon = T7[np.array(canon_mask)]  # 1093 x 7
    assert len(T7_canon) == (3 ** 7 - 1) // 2

    A_left = A[:, :7].T   # (7, 9)
    A_right = A[:, 7:].T  # (7, 9)
    S_left_canon = (T7_canon.astype(np.int32) @ A_left) % 7   # (1093, 9)
    S_right_all = (T7.astype(np.int32) @ A_right) % 7         # (2187, 9)
    S_right_canon = (T7_canon.astype(np.int32) @ A_right) % 7 # (1093, 9)

    bad_deltas = []
    bad_fulls = []
    total_checked = 0

    # Case 1: prefix == 0, suffix canonical (1,093)
    total_checked += len(T7_canon)
    is_bad = np.all((S_right_canon <= 1) | (S_right_canon == 6), axis=1)
    for idx in np.where(is_bad)[0]:
        delta = np.concatenate([np.zeros(7, dtype=np.int32), T7_canon[idx].astype(np.int32)])
        p_part = (-S_right_canon[idx]) % 7
        p_signed = np.where(p_part == 6, -1, p_part)
        bad_deltas.append(delta)
        bad_fulls.append(np.concatenate([p_signed, delta]))

    # Case 2: prefix canonical (1,093) x suffix all (2,187)
    for i in range(len(T7_canon)):
        comb = (S_left_canon[i][None, :] + S_right_all) % 7  # (2187, 9)
        total_checked += len(T7)
        mask_b = np.all((comb <= 1) | (comb == 6), axis=1)
        for j in np.where(mask_b)[0]:
            delta = np.concatenate([T7_canon[i].astype(np.int32), T7[j].astype(np.int32)])
            p_part = (-comb[j]) % 7
            p_signed = np.where(p_part == 6, -1, p_part)
            bad_deltas.append(delta)
            bad_fulls.append(np.concatenate([p_signed, delta]))

    assert total_checked == (3 ** 14 - 1) // 2 == 2391484
    n_bad = len(bad_deltas)
    # Verify EVERY bad_full satisfies [I_9 | A] @ full == 0 mod 7 and lies in {-1, 0, 1}^23!
    H_full = np.hstack([np.eye(9, dtype=np.int32), A])
    for v in bad_fulls:
        assert np.all((H_full @ v) % 7 == 0)
        assert np.all(np.abs(v) <= 1) and np.any(v != 0)

    # Compute exact F_7 rank and linear relations among the 7 bad_deltas (in F_7^14)
    # Using exact mod-7 Gaussian elimination!
    M_bad = (np.array(bad_deltas, dtype=np.int32) % 7)  # (n_bad, 14)

    def f7_rank_and_basis(rows):
        R = rows.copy() % 7
        m, nc = R.shape
        piv_rows = []
        piv_cols = []
        r = 0
        for c in range(nc):
            piv = -1
            for i in range(r, m):
                if R[i, c] % 7 != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            if piv != r:
                R[[r, piv]] = R[[piv, r]]
            inv = pow(int(R[r, c]), 5, 7)
            R[r] = (R[r] * inv) % 7
            for i in range(m):
                if i != r and R[i, c] != 0:
                    R[i] = (R[i] - R[i, c] * R[r]) % 7
            piv_cols.append(c)
            r += 1
        return r, piv_cols

    rank_bad, _ = f7_rank_and_basis(M_bad)
    # Express all 7 bad vectors in a 5-vector independent subset basis over F_7!
    basis_idxs = []
    for i in range(n_bad):
        cand = M_bad[basis_idxs + [i]]
        rk, _ = f7_rank_and_basis(cand)
        if rk > len(basis_idxs):
            basis_idxs.append(i)
    assert len(basis_idxs) == rank_bad == 5

    # Solve B^T c = v mod 7 for each of the 7 bad vectors
    B_mat = M_bad[basis_idxs]  # (5, 14)
    # Find 5 pivot columns of B_mat
    _, pcols = f7_rank_and_basis(B_mat)
    B_sq = B_mat[:, pcols].T % 7  # (5, 5)
    # Invert B_sq mod 7
    aug = np.hstack([B_sq, np.eye(5, dtype=np.int32)])
    for c in range(5):
        piv = next(i for i in range(c, 5) if aug[i, c] % 7 != 0)
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), 5, 7)
        aug[c] = (aug[c] * inv) % 7
        for i in range(5):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    B_inv = aug[:, 5:] % 7

    gens_5d = []
    for i in range(n_bad):
        coeff = (B_inv @ (M_bad[i, pcols] % 7)) % 7
        # Verify exact reconstruction on ALL 14 coords!
        assert np.array_equal((coeff @ B_mat) % 7, M_bad[i] % 7)
        gens_5d.append([int(x) for x in coeff])

    # Check if there is an exact triangle {+-g_a, +-g_b, +-(g_a +- g_b)} among the 7 generators!
    gen_set = {tuple(g) for g in gens_5d} | {tuple((-np.array(g)) % 7) for g in gens_5d}
    triangles = []
    for i in range(n_bad):
        for j in range(i + 1, n_bad):
            for sg in (1, -1):
                s_vec = tuple(int(x) for x in ((np.array(gens_5d[i]) + sg * np.array(gens_5d[j])) % 7))
                if s_vec in gen_set:
                    triangles.append((i, j, sg, s_vec))

    # Compute exact Cayley graph eigenvalues on F_7^5 (size 7^5 = 16,807) via 5D FFT!
    # Adjacency indicator on F_7^5 has +1 at +-g for all 7 generators (14-regular!)
    adj_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for g in gens_5d:
        adj_grid[tuple(g)] = 1.0
        adj_grid[tuple((-np.array(g)) % 7)] = 1.0
    deg_cay = int(np.sum(adj_grid))
    evals = np.fft.fftn(adj_grid).real.ravel()
    lmin = float(np.min(evals))
    lmax = float(np.max(evals))
    hoffman_ratio = (-lmin) / (deg_cay - lmin)
    ub_rate = (hoffman_ratio * (7.0 ** 14)) ** (1.0 / 23.0)

    return {
        "total_proj_checked": total_checked,
        "n_bad": n_bad,
        "u_wts": sorted(int(np.sum(v != 0)) for v in bad_deltas),
        "full_wts": sorted(int(np.sum(v != 0)) for v in bad_fulls),
        "bad_span_rank_F7": rank_bad,
        "gens_5d_in_basis": gens_5d,
        "n_triangle_relations": len(triangles),
        "cayley_degree": deg_cay,
        "cayley_lmax": lmax,
        "cayley_lmin": lmin,
        "hoffman_ratio": hoffman_ratio,
        "cleaning_ub_rate": ub_rate,
    }


# =============================================================================
# DOOR 4: Thm RD-1, Opus Door 7b (C_7^7_chiral_3426), Gate F N2/N3 LP
# =============================================================================

def audit_door4_rd1_and_rounding() -> dict:
    # Exact #725 slice formula check & rho_rms(C_5, C_7)
    res_params = {}
    for q in (5, 7):
        c1 = math.cos(math.pi / q)
        th = q * c1 / (1.0 + c1)
        r1 = th / q
        gq = q / (2.0 * (1.0 + c1))
        G1 = np.array([(th + 2.0 * gq * math.cos(2.0 * math.pi * ((q - 1) // 2) * d / q)) / q for d in range(q)])
        G1[0] = 1.0
        G1[1] = 0.0
        G1[-1] = 0.0
        H1 = np.zeros(q)
        H1[0] = 1.0 - G1[0] + r1
        for d in range(1, q):
            H1[d] = -G1[d] + r1
        eta = H1 / r1
        # Check #725 slice formula on n = 3 against direct Fourier G_3^{flat}:
        coords3 = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int32)
        G3_slice = (r1 ** 3) - H1[coords3[:, 0]] * H1[coords3[:, 1]] * H1[coords3[:, 2]]
        G3_slice[0] = 1.0
        # Direct Fourier of G_3^{flat}: hat_G(0) = th^3, hat_G(xi) = 1 - (1 - gq)^{#stop(xi)} for xi != 0
        h_stop = (q - 1) // 2
        hat_G = np.zeros((q, q, q), dtype=np.float64)
        for x0, x1, x2 in itertools.product(range(q), repeat=3):
            if (x0, x1, x2) == (0, 0, 0):
                hat_G[0, 0, 0] = th ** 3
            else:
                k_stop = sum(1 for x in (x0, x1, x2) if min(x, q - x) == h_stop)
                hat_G[x0, x1, x2] = 1.0 - ((1.0 - gq) ** k_stop)
        G3_fft = np.fft.ifftn(hat_G).real.ravel()
        slice_err = float(np.max(np.abs(G3_slice - G3_fft)))
        rho_rms = math.sqrt(float(np.sum(eta ** 2)) / q)
        res_params[f"C{q}"] = {
            "r1": r1,
            "H1": H1.tolist(),
            "eta": eta.tolist(),
            "slice_formula_max_err_n3": slice_err,
            "rho_rms": rho_rms,
        }

    # Independent sequential rounding replay on C_5^4 (625v) and C_7^3 (343v)
    def run_rounding(q, n, betas, n_trials=25, seed=2026):
        rng = np.random.default_rng(seed)
        N = q ** n
        eta1 = np.array(res_params[f"C{q}"]["eta"], dtype=np.float64)
        coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int32)
        # Precompute pairwise g(u - v) = 1 - eta^n(u - v) as N x N matrix (625x625 = 3MB!)
        diffs = (coords[:, None, :] - coords[None, :, :]) % q
        g_mat = 1.0 - np.prod(eta1[diffs], axis=2)  # 0 on edges and diagonal!
        non_adj = g_mat > 1e-12

        out_b = {}
        for beta in betas:
            sizes = []
            for _ in range(n_trials):
                # Pick first vertex uniformly
                v0 = int(rng.integers(0, N))
                S = [v0]
                alive = non_adj[v0].copy()
                log_w = np.log(np.maximum(g_mat[v0], 1e-300))
                while np.any(alive):
                    cand = np.where(alive)[0]
                    if beta == 0.0:
                        pick = int(cand[rng.integers(0, len(cand))])
                    elif beta == float("inf"):
                        # Zero-T MAP: argmax log_w[cand] with random tie-break
                        lw = log_w[cand]
                        mx = np.max(lw)
                        ties = cand[lw >= mx - 1e-12]
                        pick = int(ties[rng.integers(0, len(ties))])
                    else:
                        lw = beta * log_w[cand]
                        lw -= np.max(lw)
                        probs = np.exp(lw)
                        probs /= np.sum(probs)
                        pick = int(rng.choice(cand, p=probs))
                    S.append(pick)
                    alive &= non_adj[pick]
                    if np.any(alive):
                        log_w[alive] += np.log(np.maximum(g_mat[pick, alive], 1e-300))
                sizes.append(len(S))
            out_b[str(beta)] = {"mean": float(np.mean(sizes)), "max": int(np.max(sizes)), "min": int(np.min(sizes))}

        # Also balanced slice-sequential MAP on C_5^4 (choose 1 slice at a time along coord 0, maxing slice product!)
        if q == 5 and n == 4:
            slice_sizes = []
            for _ in range(n_trials):
                S = []
                alive = np.ones(N, dtype=bool)
                log_w = np.zeros(N, dtype=np.float64)
                # Round-robin across coord-0 slices (0..4) choosing MAP vertex in current slice
                sl_order = rng.permutation(q).tolist()
                idx_sl = 0
                while np.any(alive):
                    picked_any = False
                    for step in range(q):
                        s_val = sl_order[(idx_sl + step) % q]
                        cand = np.where(alive & (coords[:, 0] == s_val))[0]
                        if len(cand) > 0:
                            lw = log_w[cand]
                            mx = np.max(lw)
                            ties = cand[lw >= mx - 1e-12]
                            pick = int(ties[rng.integers(0, len(ties))])
                            S.append(pick)
                            alive &= non_adj[pick]
                            if np.any(alive):
                                log_w[alive] += np.log(np.maximum(g_mat[pick, alive], 1e-300))
                            idx_sl = (idx_sl + step + 1) % q
                            picked_any = True
                            break
                    if not picked_any:
                        break
                slice_sizes.append(len(S))
            out_b["slice_MAP"] = {"mean": float(np.mean(slice_sizes)), "max": int(np.max(slice_sizes))}
        return out_b

    rnd_c5_4 = run_rounding(5, 4, [0.0, 1.0, 6.0, float("inf")], n_trials=25, seed=101)
    rnd_c7_3 = run_rounding(7, 3, [0.0, 1.0, float("inf")], n_trials=25, seed=102)
    return {
        "slice_and_rho_rms": res_params,
        "rounding_C5_4": rnd_c5_4,
        "rounding_C7_3": rnd_c7_3,
    }


def audit_door4_chiral_3426() -> dict:
    """Zero-shared-code check of Opus Door 7b on raw C_7^7_chiral_3426 witness."""
    path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_chiral_surge.txt"
    verts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = [int(x) for x in s.replace(",", " ").split()]
            assert len(parts) == 7 and all(0 <= x < 7 for x in parts)
            verts.append(parts)
    V = np.array(verts, dtype=np.int32)
    M = len(V)
    assert M == 3426

    # Build 7D indicator grid on Z_7^7 (size 7^7 = 823,543 -> ~6.5 MB!)
    grid = np.zeros((7,) * 7, dtype=np.float64)
    grid[tuple(V.T)] = 1.0
    assert int(np.sum(grid)) == M, "Duplicate vertices in witness!"

    # Exact autocorrelation r_C(u) = #{(x, y) in C x C : x - y = u mod 7} via 7D FFT!
    f_hat = np.fft.fftn(grid)
    auto = np.round(np.fft.ifftn(np.abs(f_hat) ** 2).real).astype(np.int64)
    assert auto[(0,) * 7] == M
    assert int(np.sum(auto)) == M * M

    # Verify ZERO edges: check all 3^7 - 1 = 2,186 nonzero vectors in {0, 1, 6}^7!
    edge_sum = 0
    for off in itertools.product((0, 1, 6), repeat=7):
        if off == (0,) * 7:
            continue
        edge_sum += int(auto[off])
    assert edge_sum == 0, f"NOT AN INDEPENDENT SET! edge_sum={edge_sum}"

    # Build exact P_mm on Z_7^7 (non-edges only vs full u != 0 vs including u = 0)
    c1 = math.cos(math.pi / 7.0)
    th7 = 7.0 * c1 / (1.0 + c1)
    r1 = th7 / 7.0
    gq = 7.0 / (2.0 * (1.0 + c1))
    G1 = np.array([(th7 + 2.0 * gq * math.cos(6.0 * math.pi * d / 7.0)) / 7.0 for d in range(7)])
    G1[0], G1[1], G1[6] = 1.0, 0.0, 0.0
    H1 = -G1 + r1
    H1[0] = r1  # since 1 - G1(0) + r1 = r1
    # Tensor outer product H1^{otimes 7}
    H7 = H1.copy()
    for _ in range(6):
        H7 = np.multiply.outer(H7, H1)
    G7_flat = (r1 ** 7) - H7
    G7_flat[(0,) * 7] = 1.0

    # Check non-edge mask
    non_edge_mask = G7_flat > 1e-12
    non_edge_mask[(0,) * 7] = False
    n_non_edges = int(np.sum(non_edge_mask))
    assert n_non_edges == 7 ** 7 - 3 ** 7

    # Empirical pair-difference distribution P_C on u != 0 (normalized over M*(M-1)) AND including u=0 (over M^2)
    # Wait: on non-edges u != 0:
    P_C_nz = auto[non_edge_mask].astype(np.float64) / float(M * (M - 1))
    P_mm_nz = G7_flat[non_edge_mask]
    P_mm_nz = P_mm_nz / np.sum(P_mm_nz)

    # Also including u = 0 (since sum_u G7_flat(u) = th7^7, P_mm_full = G7_flat / th7^7)
    full_mask = non_edge_mask.copy()
    full_mask[(0,) * 7] = True
    P_C_full = auto[full_mask].astype(np.float64) / float(M * M)
    P_mm_full = G7_flat[full_mask] / np.sum(G7_flat[full_mask])

    def kl_div(p, q):
        pos = p > 0
        return float(np.sum(p[pos] * np.log(p[pos] / q[pos])))

    def rel_l2(p, q):
        return float(np.linalg.norm(p - q) / np.linalg.norm(q))

    supp_pct = 100.0 * float(np.sum(auto[non_edge_mask] > 0)) / float(n_non_edges)
    pos_nz = P_C_nz > 0
    ent_nz_per_d = -float(np.sum(P_C_nz[pos_nz] * np.log(P_C_nz[pos_nz]))) / 7.0

    # Also compute N2/N3 (s=1, d7=2 vs d7=3)!
    # A non-edge has s=1, d7=2 iff exactly one coord is in {2,5} and all other 6 coords are in {0,1,6}
    # A non-edge has s=1, d7=3 iff exactly one coord is in {3,4} and all other 6 coords are in {0,1,6}
    n2_cnt = 0
    n3_cnt = 0
    for j in range(7):
        sl_e = [slice(None)] * 7
        # Wait: sum over {0,1,6} on 6 coords, {2,5} or {3,4} on coord j
        idx_small = [0, 1, 6]
        grid_j = np.take(auto, [2, 5], axis=j)
        grid_j3 = np.take(auto, [3, 4], axis=j)
        for ax in range(7):
            if ax != j:
                grid_j = np.take(grid_j, idx_small, axis=ax)
                grid_j3 = np.take(grid_j3, idx_small, axis=ax)
        n2_cnt += int(np.sum(grid_j))
        n3_cnt += int(np.sum(grid_j3))

    # Cross-check Audit A (A38-3): random greedy MIS in C_7^7 vs P_mm!
    # Fast vectorized greedy MIS on Z_7^7 (823,543 vertices) using 3^7 = 2,187 closed-neighborhood shifts!
    rng_g = np.random.default_rng(202638)
    pows7 = np.array([7 ** (6 - j) for j in range(7)], dtype=np.int32)
    nb_shifts = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int32)  # (2187, 7)
    alive = np.ones((7,) * 7, dtype=bool)
    order = rng_g.permutation(7 ** 7)
    greedy_verts = []
    for flat_idx in order:
        c = []
        rem = int(flat_idx)
        for j in range(7):
            c.append(rem // int(pows7[j]))
            rem %= int(pows7[j])
        tc = tuple(c)
        if not alive[tc]:
            continue
        greedy_verts.append(c)
        # Kill closed neighborhood
        nb = (np.array(c, dtype=np.int32)[None, :] + nb_shifts) % 7
        alive[tuple(nb.T)] = False
    Vg = np.array(greedy_verts, dtype=np.int32)
    Mg = len(Vg)
    grid_g = np.zeros((7,) * 7, dtype=np.float64)
    grid_g[tuple(Vg.T)] = 1.0
    auto_g = np.round(np.fft.ifftn(np.abs(np.fft.fftn(grid_g)) ** 2).real).astype(np.int64)
    P_g_nz = auto_g[non_edge_mask].astype(np.float64) / float(Mg * (Mg - 1))
    kl_greedy_nz_per_d = kl_div(P_g_nz, P_mm_nz) / 7.0
    relL2_greedy_nz = rel_l2(P_g_nz, P_mm_nz)
    supp_greedy_pct = 100.0 * float(np.sum(auto_g[non_edge_mask] > 0)) / float(n_non_edges)

    return {
        "M": M,
        "edge_violations": edge_sum,
        "n_non_edges": n_non_edges,
        "diff_support_pct": supp_pct,
        "KL_per_d_nz": kl_div(P_C_nz, P_mm_nz) / 7.0,
        "relL2_nz": rel_l2(P_C_nz, P_mm_nz),
        "KL_per_d_full": kl_div(P_C_full, P_mm_full) / 7.0,
        "relL2_full": rel_l2(P_C_full, P_mm_full),
        "ent_nz_per_d": ent_nz_per_d,
        "N2_over_N3": n2_cnt / float(n3_cnt),
        "cross_check_A38_3_random_greedy_MIS": {
            "M_greedy": Mg,
            "diff_support_pct": supp_greedy_pct,
            "KL_per_d_nz": kl_greedy_nz_per_d,
            "relL2_nz": relL2_greedy_nz,
        },
    }


def audit_door4_gatef_n2_n3_lp() -> dict:
    """Zero-shared-code B_d-orbit LP on C_7^{1..5} over the theta'-optimal face C_{theta'}:
    1) Minimize N2/N3 over C_{theta'}(C_7^d) for d = 1..5 (check [2.246980, 1.554958, 1.094355, 0.806706, 0.583914])
    2) Maximize sum x(u) subject to Schrijver theta' constraints + N2 <= 1.40 * N3 (check exact snap-back to theta^d at d* = 3!)
    """
    c1 = math.cos(math.pi / 7.0)
    th7 = 7.0 * c1 / (1.0 + c1)
    # 1D cosine matrix C[a, b] for orbit types a, b in {0, 1, 2, 3} (where 0->size 1, 1,2,3->size 2):
    # Sum over orbit b of cos(2pi * a * u / 7):
    #   b=0: 1
    #   b=1: 2 cos(2pi a / 7)
    #   b=2: 2 cos(4pi a / 7)
    #   b=3: 2 cos(6pi a / 7)
    mult1 = np.array([1, 2, 2, 2], dtype=np.float64)
    K1 = np.zeros((4, 4), dtype=np.float64)
    for a in range(4):
        K1[a, 0] = 1.0
        for b in (1, 2, 3):
            K1[a, b] = 2.0 * math.cos(2.0 * math.pi * a * b / 7.0)

    out = {}
    for d in range(1, 6):
        # B_d orbits of Z_7^d are 4-tuples (n0, n1, n2, n3) summing to d
        orbits = []
        for n0 in range(d + 1):
            for n1 in range(d - n0 + 1):
                for n2 in range(d - n0 - n1 + 1):
                    n3 = d - n0 - n1 - n2
                    orbits.append((n0, n1, n2, n3))
        n_orb = len(orbits)

        # Orbit sizes: d! / (n0! n1! n2! n3!) * 2^{n1+n2+n3}
        orb_sizes = np.array([
            math.factorial(d) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3))
            * (2 ** (n1 + n2 + n3))
            for (n0, n1, n2, n3) in orbits
        ], dtype=np.float64)
        assert int(round(np.sum(orb_sizes))) == 7 ** d

        # Exact B_d-symmetrized DFT matrix F[xi_orb, u_orb] = sum_{u in u_orb} cos(2pi xi . u / 7)
        # Wait: by multinomial expansion, for fixed xi of type (k0, k1, k2, k3),
        # we sum over all assignments of u's coordinates (u_type in {0,1,2,3}) to xi's 4 groups!
        # Let's compute F[xi_orb, u_orb] via generating polynomial in 4 variables (t0, t1, t2, t3):
        # prod_{a=0}^3 (sum_{b=0}^3 K1[a, b] t_b)^{k_a} -> coeff of t_0^{n0} t_1^{n1} t_2^{n2} t_3^{n3}!!
        # Let's verify that!
        # For a fixed representative xi with k_a coords of type a (say a in {0,1,2,3}):
        # sum_{u in Z_7^d} (prod_j t_{type(u_j)}) cos(2pi xi.u / 7)
        #   = prod_{j=1}^d (sum_{u_j in Z_7} t_{type(u_j)} cos(2pi xi_j u_j / 7))
        #   = prod_{a=0}^3 (sum_{b=0}^3 K1[a, b] t_b)^{k_a}!!
        # That's 100% EXACT and takes 0.001s!
        orb_to_idx = {o: i for i, o in enumerate(orbits)}
        F = np.zeros((n_orb, n_orb), dtype=np.float64)
        for i_xi, (k0, k1, k2, k3) in enumerate(orbits):
            # Polynomial as dict: (n0,n1,n2,n3) -> coeff
            poly = {(0, 0, 0, 0): 1.0}
            for a, ka in enumerate((k0, k1, k2, k3)):
                for _ in range(ka):
                    new_poly = {}
                    for mon, coef in poly.items():
                        for b in range(4):
                            w = K1[a, b]
                            if abs(w) > 0:
                                nm = list(mon)
                                nm[b] += 1
                                tnm = tuple(nm)
                                new_poly[tnm] = new_poly.get(tnm, 0.0) + coef * w
                    poly = new_poly
            for mon, coef in poly.items():
                F[i_xi, orb_to_idx[mon]] = coef

        # Non-edge orbits: n2 + n3 >= 1; origin orbit: (d, 0, 0, 0); edge orbits: n2 == 0 and n3 == 0 and n1 >= 1
        idx_zero = orb_to_idx[(d, 0, 0, 0)]
        ne_idxs = [i for i, (n0, n1, n2, n3) in enumerate(orbits) if (n2 + n3) >= 1]
        # Let variable z_j = orb_sizes[j] * x(u_j) for j in ne_idxs (so total sum = 1 + sum z_j = theta^d!)
        # Wait: F[i_xi, j] * x(u_j) = (F[i_xi, j] / orb_sizes[j]) * z_j!
        # Verify with G_d^{flat}: sum_j F[i_xi, j] * x_flat(j) >= 0!
        F_ne = F[:, ne_idxs] / orb_sizes[None, ne_idxs]  # (n_orb, n_ne)
        c_zero = F[:, idx_zero]  # = 1.0 for all xi

        # Identify N2 orbits (n2 == 1, n3 == 0) and N3 orbits (n2 == 0, n3 == 1) inside ne_idxs
        w_N2 = np.array([1.0 if (orbits[j][2] == 1 and orbits[j][3] == 0) else 0.0 for j in ne_idxs])
        w_N3 = np.array([1.0 if (orbits[j][2] == 0 and orbits[j][3] == 1) else 0.0 for j in ne_idxs])

        # Task 1: Minimize N2 / N3 over C_{theta'} = { z >= 0 : sum z = th7^d - 1, c_zero + F_ne @ z >= 0 }
        # Charnes-Cooper fractional LP: let t > 0, y = t * z, with w_N3 @ y == 1:
        #   min w_N2 @ y
        #   s.t. y >= 0, t >= 0, w_N3 @ y == 1, sum(y) - (th7^d - 1)*t == 0, F_ne @ y + c_zero * t >= 0!
        n_ne = len(ne_idxs)
        c_obj = np.concatenate([w_N2, [0.0]])
        A_eq = np.vstack([
            np.concatenate([w_N3, [0.0]]),
            np.concatenate([np.ones(n_ne), [-(th7 ** d - 1.0)]]),
        ])
        b_eq = np.array([1.0, 0.0])
        A_ub = -np.hstack([F_ne, c_zero[:, None]])
        b_ub = np.zeros(n_orb)
        res1 = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        assert res1.success, f"LP1 failed at d={d}: {res1.message}"
        min_n2_n3 = float(res1.fun)

        # Task 2: Maximize 1 + sum(z) subject to z >= 0, c_zero + F_ne @ z >= 0, AND (w_N2 - 1.40 * w_N3) @ z <= 0
        A_ub2 = np.vstack([-F_ne, (w_N2 - 1.40 * w_N3)[None, :]])
        b_ub2 = np.concatenate([c_zero, [0.0]])
        res2 = linprog(-np.ones(n_ne), A_ub=A_ub2, b_ub=b_ub2, bounds=(0, None), method="highs")
        assert res2.success, f"LP2 failed at d={d}: {res2.message}"
        max_th_140 = 1.0 - float(res2.fun)

        out[f"d={d}"] = {
            "n_orbits": n_orb,
            "theta_d": th7 ** d,
            "min_N2_over_N3_on_face": min_n2_n3,
            "max_val_with_N2_le_1p40_N3": max_th_140,
            "gap_to_theta_d": (th7 ** d) - max_th_140,
        }
    return out


def main():
    t0 = time.time()
    print("=== AUDIT B PART 3: DOORS 3 & 4 (ZERO SHARED CODE) ===", flush=True)

    print("[1] Door 3: Thm H6-BALANCE & H6-PORT-SCALING (exact CLARABEL weighted Lovasz)...", flush=True)
    d3_h6 = audit_door3_h6_balance()
    for k, v in d3_h6.items():
        print(f"    {k:18s}: theta_w={v['theta_w']:.8f}, rate={v['rate']:.8f}, lift={v.get('lift_Delta', 0.0):.8f}", flush=True)

    print("[2] Door 3: Thm RIGID-343 (exact 48-coset blocking histogram on B_343 in Z_7^5)...", flush=True)
    d3_rig = audit_door3_rigid_343()
    print(f"    min_deg={d3_rig['min_blocking_degree']}, hist={d3_rig['coset_blocking_hist']}, max_2to3={d3_rig['max_2_to_3_pool']}", flush=True)

    print("[3] Door 3: Thm CLEAN-LIN (exact 2,391,484-vector ternary enum on best_w2_23_14.json)...", flush=True)
    d3_cl = audit_door3_clean_lin()
    print(f"    checked={d3_cl['total_proj_checked']}, n_bad={d3_cl['n_bad']}, u_wts={d3_cl['u_wts']}, "
          f"full_wts={d3_cl['full_wts']}, rank_F7={d3_cl['bad_span_rank_F7']}, triangles={d3_cl['n_triangle_relations']}", flush=True)
    print(f"    Cayley(F_7^5, 14): lmin={d3_cl['cayley_lmin']:.6f}, Hoffman={d3_cl['hoffman_ratio']:.6f}, UB={d3_cl['cleaning_ub_rate']:.6f}", flush=True)

    print("[4] Door 4: #725 slice formula + Thm RD-1 (rho_rms + C_5^4 & C_7^3 rounding)...", flush=True)
    d4_rd = audit_door4_rd1_and_rounding()
    for qk, qv in d4_rd["slice_and_rho_rms"].items():
        print(f"    {qk}: rho_rms={qv['rho_rms']:.6f}, slice_err_n3={qv['slice_formula_max_err_n3']:.2e}", flush=True)
    print(f"    C_5^4 rounding: {d4_rd['rounding_C5_4']}", flush=True)
    print(f"    C_7^3 rounding: {d4_rd['rounding_C7_3']}", flush=True)

    print("[5] Door 4: Opus Door 7b (C_7^7_chiral_3426 exact 7D FFT audit)...", flush=True)
    d4_ch = audit_door4_chiral_3426()
    print(f"    M={d4_ch['M']}, edges={d4_ch['edge_violations']}, supp={d4_ch['diff_support_pct']:.2f}%, "
          f"KL/7(nz)={d4_ch['KL_per_d_nz']:.6f}, relL2(nz)={d4_ch['relL2_nz']:.4f}, "
          f"KL/7(full)={d4_ch['KL_per_d_full']:.6f}, relL2(full)={d4_ch['relL2_full']:.4f}, "
          f"ent/7={d4_ch['ent_nz_per_d']:.4f}, N2/N3={d4_ch['N2_over_N3']:.4f}", flush=True)

    print("[6] Door 4: Gate F B_d-orbit LP (min N2/N3 on C_theta' & snap-back at d*=3)...", flush=True)
    d4_lp = audit_door4_gatef_n2_n3_lp()
    for dk, dv in d4_lp.items():
        print(f"    {dk}: min_N2/N3={dv['min_N2_over_N3_on_face']:.6f}, "
              f"max_val(<=1.40)={dv['max_val_with_N2_le_1p40_N3']:.6f} vs th^d={dv['theta_d']:.6f} (gap={dv['gap_to_theta_d']:.2e})", flush=True)

    out = {
        "elapsed_sec": time.time() - t0,
        "door3_h6_balance": d3_h6,
        "door3_rigid_343": d3_rig,
        "door3_clean_lin": d3_cl,
        "door4_rd1_rounding": d4_rd,
        "door4_chiral_3426": d4_ch,
        "door4_gatef_lp": d4_lp,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase3_audit/audit_b_d3_d4_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== DONE Part 3 in {time.time() - t0:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
