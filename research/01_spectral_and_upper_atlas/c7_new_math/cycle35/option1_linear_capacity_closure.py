#!/home/callard/shannon/.venv/bin/python
"""Cycle 35 — Option 1 Track 1A:
Linear Capacity Theta_lin(C_7) < theta(C_7) Closure:
1. Exact dual-code diagnostics (active-free, min_dual_wt, weight spectrum, matroid connectivity)
2. Exact Subspace-Glue Fourier Contraction on U_{AF,glue}^{(3)} (n=21, dim=14) in O(7^5)
3. Exact Factor-Graph Variable Elimination + Alternating Conditional-Overlap Deconflicted Dual
4. Automated Cover-Extraction + Expander (W2-19 Dual-Coset Hoffman) Dichotomy Suite.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
COS_TAB = np.cos(2.0 * math.pi * np.arange(7) / 7.0)


def f7_rank(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def f7_nullspace(H: np.ndarray) -> np.ndarray:
    m, n = H.shape
    if m == 0:
        return np.eye(n, dtype=int)
    A = (H.copy() % 7).astype(int)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f_col in free:
        vec = np.zeros(n, dtype=int)
        vec[f_col] = 1
        for row_idx, p_col in enumerate(pivots):
            vec[p_col] = (-A[row_idx, f_col]) % 7
        basis.append(vec)
    B = np.array(basis, dtype=int) if basis else np.zeros((0, n), dtype=int)
    if len(B) > 0:
        assert np.all((H @ B.T) % 7 == 0)
    return B


def inspect_linear_code(H: np.ndarray, name: str = "") -> dict:
    """Exact dual-code diagnostics for U = null(H) <= F_7^n (requires m <= 6)."""
    m, n = H.shape
    rank_H = f7_rank(H)
    dim_U = n - rank_H
    assert m == rank_H, f"{name}: H not full row rank ({rank_H} < {m})"
    assert m <= 6, f"m={m} too large for dual enumeration"
    coeffs = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)[1:]
    dual_words = (coeffs @ H) % 7  # (7^m - 1, n)
    wts = np.sum(dual_words != 0, axis=1)
    min_dual_wt = int(np.min(wts))
    wt_dist = {int(k): int(v) for k, v in sorted(Counter(wts.tolist()).items())}
    has_34 = np.any((dual_words == 3) | (dual_words == 4), axis=1)
    active_free = bool(np.all(has_34))
    has_2345 = np.any((dual_words >= 2) & (dual_words <= 5), axis=1)
    non_edge_everywhere = bool(np.all(has_2345))

    # Connected matroid check via bipartite component on (rowspace generators / column supports):
    # Matroid M(H) is disconnected iff columns [n] partition into A | B with rank(H[:,A]) + rank(H[:,B]) == rank_H.
    # For small n <= 16, exact union-find on supports of circuits (or dual codewords of minimal support):
    # Simple exact certificate: check minimal-weight/elementary dual codewords cover or test all subsets if n<=14.
    adj = [set() for _ in range(n)]
    for v in dual_words:
        nz = np.where(v != 0)[0]
        if len(nz) >= 2:
            c0 = int(nz[0])
            for c in nz[1:]:
                adj[c0].add(int(c))
                adj[int(c)].add(c0)
    # Wait: if U has a bridge/decomposable partition (A, B), is there always NO dual word straddling?
    # Yes: rowspace splits into R_A + R_B iff dual codewords don't connect A and B? Wait: what if a sum v_A + v_B is in dual_words!
    # Wait: v_A + v_B connects A and B in dual_words even if M(H) is disconnected!
    # Exact matroid connectivity check for n <= 15 (check bipartition rank additivity):
    matroid_connected = None
    if n <= 14:
        matroid_connected = True
        for mask in range(1, (1 << n) - 1):
            # avoid symmetric duplicate masks
            if mask & 1 == 0:
                continue
            A_cols = [i for i in range(n) if (mask >> i) & 1]
            B_cols = [i for i in range(n) if not ((mask >> i) & 1)]
            if f7_rank(H[:, A_cols]) + f7_rank(H[:, B_cols]) == rank_H:
                matroid_connected = False
                break

    return {
        "name": name,
        "n": int(n),
        "m": int(m),
        "dim_U": int(dim_U),
        "min_dual_wt": min_dual_wt,
        "active_free": active_free,
        "non_edge_dual_everywhere": non_edge_everywhere,
        "matroid_connected": matroid_connected,
        "dual_wt_dist": wt_dist,
        "dual_words": dual_words,
    }


def enumerate_edges_mitm(H: np.ndarray) -> np.ndarray:
    """Exact meet-in-the-middle enumeration of E_bar(U) = U cap {0, 1, 6}^n (including 0)."""
    m, n = H.shape
    if n <= 10:
        pts = np.array(list(itertools.product((0, 1, 6), repeat=n)), dtype=int)
        return pts[np.all((pts @ H.T) % 7 == 0, axis=1)]
    nL = n // 2
    nR = n - nL
    HL = H[:, :nL]
    HR = H[:, nL:]
    L_pts = np.array(list(itertools.product((0, 1, 6), repeat=nL)), dtype=int)
    R_pts = np.array(list(itertools.product((0, 1, 6), repeat=nR)), dtype=int)
    synL = (L_pts @ HL.T) % 7
    synR = ((-R_pts) @ HR.T) % 7

    buckets = defaultdict(list)
    for i, s in enumerate(synL):
        buckets[tuple(s.tolist())].append(L_pts[i])

    chunks = []
    for j, s in enumerate(synR):
        key = tuple(s.tolist())
        if key in buckets:
            r_row = R_pts[j]
            L_arr = np.asarray(buckets[key], dtype=int)
            R_arr = np.broadcast_to(r_row, (len(L_arr), nR))
            chunks.append(np.hstack([L_arr, R_arr]))
    if not chunks:
        return np.zeros((0, n), dtype=int)
    return np.vstack(chunks)


def solve_conditional_dual_lp(
    H_sub: np.ndarray,
    free_coords: list[int],
    objective_weights_on_U_sub: np.ndarray | None = None,
) -> dict:
    """Solve d_sub on U_sub = null(H_sub) <= F_7^{n_s} satisfying:
      - d(0) = 1
      - d(u) = 0 whenever u has a non-edge coordinate OUTSIDE `free_coords`
      - FFT(d) >= 0 on Z_7^{dim_sub}.
    Maximize sum_{u in U_sub} obj_w[u] * d(u).
    """
    m_s, n_s = H_sub.shape
    B = f7_nullspace(H_sub) if m_s > 0 else np.eye(n_s, dtype=int)
    dim = B.shape[0]
    assert dim <= 5, f"Subblock dim={dim} > 5"
    # Keep dim==5 LP well-conditioned & fast: cap free_coords to <= 2 (strictly sound!)
    if dim == 5 and len(free_coords) > 2:
        free_coords = free_coords[:2]
    coeffs = np.array(list(itertools.product(range(7), repeat=dim)), dtype=int)
    U_pts = (coeffs @ B) % 7
    N_U = len(U_pts)
    req_coords = [c for c in range(n_s) if c not in free_coords]
    if req_coords:
        req_pts = U_pts[:, req_coords]
        is_allowed = np.all((req_pts == 0) | (req_pts == 1) | (req_pts == 6), axis=1)
    else:
        is_allowed = np.ones(N_U, dtype=bool)
    is_allowed[0] = False

    c_tuples = [tuple(c.tolist()) for c in coeffs]
    c_to_idx = {ct: i for i, ct in enumerate(c_tuples)}

    pairs = []
    seen = {0}
    for i in range(N_U):
        if is_allowed[i] and i not in seen:
            j = c_to_idx[tuple((-x) % 7 for x in c_tuples[i])]
            seen.add(i)
            seen.add(j)
            pairs.append((i, j))

    chi_reps = []
    chi_seen = set()
    for idx, ct in enumerate(c_tuples):
        if idx in chi_seen:
            continue
        chi_seen.add(idx)
        chi_seen.add(c_to_idx[tuple((-x) % 7 for x in ct)])
        chi_reps.append(coeffs[idx])
    chi_mat = np.array(chi_reps, dtype=int)
    n_chi = len(chi_mat)
    n_p = len(pairs)

    if objective_weights_on_U_sub is None:
        objective_weights_on_U_sub = np.ones(N_U, dtype=float)

    if n_p == 0:
        d_vec = np.zeros(N_U)
        d_vec[0] = 1.0
        d_hat0 = float(objective_weights_on_U_sub[0])
        return {
            "n": n_s,
            "dim": dim,
            "size_U": N_U,
            "n_vars": 0,
            "d_dual": d_vec,
            "U_pts": U_pts,
            "coeffs": coeffs,
            "B": B,
            "theta_ub_if_unweighted": float(N_U) / d_hat0,
            "d_hat0": d_hat0,
            "min_d_hat": 1.0,
        }

    A_ub = np.zeros((n_chi, n_p))
    obj_c = np.zeros(n_p)
    for p_idx, (i, j) in enumerate(pairs):
        ci = coeffs[i]
        vals = COS_TAB[(chi_mat @ ci) % 7]
        if i == j:
            A_ub[:, p_idx] = -vals
            obj_c[p_idx] = objective_weights_on_U_sub[i]
        else:
            A_ub[:, p_idx] = -2.0 * vals
            obj_c[p_idx] = objective_weights_on_U_sub[i] + objective_weights_on_U_sub[j]

    res = linprog(-obj_c, A_ub=A_ub, b_ub=np.ones(n_chi), bounds=(-1.0, 1.0), method="highs")
    assert res.success, f"Conditional dual LP failed: {res.message}"
    d_vec = np.zeros(N_U)
    d_vec[0] = 1.0
    for p_idx, (i, j) in enumerate(pairs):
        d_vec[i] = res.x[p_idx]
        d_vec[j] = res.x[p_idx]

    # Exact PSD verification across ALL 7^dim characters
    chi_all = (coeffs @ coeffs.T) % 7
    d_hat_all = COS_TAB[chi_all] @ d_vec
    min_d_hat = float(np.min(d_hat_all))
    assert min_d_hat >= -1e-8, f"Dual PSD check failed: min_d_hat={min_d_hat}"

    # Verify non-edge vanishing outside free_coords
    if req_coords:
        req_pts = U_pts[:, req_coords]
        nonedge_req = ~np.all((req_pts == 0) | (req_pts == 1) | (req_pts == 6), axis=1)
        assert np.max(np.abs(d_vec[nonedge_req])) < 1e-12

    d_hat0 = float(objective_weights_on_U_sub[0] - res.fun)
    return {
        "n": n_s,
        "dim": dim,
        "size_U": N_U,
        "n_vars": n_p,
        "d_dual": d_vec,
        "U_pts": U_pts,
        "coeffs": coeffs,
        "B": B,
        "theta_ub_if_unweighted": float(N_U) / d_hat0,
        "d_hat0": d_hat0,
        "min_d_hat": min_d_hat,
    }


def part2_subspace_glue_fourier_contraction() -> dict:
    """Exact O(7^5) Fourier contraction bound on U_{AF,glue}^{(3)} (n=21, dim=14)."""
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=int)
    v = np.array([1, 5, 3, 1, 4, 0, 0], dtype=int)

    # Optimal standard d_1 on U_1
    lp1 = solve_conditional_dual_lp(H1, free_coords=[])
    U1 = lp1["U_pts"]
    d1 = lp1["d_dual"]
    assert abs(lp1["theta_ub_if_unweighted"] ** (1.0 / 7.0) - 3.253636) < 1e-5

    # Coset sums S(s) = sum_{u in U1, v.u == s mod 7} d_1(u)
    s_idx = (U1 @ v) % 7
    S_vec = np.bincount(s_idx, weights=d1, minlength=7)
    # Exact DFT S_hat(t) = sum_s S(s) cos(2pi t s / 7) (since d_1 is even, S(s)==S(-s))
    assert np.max(np.abs(S_vec[1:] - S_vec[:0:-1])) < 1e-10
    S_hat = COS_TAB[np.outer(np.arange(7), np.arange(7)) % 7] @ S_vec
    assert np.min(S_hat) >= -1e-9

    # Exact identity: sum_{x in U_{AF,glue}^{(3)}} prod_{b=0}^2 d_1(x^{(b)})
    # = (1/7) * sum_{t=0}^6 S_hat(t) * S_hat(2t mod 7) * S_hat(3t mod 7)
    # Note: for t=1..6, {t, 2t, 3t} mod 7 has same product up to symmetry: wait just compute directly!
    denom_sum = 0.0
    for t in range(7):
        denom_sum += float(S_hat[t] * S_hat[(2 * t) % 7] * S_hat[(3 * t) % 7])
    denom = denom_sum / 7.0
    theta_glue_ub = float(7 ** 14) / denom
    rate_glue_ub = theta_glue_ub ** (1.0 / 21.0)

    # First verify this coset-Fourier formula against brute force on a small dim=2 toy block!
    H_toy = np.array([[1, 1, 2]], dtype=int)  # n=3, dim=2
    v_toy = np.array([1, 2, 1], dtype=int)
    lp_toy = solve_conditional_dual_lp(H_toy, free_coords=[])
    s_toy = (lp_toy["U_pts"] @ v_toy) % 7
    St_vec = np.bincount(s_toy, weights=lp_toy["d_dual"], minlength=7)
    St_hat = COS_TAB[np.outer(np.arange(7), np.arange(7)) % 7] @ St_vec
    fourier_toy_denom = sum(float(St_hat[t] * St_hat[(2 * t) % 7] * St_hat[(3 * t) % 7]) for t in range(7)) / 7.0
    # Brute force over U_toy^3 with sum (b+1) v_toy . x_b == 0 mod 7 (edges only since d_toy=0 on non-edges)
    E_toy_idx = np.where(np.all((lp_toy["U_pts"] == 0) | (lp_toy["U_pts"] == 1) | (lp_toy["U_pts"] == 6), axis=1))[0]
    brute_denom = 0.0
    for i0 in E_toy_idx:
        for i1 in E_toy_idx:
            for i2 in E_toy_idx:
                if (s_toy[i0] + 2 * s_toy[i1] + 3 * s_toy[i2]) % 7 == 0:
                    brute_denom += lp_toy["d_dual"][i0] * lp_toy["d_dual"][i1] * lp_toy["d_dual"][i2]
    assert abs(fourier_toy_denom - brute_denom) < 1e-10, f"Fourier identity mismatch: {fourier_toy_denom} vs {brute_denom}"

    # Also test: optimize d_1 on U_1 to maximize S_hat(0)^3 + 6 * (S_hat(1) * S_hat(2) * S_hat(3))
    # Linearized gradient step (Frank-Wolfe / sequential LP) around optimal d_1!
    best_denom = denom
    cur_S_hat = S_hat.copy()
    for step in range(4):
        # Gradient wrt S_hat(t) of (1/7)*sum_t S_hat(t)*S_hat(2t)*S_hat(3t):
        # Collect derivative wrt S_hat(r) for r in 0..6:
        grad_S_hat = np.zeros(7)
        for t in range(7):
            t1, t2, t3 = t, (2 * t) % 7, (3 * t) % 7
            grad_S_hat[t1] += cur_S_hat[t2] * cur_S_hat[t3] / 7.0
            grad_S_hat[t2] += cur_S_hat[t1] * cur_S_hat[t3] / 7.0
            grad_S_hat[t3] += cur_S_hat[t1] * cur_S_hat[t2] / 7.0
        # Backpropagate to S_vec: w(s) = sum_r grad_S_hat[r] * cos(2pi r s / 7)
        w_s = np.zeros(7)
        for s in range(7):
            w_s[s] = float(np.sum(grad_S_hat * COS_TAB[(np.arange(7) * s) % 7]))
        obj_w = w_s[s_idx]
        lp_step = solve_conditional_dual_lp(H1, free_coords=[], objective_weights_on_U_sub=obj_w)
        S_new = np.bincount(s_idx, weights=lp_step["d_dual"], minlength=7)
        S_hat_new = COS_TAB[np.outer(np.arange(7), np.arange(7)) % 7] @ S_new
        assert np.min(S_hat_new) >= -1e-9
        new_denom = sum(float(S_hat_new[t] * S_hat_new[(2 * t) % 7] * S_hat_new[(3 * t) % 7]) for t in range(7)) / 7.0
        # Evaluate midpoint convex combinations to prevent Frank-Wolfe overshoot!
        improved = False
        for alpha in (1.0, 0.5, 0.25, 0.1):
            cand_hat = (1.0 - alpha) * cur_S_hat + alpha * S_hat_new
            cand_denom = sum(float(cand_hat[t] * cand_hat[(2 * t) % 7] * cand_hat[(3 * t) % 7]) for t in range(7)) / 7.0
            if cand_denom > best_denom:
                best_denom = cand_denom
                cur_S_hat = cand_hat
                improved = True
        if not improved:
            break

    rate_glue_opt = (float(7 ** 14) / best_denom) ** (1.0 / 21.0)
    print(
        f"[Subspace-Glue U_AF,glue^(3) n=21, dim=14] "
        f"S_vec={[round(float(x),4) for x in S_vec]} | "
        f"S_hat={[round(float(x),4) for x in S_hat]} | "
        f"d1_std rate_UB={rate_glue_ub:.6f} (vs U1=3.253636) | opt_FW rate_UB={rate_glue_opt:.6f}"
    )
    return {
        "n": 21,
        "dim": 14,
        "toy_fourier_vs_brute_err": abs(fourier_toy_denom - brute_denom),
        "S_vec_std": [float(x) for x in S_vec],
        "S_hat_std": [float(x) for x in S_hat],
        "denom_std": float(denom),
        "rate_ub_std_d1": float(rate_glue_ub),
        "denom_opt_fw": float(best_denom),
        "rate_ub_opt_fw": float(rate_glue_opt),
    }


class DualFactorGraphEvaluator:
    """Exact factor-graph variable elimination over edge set
    E = {x in {0, 1, 6}^S : H_i x_{S_i} == 0 mod 7 for each block i}.
    Computes exact partition function Z = sum_{x in E} prod_i f_i(x_{S_i})
    AND exact cavity marginal tables M_k(u_{S_k}) = sum_{x in E : x_{S_k}=u} prod_{j != k} f_j(x_{S_j}).
    """

    def __init__(self, blocks: list[tuple[np.ndarray, list[int]]]):
        """blocks: list of (H_i, S_i) where H_i has shape (m_i, |S_i|)."""
        self.blocks = blocks
        self.t = len(blocks)
        all_coords = sorted({c for _, S in blocks for c in S})
        self.coords = all_coords
        self.n_S = len(all_coords)
        self.u_pts_list = []
        self.u_map_list = []
        self.edge_u_idx = []
        self.edge_u_pts = []
        for H_i, S_i in blocks:
            B_i = f7_nullspace(H_i) if H_i.shape[0] > 0 else np.eye(len(S_i), dtype=int)
            dim_i = B_i.shape[0]
            coeffs = np.array(list(itertools.product(range(7), repeat=dim_i)), dtype=int)
            U_i = (coeffs @ B_i) % 7
            self.u_pts_list.append(U_i)
            u_map = {tuple(u.tolist()): idx for idx, u in enumerate(U_i)}
            self.u_map_list.append(u_map)
            e_mask = np.all((U_i == 0) | (U_i == 1) | (U_i == 6), axis=1)
            e_pts = U_i[e_mask]
            self.edge_u_pts.append(e_pts)
            self.edge_u_idx.append(np.array([u_map[tuple(u.tolist())] for u in e_pts], dtype=int))

    def build_factor_tensors(self, d_list: list[np.ndarray]) -> list[tuple[list[int], np.ndarray]]:
        """Represent each block factor restricted to edge assignments {0,1,6}^{|S_i|} as dense tensor
        over axes S_i with domain size 3 per coordinate (values indexed 0->0, 1->1, 2->6).
        Only points x_{S_i} in U_i cap {0,1,6}^{|S_i|} get nonzero entry d_i(x_{S_i}).
        Wait: a tensor of shape (3,)*|S_i| for |S_i| <= 7 has at most 3^7 = 2187 entries! TINY!
        """
        val_to_3 = {0: 0, 1: 1, 6: 2}
        factors = []
        for b_idx, (_, S_i) in enumerate(self.blocks):
            shape = (3,) * len(S_i)
            T = np.zeros(shape, dtype=float)
            e_pts = self.edge_u_pts[b_idx]
            e_uidx = self.edge_u_idx[b_idx]
            d_i = d_list[b_idx]
            if len(e_pts) > 0:
                idx3 = tuple(np.vectorize(val_to_3.__getitem__)(e_pts[:, col]) for col in range(len(S_i)))
                T[idx3] = d_i[e_uidx]
            factors.append((list(S_i), T))
        return factors

    @staticmethod
    def contract_factors(factors: list[tuple[list[int], np.ndarray]], keep_coords: list[int] | None = None) -> tuple[list[int], np.ndarray]:
        """Min-fill greedy variable elimination on dense {0,1,6}-tensors."""
        keep_set = set(keep_coords) if keep_coords else set()
        pool = [(list(scope), T.copy()) for scope, T in factors]
        # Eliminate all coords not in keep_set
        elim_coords = sorted({c for scope, _ in pool for c in scope} - keep_set)
        while elim_coords:
            # Pick coordinate with minimum induced union size
            best_c = None
            best_cost = 10**18
            for c in elim_coords:
                involved = [scope for scope, _ in pool if c in scope]
                union_sz = len({v for sc in involved for v in sc})
                if union_sz < best_cost:
                    best_cost = union_sz
                    best_c = c
            c = best_c
            elim_coords.remove(c)
            with_c = [item for item in pool if c in item[0]]
            pool = [item for item in pool if c not in item[0]]
            # Multiply tensors in with_c and sum out c
            out_scope = sorted({v for sc, _ in with_c for v in sc if v != c})
            if not out_scope:
                # Scalar contraction!
                prod_arr = np.array([1.0, 1.0, 1.0], dtype=float)
                # wait: each tensor has only axis c left? No, might share other axes among with_c if keep_coords kept something?
                # No: here out_scope is empty => EVERY tensor in with_c has scope == [c]!
                for sc, T in with_c:
                    assert sc == [c]
                    prod_arr = prod_arr * T
                scalar = float(np.sum(prod_arr))
                # Multiply scalar into next factor (or create empty-scope factor)
                pool.append(([], np.array(scalar, dtype=float)))
            else:
                all_axes = out_scope + [c]
                pos_map = {v: idx for idx, v in enumerate(all_axes)}
                acc = np.ones((3,) * len(all_axes), dtype=float)
                for sc, T in with_c:
                    # Align T axes to all_axes via broadcasting
                    perm_axes = [sc.index(v) for v in sc]  # identity
                    bcast_shape = [3 if v in sc else 1 for v in all_axes]
                    # Reorder T so its axes match order in all_axes
                    order = [sc.index(v) for v in all_axes if v in sc]
                    T_al = np.transpose(T, order).reshape(bcast_shape)
                    acc = acc * T_al
                summed = np.sum(acc, axis=len(all_axes) - 1)
                pool.append((out_scope, summed))

        # Multiply remaining factors (all scopes subset of keep_set)
        if not keep_set:
            res = 1.0
            for _, T in pool:
                res *= float(T)
            return [], np.array(res, dtype=float)

        final_scope = list(keep_coords)
        acc = np.ones((3,) * len(final_scope), dtype=float)
        for sc, T in pool:
            if not sc:
                acc = acc * float(T)
            else:
                bcast_shape = [3 if v in sc else 1 for v in final_scope]
                order = [sc.index(v) for v in final_scope if v in sc]
                acc = acc * np.transpose(T, order).reshape(bcast_shape)
        return final_scope, acc

    def eval_partition_fn(self, d_list: list[np.ndarray]) -> float:
        factors = self.build_factor_tensors(d_list)
        _, scalar = self.contract_factors(factors, keep_coords=None)
        return float(scalar)

    def cavity_weights_for_block(self, d_list: list[np.ndarray], k: int) -> np.ndarray:
        """Return weight vector on U_k (length 7^{dim_k}) from product of all blocks j != k."""
        S_k = self.blocks[k][1]
        other_factors = self.build_factor_tensors(d_list)
        other_factors.pop(k)
        _, T_cav = self.contract_factors(other_factors, keep_coords=S_k)
        val_to_3 = {0: 0, 1: 1, 6: 2}
        w_vec = np.zeros(len(self.u_pts_list[k]), dtype=float)
        e_pts = self.edge_u_pts[k]
        e_uidx = self.edge_u_idx[k]
        if len(e_pts) > 0:
            idx3 = tuple(np.vectorize(val_to_3.__getitem__)(e_pts[:, col]) for col in range(len(S_k)))
            w_vec[e_uidx] = T_cav[idx3]
        return w_vec


def solve_multiblock_deconflicted_dual(
    blocks: list[tuple[np.ndarray, list[int]]],
    n_total: int,
    dim_U_global: int,
    n_alt_rounds: int = 2,
    extra_exact_E: np.ndarray | None = None,
) -> dict:
    """Run Inductive Conditional-Overlap Deconflicted Dual + alternating refinement.
    If `extra_exact_E` is given (e.g., H has additional global parity checks beyond `blocks`),
    we evaluate d_hat0 BOTH on the block-system `U_blocks` AND on `extra_exact_E` directly!
    Wait: for global soundness on H whose rowspace CONTAINS sum_i rowspace(H_i),
    every x in U = ker(H) satisfies x_{S_i} in ker(H_i). However, U may be a STRICT
    subspace of ker(H_blocks) if H has extra rows! So for H with extra rows we MUST evaluate
    sum_{x in E(H)} d(x), NOT sum_{x in E(H_blocks)} d(x)!
    """
    t = len(blocks)
    # Greedy block ordering maximizing overlap with already covered set:
    remaining = list(range(t))
    order = [remaining.pop(0)]
    covered = set(blocks[order[0]][1])
    while remaining:
        best_idx = max(remaining, key=lambda idx: len(covered.intersection(blocks[idx][1])))
        remaining.remove(best_idx)
        order.append(best_idx)
        covered |= set(blocks[best_idx][1])
    ordered_blocks = [blocks[i] for i in order]

    # Free sets: block i frees coordinates in S_i already checked by earlier blocks
    free_sets_global: list[list[int]] = []
    seen_coords: set[int] = set()
    for _, S_i in ordered_blocks:
        free_glob = [c for c in S_i if c in seen_coords]
        free_sets_global.append(free_glob)
        seen_coords |= set(S_i)

    # Assert every covered coordinate is NOT free in at least one block!
    checked_coords = set()
    for (_, S_i), f_g in zip(ordered_blocks, free_sets_global):
        checked_coords |= (set(S_i) - set(f_g))
    assert checked_coords == seen_coords
    n_S = len(seen_coords)

    # Also compute |U_blocks|? If H_global has extra checks, use exact extra_exact_E and 7^{dim_U_global}!
    # Initialize sequential conditional duals:
    fg = DualFactorGraphEvaluator(ordered_blocks) if extra_exact_E is None else None
    d_list: list[np.ndarray] = []
    block_lps: list[dict] = []

    if extra_exact_E is None:
        # Block system: U = ker(vstack H_i)
        # First pass sequentially conditioning on already-solved prefix blocks:
        for i, (H_i, S_i) in enumerate(ordered_blocks):
            free_local = [S_i.index(c) for c in free_sets_global[i]]
            if i == 0:
                lp = solve_conditional_dual_lp(H_i, free_coords=free_local)
            else:
                prefix_fg = DualFactorGraphEvaluator(ordered_blocks[: i + 1])
                # Build dummy d_list up to i with identity on i? No, extract cavity weights on prefix!
                tmp_d = d_list + [np.ones(len(prefix_fg.u_pts_list[i]))]
                w_i = prefix_fg.cavity_weights_for_block(tmp_d, i)
                lp = solve_conditional_dual_lp(H_i, free_coords=free_local, objective_weights_on_U_sub=w_i)
            d_list.append(lp["d_dual"])
            block_lps.append(lp)
        best_denom = fg.eval_partition_fn(d_list)
        init_denom = best_denom
        # Alternating refinement rounds
        for _ in range(n_alt_rounds):
            changed = False
            for i, (H_i, S_i) in enumerate(ordered_blocks):
                free_local = [S_i.index(c) for c in free_sets_global[i]]
                w_i = fg.cavity_weights_for_block(d_list, i)
                lp_new = solve_conditional_dual_lp(H_i, free_coords=free_local, objective_weights_on_U_sub=w_i)
                cand_d = list(d_list)
                cand_d[i] = lp_new["d_dual"]
                cand_denom = fg.eval_partition_fn(cand_d)
                if cand_denom > best_denom + 1e-11:
                    d_list[i] = lp_new["d_dual"]
                    block_lps[i] = lp_new
                    best_denom = cand_denom
                    changed = True
            if not changed:
                break
    else:
        # Exact edge enumeration mode (exact for ANY H with extra global checks or non-covered coords!)
        # Note: if n_S < n_total, remaining coordinates outside seen_coords get optimal C_7 dual factor d_{C_7}!
        lp_c7 = solve_conditional_dual_lp(np.zeros((0, 1), dtype=int), free_coords=[])
        c7_map = {int(u[0]): float(lp_c7["d_dual"][idx]) for idx, u in enumerate(lp_c7["U_pts"])}
        uncovered = [c for c in range(n_total) if c not in seen_coords]
        uncov_weights = np.ones(len(extra_exact_E), dtype=float)
        for c in uncovered:
            uncov_weights *= np.array([c7_map[int(v)] for v in extra_exact_E[:, c]], dtype=float)

        # Build u_idx of each edge in each block i:
        block_edge_uidx = []
        block_upts = []
        for H_i, S_i in ordered_blocks:
            B_i = f7_nullspace(H_i) if H_i.shape[0] > 0 else np.eye(len(S_i), dtype=int)
            coeffs = np.array(list(itertools.product(range(7), repeat=B_i.shape[0])), dtype=int)
            U_i = (coeffs @ B_i) % 7
            u_map = {tuple(u.tolist()): idx for idx, u in enumerate(U_i)}
            block_upts.append(U_i)
            e_uidx = np.array([u_map[tuple(x[S_i].tolist())] for x in extra_exact_E], dtype=int)
            block_edge_uidx.append(e_uidx)

        # Start with unweighted standard duals on each block, then sequentially replace free_local + optimize!
        for i, (H_i, S_i) in enumerate(ordered_blocks):
            free_local = [S_i.index(c) for c in free_sets_global[i]]
            lp_i = solve_conditional_dual_lp(H_i, free_coords=free_local)
            d_list.append(lp_i["d_dual"])
            block_lps.append(lp_i)

        def eval_exact_edges(dl: list[np.ndarray]) -> float:
            prod = uncov_weights.copy()
            for j in range(t):
                prod *= dl[j][block_edge_uidx[j]]
            return float(np.sum(prod))

        # Sequential conditioning + alternating refinement
        for i, (H_i, S_i) in enumerate(ordered_blocks):
            free_local = [S_i.index(c) for c in free_sets_global[i]]
            prod_other = uncov_weights.copy()
            for j in range(t):
                if j != i:
                    prod_other *= d_list[j][block_edge_uidx[j]]
            w_i = np.bincount(block_edge_uidx[i], weights=prod_other, minlength=len(block_upts[i]))
            lp_new = solve_conditional_dual_lp(H_i, free_coords=free_local, objective_weights_on_U_sub=w_i)
            d_list[i] = lp_new["d_dual"]
            block_lps[i] = lp_new
        best_denom = eval_exact_edges(d_list)
        init_denom = best_denom
        for _ in range(n_alt_rounds):
            changed = False
            for i, (H_i, S_i) in enumerate(ordered_blocks):
                free_local = [S_i.index(c) for c in free_sets_global[i]]
                prod_other = uncov_weights.copy()
                for j in range(t):
                    if j != i:
                        prod_other *= d_list[j][block_edge_uidx[j]]
                w_i = np.bincount(block_edge_uidx[i], weights=prod_other, minlength=len(block_upts[i]))
                lp_new = solve_conditional_dual_lp(H_i, free_coords=free_local, objective_weights_on_U_sub=w_i)
                cand = list(d_list)
                cand[i] = lp_new["d_dual"]
                cand_denom = eval_exact_edges(cand)
                if cand_denom > best_denom + 1e-11:
                    d_list[i] = lp_new["d_dual"]
                    block_lps[i] = lp_new
                    best_denom = cand_denom
                    changed = True
            if not changed:
                break

    # When extra_exact_E is None, blocks must cover all n_total coords (otherwise caller passes uncovered count)
    if extra_exact_E is None and n_S < n_total:
        # Multiply uncovered coords by (TH7 / 7)^{n_total - n_S} — wait: 7/TH7 factor in d_hat0!
        factor_uncov = (7.0 / TH7) ** (n_total - n_S)
        eff_denom = best_denom * factor_uncov
    else:
        eff_denom = best_denom

    theta_ub = float(7 ** dim_U_global) / eff_denom
    rate_ub = theta_ub ** (1.0 / n_total)
    return {
        "n_total": int(n_total),
        "dim_U": int(dim_U_global),
        "n_blocks": int(t),
        "covered_coords": int(n_S),
        "free_counts": [len(fg_i) for fg_i in free_sets_global],
        "denom_init": float(init_denom),
        "denom_best": float(best_denom),
        "theta_ub": float(theta_ub),
        "rate_ub": float(rate_ub),
        "contracted_below_th7": bool(rate_ub < TH7 - 1e-9),
    }


def hoffman_dual_coset_bound(H: np.ndarray, dual_words: np.ndarray | None = None, n_sample_chi: int = 0) -> dict:
    """Compute exact (when dim_U <= 6) or exact-over-U^perp Hoffman bound on U = null(H):
      Sum_{e in E(U)} chi(e) = (1 / |U^perp|) * sum_{v in U^perp} prod_{j=1}^n (1 + 2 cos(2pi/7 (chi_j + v_j))) - 1.
    Note: any chi in F_7^n defines a character on U; chi == 0 on U iff chi in rowspace(H) = U^perp.
    For dim_U <= 5, enumerate ALL 7^{dim_U} characters on U via B_U to get EXACT lambda_min(U)!
    Wait: for larger dim_U (e.g. dim_U = 6..9), we can ALSO enumerate edges E(U) or sample characters,
    OR wait: even at dim_U = 6 (117,649), or dim_U = 7..9 via dual weight enumerator!
    Here all codes in the suite have dim_U <= 11; exact spectrum when dim_U <= 5 (exact),
    and for dim_U >= 6 when |E(U)| <= 50,000, wait: let's check both!
    For dim_U <= 5: exact full spectrum via dual-coset formula!
    For dim_U > 5: compute exact |E(U)| via dual-coset formula at chi = 0, AND exact min over dual-coset
    weight-1, weight-2, weight-3, weight-4 sparse coset representatives! (Note: Hoffman requires true global
    lambda_min; mark `exact_hoffman: True` ONLY when ALL 7^{dim_U} chars were evaluated!).
    """
    m, n = H.shape
    if dual_words is None:
        coeffs_m = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)
        U_perp = (coeffs_m @ H) % 7
    else:
        U_perp = np.vstack([np.zeros((1, n), dtype=int), dual_words])
    perp_sz = len(U_perp)

    # Exact |E_bar(U)| (including 0) via chi = 0:
    # S(0) = (1/|U^perp|) * sum_{v in U^perp} prod_j (1 + 2 cos(2pi v_j / 7))
    w_tab = 1.0 + 2.0 * COS_TAB  # shape (7,)
    e_bar_exact = float(np.sum(np.prod(w_tab[U_perp], axis=1))) / perp_sz
    deg_exact = e_bar_exact - 1.0

    B = f7_nullspace(H)
    dim_U = B.shape[0]

    def _eval_min_over_chars(ch_mat: np.ndarray) -> float:
        # Adaptive batch keeps peak array size <= ~8 MB even when perp_sz = 117,649!
        bs = max(1, min(1000, 1_000_000 // max(1, perp_sz * n)))
        best = 1e18
        for s_idx in range(0, len(ch_mat), bs):
            ch_b = ch_mat[s_idx : s_idx + bs]
            sums = (ch_b[:, None, :] + U_perp[None, :, :]) % 7
            vals = np.sum(np.prod(w_tab[sums], axis=2), axis=1) / perp_sz - 1.0
            cur = float(np.min(vals))
            if cur < best:
                best = cur
        return best

    if dim_U <= 5:
        A_rref = (H.copy() % 7).astype(int)
        pivs = []
        rr = 0
        for cc in range(n):
            piv = next((ii for ii in range(rr, m) if A_rref[ii, cc] % 7 != 0), None)
            if piv is None:
                continue
            A_rref[[rr, piv]] = A_rref[[piv, rr]]
            A_rref[rr] = (A_rref[rr] * pow(int(A_rref[rr, cc]), -1, 7)) % 7
            for ii in range(m):
                if ii != rr and A_rref[ii, cc] != 0:
                    A_rref[ii] = (A_rref[ii] - A_rref[ii, cc] * A_rref[rr]) % 7
            pivs.append(cc)
            rr += 1
        free_cols = [cc for cc in range(n) if cc not in pivs]
        assert len(free_cols) == dim_U
        chi_free = np.array(list(itertools.product(range(7), repeat=dim_U)), dtype=int)[1:]
        ch_full = np.zeros((len(chi_free), n), dtype=int)
        ch_full[:, free_cols] = chi_free
        lam_min = _eval_min_over_chars(ch_full)
        hoff_theta = float(7 ** dim_U) / (1.0 - deg_exact / lam_min)
        return {
            "exact_hoffman": True,
            "degree": float(deg_exact),
            "lambda_min": float(lam_min),
            "hoffman_theta": float(hoff_theta),
            "hoffman_rate": float(hoff_theta ** (1.0 / n)),
            "contracted_below_th7": bool(hoff_theta ** (1.0 / n) < TH7 - 1e-9),
        }
    else:
        if dim_U == 6 and perp_sz <= 2401:
            A_rref = (H.copy() % 7).astype(int)
            pivs = []
            rr = 0
            for cc in range(n):
                piv = next((ii for ii in range(rr, m) if A_rref[ii, cc] % 7 != 0), None)
                if piv is None:
                    continue
                A_rref[[rr, piv]] = A_rref[[piv, rr]]
                A_rref[rr] = (A_rref[rr] * pow(int(A_rref[rr, cc]), -1, 7)) % 7
                for ii in range(m):
                    if ii != rr and A_rref[ii, cc] != 0:
                        A_rref[ii] = (A_rref[ii] - A_rref[ii, cc] * A_rref[rr]) % 7
                pivs.append(cc)
                rr += 1
            free_cols = [cc for cc in range(n) if cc not in pivs]
            chi_free = np.array(list(itertools.product(range(7), repeat=dim_U)), dtype=int)[1:]
            keep_mask = np.zeros(len(chi_free), dtype=bool)
            for idx, r in enumerate(chi_free):
                for val in r:
                    if val != 0:
                        keep_mask[idx] = val in (1, 2, 3)
                        break
            chi_free = chi_free[keep_mask]
            ch_full = np.zeros((len(chi_free), n), dtype=int)
            ch_full[:, free_cols] = chi_free
            lam_min = _eval_min_over_chars(ch_full)
            hoff_theta = float(7 ** dim_U) / (1.0 - deg_exact / lam_min)
            return {
                "exact_hoffman": True,
                "degree": float(deg_exact),
                "lambda_min": float(lam_min),
                "hoffman_theta": float(hoff_theta),
                "hoffman_rate": float(hoff_theta ** (1.0 / n)),
                "contracted_below_th7": bool(hoff_theta ** (1.0 / n) < TH7 - 1e-9),
            }

        rng = np.random.default_rng(123)
        cand_list = []
        for j in range(n):
            for a in (1, 2, 3):
                v = np.zeros(n, dtype=int)
                v[j] = a
                cand_list.append(v)
        for j1, j2 in itertools.combinations(range(n), 2):
            for a in (1, 2, 3):
                for b in (1, 2, 3, 4, 5, 6):
                    v = np.zeros(n, dtype=int)
                    v[j1] = a
                    v[j2] = b
                    cand_list.append(v)
        for _ in range(1000):
            cand_list.append(rng.integers(0, 7, size=n, dtype=int))
        ch_arr = np.unique(np.array(cand_list, dtype=int), axis=0)
        perp_set = {tuple(v.tolist()) for v in U_perp}
        ch_arr = np.array([v for v in ch_arr if tuple(v.tolist()) not in perp_set], dtype=int)
        lam_min_seen = _eval_min_over_chars(ch_arr)
        hoff_est = float(7 ** dim_U) / (1.0 - deg_exact / lam_min_seen)
        return {
            "exact_hoffman": False,
            "degree": float(deg_exact),
            "lambda_min_sampled_ub": float(lam_min_seen),
            "hoffman_rate_sampled": float(hoff_est ** (1.0 / n)),
            "contracted_below_th7": False,  # cannot certify without full spectrum
        }


def extract_low_weight_dual_cover(H: np.ndarray, dual_words: np.ndarray, max_wt: int = 7, max_block_rows: int = 2) -> list[tuple[np.ndarray, list[int]]]:
    """Automated greedy low-weight dual-subcode cover extraction from rowspace(H):
    1) Deduplicate dual codewords up to F_7^* scaling, keeping weight <= max_wt.
    2) Optionally pair overlapping low-weight rows into dim<=5 subblocks (e.g. two rows on <=7 coords).
    3) Greedily select blocks maximizing newly covered coordinates while preferring small support weight
       and keeping each block sub-dimension <= 5!
    """
    m, n = H.shape
    canon = {}
    for v in dual_words:
        wt = int(np.sum(v != 0))
        if wt < 3 or wt > max_wt:
            continue
        nz = np.where(v != 0)[0]
        inv0 = pow(int(v[nz[0]]), -1, 7)
        vn = (v * inv0) % 7
        key = tuple(vn.tolist())
        if key not in canon:
            canon[key] = (wt, vn, nz.tolist())

    if not canon:
        return []

    rows = sorted(canon.values(), key=lambda x: (x[0], x[2]))
    # Candidate 1-row blocks: (H_sub, S_coords) -> note each single row has dim = len(S)-1 <= 6!
    # Wait: solve_conditional_dual_lp requires dim <= 5!
    # A 1-row block on support size w has dim = w - 1 <= 5 iff w <= 6!
    # A 2-row block on union support size w has dim = w - 2 <= 5 iff w <= 7!
    cand_blocks: list[tuple[int, float, np.ndarray, list[int]]] = []
    for wt, vn, nz in rows:
        if wt <= 6:
            cand_blocks.append((wt, 1.0 / wt, vn[nz].reshape(1, wt), nz))

    if max_block_rows >= 2 and len(rows) >= 2:
        # Pairwise combinations of low-weight rows whose union support has size <= 7!
        top_rows = rows[: min(60, len(rows))]
        seen_2 = set()
        for i in range(len(top_rows)):
            w1, v1, nz1 = top_rows[i]
            s1 = set(nz1)
            for j in range(i + 1, len(top_rows)):
                w2, v2, nz2 = top_rows[j]
                if not s1.intersection(nz2):
                    continue
                su = sorted(s1 | set(nz2))
                if len(su) <= 7:
                    H_2 = np.vstack([v1[su], v2[su]])
                    if f7_rank(H_2) == 2 and len(su) - 2 <= 5:
                        key_s = tuple(su)
                        if key_s not in seen_2:
                            seen_2.add(key_s)
                            cand_blocks.append((len(su), 2.5 / len(su), H_2, su))

    if not cand_blocks:
        return []

    # Greedy set cover: maximize (new_covered, efficiency)
    selected: list[tuple[np.ndarray, list[int]]] = []
    covered: set[int] = set()
    used_indices: set[int] = set()
    while len(covered) < n:
        best_score = (-1, -1.0)
        best_idx = None
        for idx, (sz, eff, H_b, S_b) in enumerate(cand_blocks):
            if idx in used_indices:
                continue
            new_c = len(set(S_b) - covered)
            if new_c == 0:
                continue
            score = (new_c, eff)
            if score > best_score:
                best_score = score
                best_idx = idx
        if best_idx is None:
            break
        used_indices.add(best_idx)
        _, _, H_b, S_b = cand_blocks[best_idx]
        selected.append((H_b, S_b))
        covered |= set(S_b)
    return selected


def run_dichotomy_suite() -> dict:
    # Base W2-22 block H1 (n=7, m=2)
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=int)
    rng = np.random.default_rng(7)

    # Helper to find a +-1 signed column-permuted copy of H1 keeping active-free & min_wt>=4 when glued
    def find_af_signed_perm(H_prev: np.ndarray, n_new: int, overlap_coords: list[int], trial_seed: int) -> tuple[np.ndarray, np.ndarray]:
        r_loc = np.random.default_rng(trial_seed)
        tail = list(range(H_prev.shape[1], n_new))
        S2 = overlap_coords + tail
        assert len(S2) == 7
        m_tot = H_prev.shape[0] + 2
        c_all = np.array(list(itertools.product(range(7), repeat=m_tot)), dtype=int)[1:] if m_tot <= 6 else None
        for _ in range(500):
            perm = r_loc.permutation(7)
            signs = r_loc.choice([1, 6], size=7)
            H2 = (H1[:, perm] * signs[None, :]) % 7
            Hc = np.zeros((m_tot, n_new), dtype=int)
            Hc[: H_prev.shape[0], : H_prev.shape[1]] = H_prev
            Hc[H_prev.shape[0] :, S2] = H2
            if f7_rank(Hc) != m_tot:
                continue
            if c_all is not None:
                dv = (c_all @ Hc) % 7
                if np.min(np.sum(dv != 0, axis=1)) >= 4 and np.all(np.any((dv == 3) | (dv == 4), axis=1)):
                    return Hc, H2
            else:
                return Hc, H2
        raise RuntimeError(f"Failed to find AF signed perm for overlap {overlap_coords}")

    suite_entries = []

    # 1. Baseline U1 (n=7, m=2)
    suite_entries.append(("U1_n7_m2", H1, [(H1, list(range(7)))]))

    # 2. Overlapping active-free H1 chains (n=13 ov=1, and n=19 ov=1,1 dim=13 via Factor Graph!)
    H_ov13, H2_ov13 = find_af_signed_perm(H1, 13, [6], 13)
    suite_entries.append(("AF_chain2_n13_ov1", H_ov13, [(H1, list(range(7))), (H2_ov13, list(range(6, 13)))]))

    H_ov19, H3_ov19 = find_af_signed_perm(H_ov13, 19, [12], 19)
    suite_entries.append(("AF_chain3_n19_ov1", H_ov19, [(H1, list(range(7))), (H2_ov13, list(range(6, 13))), (H3_ov19, list(range(12, 19)))]))

    # 3. Active-free 2-block ov=2 using 1-row AF block Ha=[1,1,2,4] + H1 (n=9, m=3, searching 2-coord overlap in H1)
    Ha = np.array([[1, 1, 2, 4]], dtype=int)
    H_mix9 = None
    S_ha9 = None
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)[1:]
    for ov in itertools.combinations(range(7), 2):
        cand_S = list(ov) + [7, 8]
        for _ in range(100):
            perm = rng.permutation(4)
            signs = rng.choice([1, 6], size=4)
            Ha_cand = (Ha[:, perm] * signs[None, :]) % 7
            Hc = np.zeros((3, 9), dtype=int)
            Hc[0:2, 0:7] = H1
            Hc[2:3, cand_S] = Ha_cand
            dv = (c3 @ Hc) % 7
            if np.min(np.sum(dv != 0, axis=1)) >= 4 and np.all(np.any((dv == 3) | (dv == 4), axis=1)):
                H_mix9 = Hc
                Ha_mix9 = Ha_cand
                S_ha9 = cand_S
                break
        if H_mix9 is not None:
            break
    assert H_mix9 is not None
    suite_entries.append(("AF_mix2_n9_ov2", H_mix9, [(H1, list(range(7))), (Ha_mix9, S_ha9)]))

    # 4. 3-block CYCLIC overlapping active-free rings:
    # (a) n=9, m=3 (Ha-blocks in a triangle, ov=1 at 0, 3, 6)
    H_ring9 = np.zeros((3, 9), dtype=int)
    S_r9 = [[0, 1, 2, 3], [3, 4, 5, 6], [6, 7, 8, 0]]
    ring9_blocks = None
    for tr in range(500):
        blks = []
        H_ring9.fill(0)
        for i in range(3):
            perm = rng.permutation(4)
            signs = rng.choice([1, 6], size=4)
            hb = (Ha[:, perm] * signs[None, :]) % 7
            H_ring9[i, S_r9[i]] = hb[0]
            blks.append((hb, S_r9[i]))
        if f7_rank(H_ring9) == 3:
            dv = (c3 @ H_ring9) % 7
            if np.min(np.sum(dv != 0, axis=1)) >= 4 and np.all(np.any((dv == 3) | (dv == 4), axis=1)):
                ring9_blocks = blks
                break
    assert ring9_blocks is not None
    suite_entries.append(("AF_ring3_n9_m3", H_ring9.copy(), ring9_blocks))

    # (b) 4-block CYCLIC active-free Ha ring (n=12, m=4, dim=8, overlaps at 0,3,6,9 — non-tree Factor Graph!)
    H_ring12 = np.zeros((4, 12), dtype=int)
    S_r12 = [[0, 1, 2, 3], [3, 4, 5, 6], [6, 7, 8, 9], [9, 10, 11, 0]]
    c4_r = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)[1:]
    ring12_blocks = None
    for tr in range(1000):
        blks12 = []
        H_ring12.fill(0)
        for i in range(4):
            perm = rng.permutation(4)
            signs = rng.choice([1, 6], size=4)
            hb = (Ha[:, perm] * signs[None, :]) % 7
            H_ring12[i, S_r12[i]] = hb[0]
            blks12.append((hb, S_r12[i]))
        if f7_rank(H_ring12) == 4:
            dv = (c4_r @ H_ring12) % 7
            if np.min(np.sum(dv != 0, axis=1)) >= 4 and np.all(np.any((dv == 3) | (dv == 4), axis=1)):
                ring12_blocks = blks12
                break
    assert ring12_blocks is not None, "Failed to find cyclic active-free ring12"
    suite_entries.append(("AF_ring4_n12_m4", H_ring12.copy(), ring12_blocks))

    # 5. Ensemble of 20 random 100% active-free parity-check codes (min_dual_wt >= 3) across (n, m)
    # Include both sparse (many weight 4..5 entries) and dense (random full entries) active-free codes!
    targets = [
        (9, 3, "dense", 4),
        (10, 3, "dense", 4),
        (12, 3, "dense", 4),
        (12, 4, "sparse", 4),
        (14, 4, "sparse", 4),
    ]
    r_gen = np.random.default_rng(2026)
    for n_c, m_c, style, count in targets:
        found = 0
        tries = 0
        c_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=int)[1:]
        while found < count and tries < 8000:
            tries += 1
            if style == "dense":
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=int)
            else:
                # Sparse with controlled zero entries to produce both dense & coverable active-free codes
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=int)
                mask = r_gen.random(size=(m_c, n_c)) < 0.45
                Hc[mask] = 0
            if f7_rank(Hc) != m_c:
                continue
            dv = (c_m @ Hc) % 7
            m_wt = int(np.min(np.sum(dv != 0, axis=1)))
            if m_wt < 3:
                continue
            if not bool(np.all(np.any((dv == 3) | (dv == 4), axis=1))):
                continue
            # Ensure connected matroid (no isolated trivial coordinates)
            if not np.all(np.any(Hc != 0, axis=0)):
                continue
            found += 1
            suite_entries.append((f"RandAF_{style}_n{n_c}_m{m_c}_{found}", Hc, None))

    # Calibrate Hoffman on U1 vs exact Lovasz LP and brute-force adjacency spectrum on small code H_a
    H_a_cal = np.array([[1, 1, 2, 4]], dtype=int)
    lp_a_cal = solve_conditional_dual_lp(H_a_cal, free_coords=[])
    hoff_a_cal = hoffman_dual_coset_bound(H_a_cal)
    # Brute-force adjacency matrix of U_a = ker(H_a)
    U_a = lp_a_cal["U_pts"]
    diff_a = (U_a[:, None, :] - U_a[None, :, :] + 7) % 7
    adj_a = np.all((diff_a == 0) | (diff_a == 1) | (diff_a == 6), axis=2).astype(float)
    np.fill_diagonal(adj_a, 0.0)
    eigs_a = np.linalg.eigvalsh(adj_a)
    deg_bf = float(np.sum(adj_a[0]))
    lmin_bf = float(np.min(eigs_a))
    assert abs(deg_bf - hoff_a_cal["degree"]) < 1e-10
    assert abs(lmin_bf - hoff_a_cal["lambda_min"]) < 1e-10

    # Also verify DualFactorGraphEvaluator against exact brute-force E13 sum on AF_chain2_n13_ov1!
    d1_test = solve_conditional_dual_lp(H1, free_coords=[])["d_dual"]
    d2_test = solve_conditional_dual_lp(H2_ov13, free_coords=[0])["d_dual"]
    fg_13 = DualFactorGraphEvaluator([(H1, list(range(7))), (H2_ov13, list(range(6, 13)))])
    z_fg = fg_13.eval_partition_fn([d1_test, d2_test])
    E13 = enumerate_edges_mitm(H_ov13)
    m1_test = {tuple(u.tolist()): float(d1_test[i]) for i, u in enumerate(fg_13.u_pts_list[0])}
    m2_test = {tuple(u.tolist()): float(d2_test[i]) for i, u in enumerate(fg_13.u_pts_list[1])}
    z_bf = sum(m1_test[tuple(x[0:7].tolist())] * m2_test[tuple(x[6:13].tolist())] for x in E13)
    assert abs(z_fg - z_bf) < 1e-11, f"FactorGraph vs MITM mismatch: {z_fg} vs {z_bf}"

    results = []
    n_contracted_regA = 0
    n_contracted_regB = 0
    n_contracted_either = 0
    uncovered_codes = []

    for label, Hc, explicit_blocks in suite_entries:
        info = inspect_linear_code(Hc, name=label)
        assert info["active_free"] and info["min_dual_wt"] >= 3

        # Regime A: W2-19 Hoffman
        regA = hoffman_dual_coset_bound(Hc, dual_words=info["dual_words"])

        # Regime B: Automated or explicit low-weight dual-subcode cover + Deconflicted Dual
        if explicit_blocks is not None:
            blocks = explicit_blocks
            extra_E = enumerate_edges_mitm(Hc) if Hc.shape[1] <= 14 else None
        else:
            blocks = extract_low_weight_dual_cover(Hc, info["dual_words"], max_wt=6, max_block_rows=2)
            extra_E = enumerate_edges_mitm(Hc) if Hc.shape[1] <= 14 else None

        if blocks:
            n_rounds_cur = 2 if explicit_blocks is not None else 1
            regB = solve_multiblock_deconflicted_dual(
                blocks,
                n_total=info["n"],
                dim_U_global=info["dim_U"],
                n_alt_rounds=n_rounds_cur,
                extra_exact_E=extra_E,
            )
        else:
            regB = {
                "n_blocks": 0,
                "covered_coords": 0,
                "rate_ub": TH7,
                "contracted_below_th7": False,
            }

        best_cert_rate = min(
            regA["hoffman_rate"] if regA["exact_hoffman"] else 99.0,
            regB["rate_ub"] if regB["contracted_below_th7"] else TH7,
        )
        cA = bool(regA["exact_hoffman"] and regA["contracted_below_th7"])
        cB = bool(regB["contracted_below_th7"])
        cAny = cA or cB
        n_contracted_regA += int(cA)
        n_contracted_regB += int(cB)
        n_contracted_either += int(cAny)
        if not cAny:
            uncovered_codes.append((label, info["n"], info["m"], info["min_dual_wt"], regB["covered_coords"]))

        entry_res = {
            "label": label,
            "n": info["n"],
            "m": info["m"],
            "dim_U": info["dim_U"],
            "min_dual_wt": info["min_dual_wt"],
            "matroid_connected": info["matroid_connected"],
            "dual_wt_dist": info["dual_wt_dist"],
            "regimeA_hoffman": regA,
            "regimeB_deconflicted": regB,
            "contracted_any": cAny,
            "best_certified_rate": float(best_cert_rate),
        }
        results.append(entry_res)
        regA_str = (
            f"Hoff={regA['hoffman_rate']:.5f}"
            if regA["exact_hoffman"]
            else f"Hoff_est~{regA['hoffman_rate_sampled']:.5f}(dim={info['dim_U']})"
        )
        print(
            f"[{label:22s}] n={info['n']:2d} m={info['m']} dim={info['dim_U']:2d} d*={info['min_dual_wt']} "
            f"cov={regB['covered_coords']:2d}/{info['n']:2d} ({regB['n_blocks']}blks) | "
            f"{regA_str} | Deconf={regB['rate_ub']:.5f} | closed={cAny}"
        )

    return {
        "calibration": {
            "H_a_hoffman_vs_bf_deg_err": abs(deg_bf - hoff_a_cal["degree"]),
            "H_a_hoffman_vs_bf_lmin_err": abs(lmin_bf - hoff_a_cal["lambda_min"]),
            "fg_vs_mitm_n12_err": abs(z_fg - z_bf),
        },
        "total_codes": len(results),
        "contracted_regimeA_exact": n_contracted_regA,
        "contracted_regimeB": n_contracted_regB,
        "contracted_either": n_contracted_either,
        "uncovered_codes": uncovered_codes,
        "entries": results,
    }


def main():
    t0 = time.time()
    # Gate calibration check: C_7 == TH7
    cal7 = solve_conditional_dual_lp(np.zeros((0, 1), dtype=int), free_coords=[])
    assert abs(cal7["theta_ub_if_unweighted"] - TH7) < 1e-8
    print(f"[Calib C_7] theta={cal7['theta_ub_if_unweighted']:.8f} == TH7={TH7:.8f}")

    part2 = part2_subspace_glue_fourier_contraction()
    suite = run_dichotomy_suite()

    out = {
        "cycle": 35,
        "track": "Option 1 Track 1A — Linear Capacity Closure",
        "elapsed_s": time.time() - t0,
        "th7": TH7,
        "subspace_glue_fourier": part2,
        "dichotomy_suite": suite,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "option1_linear_capacity_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
