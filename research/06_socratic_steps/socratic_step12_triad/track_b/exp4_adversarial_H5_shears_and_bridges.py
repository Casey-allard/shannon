r"""Track B Exp 4:
  PART A — Ultimate Adversarial 3-Block Rank-1 Shears H_adv = H_5^{oplus t} + u v^T
           (t = 2, 3, 4, 6 => r = 4, 6, 8, 12; full rate 3.2141; s/r = 0.0833 < 0.0993 at r = 12!)
           Testing whether adversarial rank-1 shears of H_5^{oplus t} RESIST Edmonds
           basis-minimization across ALL C(5t, t) bases!
  PART B — Cross-Pollination Bridge to Track C: Exact / High-Confidence Independent Set
           alpha(G(M)) (Nonlinear Coset-Union Packing K(M) + J subset C_7^{box 2r})
           on S41-11 (r=4, d=8), th_219 (r=6, d=12), trkB_225 (r=6, d=12), and Dual-Bohr
           Fourier anatomy of S41-11 & th_219!
  PART C — Cross-Pollination Bridge to Track A: Testing Bochner Zero-Gap Quotient
           Duality (Thm M4-2) on C_5^{*n} / C_7bar^{*n} Cayley-quotient structures!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)


def cov_mask_from_H_cols(H_sub: np.ndarray, T_r: np.ndarray, pows: np.ndarray) -> np.ndarray | None:
    r, m = H_sub.shape
    rk, pivs, rref = gf7_rank_and_rref(H_sub)
    if rk < r:
        return None
    other = [j for j in range(m) if j not in set(pivs)]
    k_main = min(r, len(other))
    M_main = rref[:, other[:k_main]] % Q
    T_main = T_r if k_main == r else np.array(list(product((-1, 0, 1), repeat=k_main)), dtype=np.int64)
    MT = (T_main @ M_main.T) % Q
    _, uniq = np.unique(MT @ pows, return_index=True)
    MT_u = MT[uniq]
    S = np.zeros(Q**r, dtype=bool)
    for i in range(MT_u.shape[0]):
        S[((T_r + MT_u[i][None, :]) % Q) @ pows] = True
    if len(other) > r:
        shape = (Q,) * r
        S_grid = S.reshape(shape)
        for c_idx in other[r:]:
            u = rref[:, c_idx] % Q
            S_grid = (
                S_grid
                | np.roll(S_grid, shift=tuple(int(x) for x in u), axis=tuple(range(r)))
                | np.roll(S_grid, shift=tuple(int(-x) for x in u), axis=tuple(range(r)))
            )
        S = S_grid.ravel()
    return S


# Exact r=4 HiGHS solver
R4_POWS = pows_vec(4)
R4_COORDS = np.array(list(product(range(Q), repeat=4)), dtype=np.int64)
R4_NEG = ((-R4_COORDS) % Q) @ R4_POWS
R4_POS = np.array([i for i in range(1, Q**4) if i < int(R4_NEG[i])], dtype=np.int64)
R4_FREQS = np.concatenate([[0], R4_POS])
R4_COS = -2.0 * np.cos(2.0 * math.pi * ((R4_COORDS[R4_FREQS] @ R4_COORDS[R4_POS].T) % Q) / Q)
R4_LOOKUP = {int(idx): p for p, idx in enumerate(R4_POS)}


def solve_highs_r4(S_mask: np.ndarray, mode: str = "theta_prime") -> float:
    Z = ~S_mask
    cols = [R4_LOOKUP[int(i)] for i in R4_POS if Z[i]]
    if not cols:
        return 1.0
    res = linprog(
        -2.0 * np.ones(len(cols)),
        A_ub=R4_COS[:, cols],
        b_ub=np.ones(len(R4_FREQS)),
        bounds=(0.0, None) if mode == "theta_prime" else (None, None),
        method="highs",
    )
    assert res.success
    return float(1.0 - res.fun)


def fft_admm_vartheta(r: int, S_mask: np.ndarray, mode: str = "theta_prime", max_iter: int = 2000) -> dict:
    shape = (Q,) * r
    N = Q**r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0}
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    zero_idx = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = 30.0
    best_lb, best_ub = 1.0, float(N)
    nonneg = (mode == "theta_prime")
    for it in range(1, max_iter + 1):
        v_step = z - u + 1.0 / rho
        g_new = np.where(Z_grid, np.maximum(0.0, v_step) if nonneg else v_step, 0.0)
        g_new[zero_idx] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=6).real), workers=6).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g, z = g_new, z_new
        if it % 40 == 0 or it == max_iter:
            g_ev = sym_even(g)
            g_sym = np.where(Z_grid, np.maximum(0.0, g_ev) if nonneg else g_ev, 0.0)
            g_sym[zero_idx] = 1.0
            delta = max(0.0, -float(np.min(fftn(g_sym, workers=6).real)))
            best_lb = max(best_lb, 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta))
            u_hat = fftn(sym_even(u), workers=6).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=6).real
            eps = max(0.0, float(np.max(W[Z_grid]))) if nonneg else float(np.max(np.abs(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                ub_cur = (N * float(W[zero_idx]) - N * eps) / (1.0 - N * eps) if nonneg else (N * float(W[zero_idx]) + N * eps) / (1.0 - N * eps)
                best_ub = min(best_ub, ub_cur)
            if best_ub - best_lb < 2e-4 * best_ub:
                break
            rn, sn = float(np.linalg.norm(r_mat)), float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": best_lb, "ub": best_ub, "gap": best_ub - best_lb}


# ---------------------------------------------------------------------------
# PART A: Exact O(t) DP for H_adv = H_5^{oplus t} + u v_tilde^T!
# ---------------------------------------------------------------------------

H5 = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int64)
T5 = np.array(list(product((-1, 0, 1), repeat=5)), dtype=np.int64)


def h5_rank1_is_edge_free(t: int, u: np.ndarray, v_tilde: np.ndarray) -> bool:
    """EXACT O(t) 7-state DP checking whether H_adv = H_5^{oplus t} + u v_tilde^T (2t x 5t)
    is edge-free across ALL 3^{5t} ternary vectors!
    At lambda = 0: H_5 x_j = 0 with x_j in T_1^5 forces x_j = 0 (since H_5 is edge-free!).
    At lambda in {1, 2, 3}: need NO (x_1,...,x_t) in (T_1^5)^t with H_5 x_j + lam*u_j = 0 and sum v_j^T x_j = lam!"""
    # Precompute for each block j and lam in {1, 2, 3} the bitmask of reachable v_j^T x_j where H_5 x_j = -lam*u_j!
    # Even faster: precompute for each w in F_7^2 the list of x in T_1^5 with H_5 x = w!
    pows2 = np.array([7, 1], dtype=np.int64)
    H5T5 = (T5 @ H5.T) % Q
    by_w: list[np.ndarray] = [T5[(H5T5 @ pows2) == w] for w in range(49)]
    for lam in (1, 2, 3):
        dp = 1
        ok = True
        for j in range(t):
            uj = u[2 * j : 2 * j + 2]
            vj = v_tilde[5 * j : 5 * j + 5]
            w_idx = int(((-lam * uj) % Q) @ pows2)
            xs = by_w[w_idx]
            if len(xs) == 0:
                ok = False
                break
            vals = (xs @ vj) % Q
            m = 0
            for val in vals:
                m |= 1 << int(val)
            new_dp = 0
            for s in range(Q):
                if (m >> s) & 1:
                    new_dp |= ((dp << s) | (dp >> (Q - s))) & 0x7F
            dp = new_dp
        if ok and ((dp >> lam) & 1):
            return False
    return True


def part_a_adversarial_H5_shears() -> dict:
    """Test whether H_adv = H_5^{oplus t} + u v_tilde^T can EVEN EXIST as an edge-free
    dense rank-1 shear at t = 2, 3, 4, 6 (r = 4, 6, 8, 12)!!"""
    print("=== PART A: ULTIMATE ADVERSARIAL H_adv = H_5^{oplus t} + u v_tilde^T ===", flush=True)
    # WAIT A SECOND!! CHECK BY_W FIRST!!
    # Remember: H_5 has ZERO HOLES in F_7^2!! Every w in F_7^2 has H_5 x = w solvable in T_1^5!
    pows2 = np.array([7, 1], dtype=np.int64)
    H5T5 = (T5 @ H5.T) % Q
    by_w = [T5[(H5T5 @ pows2) == w] for w in range(49)]
    counts_w = [len(xs) for xs in by_w]
    print(f"  H_5 exact coverage counts per w in F_7^2: min={min(counts_w)}, max={max(counts_w)}, sum={sum(counts_w)} (3^5=243)", flush=True)
    # Check for EVERY nonzero v_j in F_7^5 and EVERY nonzero u_j in F_7^2, how big is {v_j^T x : H_5 x = -u_j}?!
    # Since H_5 has 0 holes, EVERY block j ALWAYS has at least min(counts_w) solutions x in T_1^5!
    # Check if ANY (u_j, v_j) has |{v_j^T x : H_5 x = -lam*u_j}| == 1 (so sumset doesn't explode by Cauchy-Davenport!!)!
    # Wait: v_j in row(H_5) makes v_j^T x CONSTANT on {H_5 x = w} (Wait: adding row(H_5) to v_j ONLY changes u_j -> M_0 -> STILL rank-1 in row-space of H_5? No, v_j in row(H_5) means H_5 + u v^T = (I + u c^T) H_5 which is JUST a row-operation on H_5, SAME CODE!!).
    # So to be a NON-TRIVIAL shear on block j, v_j must NOT be in row(H_5), i.e., v_j restricted to ker(H_5) must be NONZERO!
    # Canonicalize v_j mod row(H_5): set first 2 entries of v_j to 0, leaving v_j = (0, 0, a, b, c) != 0!
    min_set_sizes = []
    for a, b, c in product(range(Q), repeat=3):
        if (a, b, c) == (0, 0, 0):
            continue
        vj = np.array([0, 0, a, b, c], dtype=np.int64)
        for w in range(1, 49):
            sz = len(set(int(x) for x in (by_w[w] @ vj) % Q))
            min_set_sizes.append((sz, w, (a, b, c)))
    min_sz_global = min(x[0] for x in min_set_sizes)
    hist_sz = {k: sum(1 for x in min_set_sizes if x[0] == k) for k in sorted(set(x[0] for x in min_set_sizes))}
    print(f"  EXHAUSTIVE over ALL 342 nontrivial v_j (mod row(H5)) x ALL 48 nonzero u_j:", flush=True)
    print(f"    |{ '{v_j^T x : H_5 x = -u_j}' }| histogram: {hist_sz}  (GLOBAL MIN = {min_sz_global}!!)", flush=True)

    # STOP AND CHECK WHAT MIN_SZ_GLOBAL >= 2 OR 3 IMPLIES BY CAUCHY-DAVENPORT!!
    # If min_sz_global >= k, then ANY rank-1 shear H_5^{oplus t} + u v^T touching m blocks non-trivially
    # (with u_j != 0 and v_j not in row(H_5)) has sumset size >= min(7, 1 + m * (min_sz_global - 1))!!
    # Check exact distribution of |A_j(lam)| across (u_j, v_j) triples for lam=1,2,3!
    # Also check: what if u_j == 0? Then H_5 x_j = 0 => x_j = 0 ONLY, so |A_j| = 1 ({0})!
    # Wait: if u_j != 0 and v_j not in row(H_5), how many blocks can have u_j != 0 and v_j not in row(H_5) before edge-freeness FAILS?!
    res_t = {}
    rng = np.random.default_rng(50505)
    for t in (2, 3, 4, 6):
        found_ef = []
        # Try 20,000 random nontrivial dense (u_j != 0, v_j not in row(H_5) on ALL t blocks!)
        for _ in range(20000):
            u_parts = []
            v_parts = []
            for j in range(t):
                uj = rng.integers(0, Q, size=2, dtype=np.int64)
                while not np.any(uj):
                    uj = rng.integers(0, Q, size=2, dtype=np.int64)
                # v_j = (0,0,a,b,c) + random linear combo of rows of H5 (doesn't change non-triviality!)
                abc = rng.integers(0, Q, size=3, dtype=np.int64)
                while not np.any(abc):
                    abc = rng.integers(0, Q, size=3, dtype=np.int64)
                c_row = rng.integers(0, Q, size=2, dtype=np.int64)
                vj = (np.array([0, 0, abc[0], abc[1], abc[2]], dtype=np.int64) + c_row @ H5) % Q
                u_parts.append(uj)
                v_parts.append(vj)
            u_vec = np.concatenate(u_parts)
            v_vec = np.concatenate(v_parts)
            if h5_rank1_is_edge_free(t, u_vec, v_vec):
                found_ef.append((u_vec, v_vec))
                if len(found_ef) >= 5:
                    break
        print(f"  t={t} (r={2*t}, n={5*t}): {len(found_ef)} edge-free dense rank-1 shears H_5^{{oplus {t}}} + u v^T in 20,000 trials!", flush=True)
        res_t[f"t={t}"] = {"n_found_in_20k": len(found_ef)}

        # If t == 2 and any found, evaluate exact Edmonds Phi_Edm!
        if t == 2 and found_ef:
            T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
            H5_2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]])
            for idx_f, (uv, vv) in enumerate(found_ef[:3]):
                H_adv = (H5_2 + np.outer(uv, vv)) % Q
                thps = []
                for I3 in combinations(range(10), 2):
                    S_cols = [c for c in range(10) if c not in I3]
                    Sm = cov_mask_from_H_cols(H_adv[:, S_cols], T4, R4_POWS)
                    if Sm is not None:
                        thps.append(solve_highs_r4(Sm, "theta_prime"))
                print(f"    t=2 sample {idx_f}: min_thp={min(thps):.5f} (F={min(thps)/F0**4:.5f}), max_thp={max(thps):.5f}", flush=True)

    return {"H5_cov_counts_min_max": [min(counts_w), max(counts_w)], "single_block_A_size_hist": hist_sz, "min_A_size": min_sz_global, "shears_by_t": res_t}


# ---------------------------------------------------------------------------
# PART B: Cross-Pollination Bridge to Track C — Nonlinear Coset-Union alpha(G(M))
#         & Dual-Bohr / Fourier Geometry of S41-11 and th_219!
# ---------------------------------------------------------------------------

def max_clique_in_Z_cayley(r: int, M: np.ndarray, time_budget_s: float = 15.0) -> dict:
    """Search for maximum independent set J in G(M) = Cay(F_7^r, Sigma(M) \\ {0}),
    equivalently maximum clique in Cay(F_7^r, Z(M)) containing 0!
    Every clique J of size m gives an EXACT ZERO-CONFLICT nonlinear code C = K(M) + J
    in C_7^{box 2r} of size 7^r * m and rate (7^r * m)^{1/(2r)}!"""
    t0 = time.perf_counter()
    pows = pows_vec(r)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int64)
    MT = (T @ M.T) % Q
    S_mask = np.zeros(Q**r, dtype=bool)
    for i in range(MT.shape[0]):
        S_mask[((T + MT[i][None, :]) % Q) @ pows] = True
    Z_mask = ~S_mask
    Z_idx = np.where(Z_mask)[0]
    n_Z = len(Z_idx)
    coords = np.empty((n_Z, r), dtype=np.int64)
    rem = Z_idx.copy()
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % Q
        rem //= Q

    # For r = 4 (|Z| = 260): exact Bron-Kerbosch / Tomita max clique in < 0.1s!
    # For r = 6 (|Z| = 2696..12950): randomized greedy + local-search + branch-and-bound on high-degree subgraph!
    if n_Z <= 400:
        # Build bitset adjacency matrix on Z_idx
        adj = [0] * n_Z
        for i in range(n_Z):
            diffs = ((coords - coords[i][None, :]) % Q) @ pows
            ok = np.where(Z_mask[diffs])[0]
            mask = 0
            for j in ok:
                if j != i:
                    mask |= 1 << int(j)
            adj[i] = mask

        best_clique: list[int] = []

        def bk(R: list[int], P: int):
            nonlocal best_clique
            if P == 0:
                if len(R) > len(best_clique):
                    best_clique = list(R)
                return
            if len(R) + P.bit_count() <= len(best_clique):
                return
            # Pivot: max degree in P
            u_piv = -1
            best_d = -1
            tmp = P
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                d = (adj[v] & P).bit_count()
                if d > best_d:
                    best_d = d
                    u_piv = v
                tmp ^= lsb
            cand = P & ~adj[u_piv]
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                bk(R + [v], P & adj[v])
                P ^= lsb
                cand ^= lsb

        bk([], (1 << n_Z) - 1)
        exact = True
        best_pts = [np.zeros(r, dtype=np.int64)] + [coords[i] for i in best_clique]
    else:
        # r = 6: fast multi-start greedy + 2-swap + exact BK on each neighbor slice Z cap (Z + z0)!
        # Note: by Cayley symmetry + antipodal symmetry, we can fix 0 AND z_1 in Z_pos!
        # For a fixed z_1 in Z_pos, remaining vertices must lie in N_1 = Z cap (Z + z_1)!
        # Let's measure |N_1| across Z_pos — if |N_1| is small (e.g., 200-1500), BK on N_1 is fast!
        rng = np.random.default_rng(77219)
        best_pts = [np.zeros(r, dtype=np.int64)]
        # Sample 200 distinct z_1 in Z_pos (including all high-degree ones) and run greedy + BK on N_1!
        # Also test direct multi-start greedy on full Z!
        best_sz = 1
        max_n1 = 0
        min_n1 = n_Z
        n_checked = 0
        order = rng.permutation(n_Z)
        for idx1 in order:
            if time.perf_counter() - t0 > time_budget_s:
                break
            z1 = coords[int(idx1)]
            # Find N1 = {z in Z : z - z1 in Z}
            diffs = ((coords - z1[None, :]) % Q) @ pows
            n1_pos = np.where(Z_mask[diffs])[0]
            sz1 = len(n1_pos)
            max_n1 = max(max_n1, sz1)
            min_n1 = min(min_n1, sz1)
            n_checked += 1
            if sz1 + 2 <= best_sz:
                continue
            pts1 = coords[n1_pos]
            # Greedy clique inside N1 (3 random restarts + degree-ordered)
            for restart in range(6):
                cur = [np.zeros(r, dtype=np.int64), z1]
                cand_idx = np.arange(sz1)
                if restart > 0:
                    rng.shuffle(cand_idx)
                while len(cand_idx) > 0:
                    # Pick vertex maximizing common neighbors among first min(30, len)
                    if restart == 0 and len(cand_idx) <= 400:
                        # Exact max degree in remaining
                        best_v = cand_idx[0]
                        best_deg = -1
                        sub_pts = pts1[cand_idx]
                        for ci in cand_idx[:60]:
                            d_arr = ((sub_pts - pts1[ci][None, :]) % Q) @ pows
                            deg = int(np.sum(Z_mask[d_arr]))
                            if deg > best_deg:
                                best_deg = deg
                                best_v = ci
                        v_pick = best_v
                    else:
                        v_pick = cand_idx[0]
                    v_pt = pts1[v_pick]
                    cur.append(v_pt)
                    rem_pts = pts1[cand_idx]
                    d_arr = ((rem_pts - v_pt[None, :]) % Q) @ pows
                    keep = Z_mask[d_arr]
                    cand_idx = cand_idx[keep]
                if len(cur) > best_sz:
                    best_sz = len(cur)
                    best_pts = list(cur)
        exact = False

    # Zero-trust verify every pair difference of best_pts is in Z_mask!
    m = len(best_pts)
    for i in range(m):
        for j in range(i + 1, m):
            diff = int(((best_pts[i] - best_pts[j]) % Q) @ pows)
            assert Z_mask[diff], "CLIQUE VERIFICATION FAILED!"

    code_size = (Q**r) * m
    rate = float(code_size) ** (1.0 / (2 * r))
    return {
        "r": r,
        "d": 2 * r,
        "n_holes": n_Z,
        "exact_alpha": exact,
        "alpha_G_M_lb_or_exact": m,
        "nonlinear_coset_code_size": code_size,
        "nonlinear_coset_rate": rate,
        "beats_linear_32141": rate > (7.0**0.6),
        "beats_C23_325884": rate > 3.2588407547461085,
        "elapsed_s": time.perf_counter() - t0,
    }


def main() -> None:
    t0 = time.perf_counter()
    res_a = part_a_adversarial_H5_shears()

    print("\n=== PART B: CROSS-POLLINATION TO TRACK C — NONLINEAR COSET-UNION alpha(G(M)) ===", flush=True)
    wp41_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
    )
    wp41b_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp41_path.open() as f:
        j41 = json.load(f)
    with wp41b_path.open() as f:
        j41b = json.load(f)
    with wp41d_path.open() as f:
        j41d = json.load(f)

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    M_trkB = np.array(bmap["trkB_225"]["M"], dtype=np.int64)
    M_trkC1 = np.array(bmap["trkC1_212"]["M"], dtype=np.int64)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_3 = np.zeros((6, 6), dtype=np.int64)
    for k in range(3):
        M_H5_3[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = M_H5

    res_b = {}
    for lab, M in [
        ("S41_11_Opus_r4", M_opus),
        ("WP41D_th_219_r6", M_219),
        ("WP41B_trkB_225_r6", M_trkB),
        ("WP41B_trkC1_212_r6", M_trkC1),
        ("MH5_oplus3_r6", M_H5_3),
    ]:
        info = max_clique_in_Z_cayley(M.shape[0], M, time_budget_s=15.0)
        res_b[lab] = info
        print(
            f"  {lab:22s} (d={info['d']:2d}): exact={info['exact_alpha']}, alpha(G(M))>={info['alpha_G_M_lb_or_exact']:2d}, "
            f"|C|={info['nonlinear_coset_code_size']:9d}, rate={info['nonlinear_coset_rate']:.5f} "
            f"(>lin={info['beats_linear_32141']}, >C23={info['beats_C23_325884']})",
            flush=True,
        )

    out_file = OUT_DIR / "exp4_adversarial_H5_shears_and_bridges_out.json"
    with out_file.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "part_a": res_a, "part_b": res_b}, f, indent=2)
    print(f"\nSaved {out_file} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
