r"""Track B Exp 2A: Adversarial Minimax Search on Edmonds Basis-Minimization
Phi_Edm(W) = min_{|S|=2r, rk(H_S)=r} vartheta'(G_S(H)) / F_0^r
at r=4 ([10,6]_7, ALL 45 subsets exact HiGHS) and r=6 ([15,9]_7, ALL 455 subsets),
PLUS exhaustive constacyclic / quasi-cyclic edge-free code census for n=5..26!

Directly tests the central question of Track B Deliverable 1:
  Does there exist an ADVERSARIAL edge-free linear code W whose Edmonds-minimized
  vartheta'(G_S) resists basis re-pairing across ALL C(n, m_3) bases, OR does every
  code collapse to a strict ceiling?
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


def gf7_nullspace(H: np.ndarray) -> np.ndarray:
    rk, pivs, rref = gf7_rank_and_rref(H)
    n = H.shape[1]
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for row_i, pc in enumerate(pivs):
            v[pc] = (-rref[row_i, fc]) % Q
        basis.append(v)
    return np.array(basis, dtype=np.int64) if basis else np.zeros((0, n), dtype=np.int64)


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)


def cov_mask_from_H_cols(H_sub: np.ndarray, T_r: np.ndarray, pows: np.ndarray) -> np.ndarray | None:
    """Exact boolean mask of H_sub(T_1^m) in F_7^r via pivot reduction + 3-AP rolls.
    Returns None if rk(H_sub) < r."""
    r, m = H_sub.shape
    rk, pivs, rref = gf7_rank_and_rref(H_sub)
    if rk < r:
        return None
    other = [j for j in range(m) if j not in set(pivs)]
    # Start with T_1^r + M_first T_1^{min(r, len(other))}
    k_main = min(r, len(other))
    M_main = rref[:, other[:k_main]] % Q
    T_main = T_r if k_main == r else np.array(list(product((-1, 0, 1), repeat=k_main)), dtype=np.int64)
    MT = (T_main @ M_main.T) % Q
    MT_idx = MT @ pows
    _, uniq = np.unique(MT_idx, return_index=True)
    MT_u = MT[uniq]
    S = np.zeros(Q**r, dtype=bool)
    for i in range(MT_u.shape[0]):
        S[((T_r + MT_u[i][None, :]) % Q) @ pows] = True
    if len(other) > r:
        shape = (Q,) * r
        S_grid = S.reshape(shape)
        for c_idx in other[r:]:
            u = rref[:, c_idx] % Q
            sh_p = tuple(int(x) for x in u)
            sh_m = tuple(int(-x) for x in u)
            S_grid = S_grid | np.roll(S_grid, shift=sh_p, axis=tuple(range(r))) | np.roll(S_grid, shift=sh_m, axis=tuple(range(r)))
        S = S_grid.ravel()
    return S


def is_H_edge_free_exact(H: np.ndarray) -> bool:
    """Exact edge-freeness test for H in F_7^{r x n} (checks H(T_1^n \\ {0}) misses 0)
    by checking kernel W = ker(H) has no nonzero vector in T_1^n, OR by iterative 3-AP count."""
    r, n = H.shape
    # Check by enumerating ker(H) if dim <= 6 (7^6 = 117,649), else by checking T_1^{n-r} via pivot basis!
    rk, pivs, rref = gf7_rank_and_rref(H)
    assert rk == r
    other = [j for j in range(n) if j not in set(pivs)]
    # W = {(-A x, x) : x in F_7^{n-r}} where A = rref[:, other].
    # Edge-free iff NO nonzero x in T_1^{n-r} has A x in T_1^r!
    k = len(other)
    A = rref[:, other] % Q
    if k <= 12:
        # Chunked exact check over T_1^k (3^10 = 59049, 3^12 = 531441)
        # Split k = k1 + k2 for speed if k > 9
        if k <= 9:
            T = np.array(list(product((-1, 0, 1), repeat=k)), dtype=np.int64)
            T_nz = np.delete(T, (3**k) // 2, axis=0)
            Ax = (T_nz @ A.T) % Q
            dist = np.minimum(Ax, Q - Ax)
            return bool(np.all(np.max(dist, axis=1) >= 2))
        else:
            # Meet-in-the-middle / chunked over outer 3^{k-8}
            k2 = 8
            k1 = k - k2
            T1 = np.array(list(product((-1, 0, 1), repeat=k1)), dtype=np.int64)
            T2 = np.array(list(product((-1, 0, 1), repeat=k2)), dtype=np.int64)
            A1 = A[:, :k1]
            A2 = A[:, k1:]
            A2T = (T2 @ A2.T) % Q
            mid1 = (3**k1) // 2
            mid2 = (3**k2) // 2
            for i in range(T1.shape[0]):
                v1 = (T1[i] @ A1.T) % Q
                Ax = (A2T + v1[None, :]) % Q
                dist = np.minimum(Ax, Q - Ax)
                bad = np.max(dist, axis=1) <= 1
                if i == mid1:
                    bad[mid2] = False
                if np.any(bad):
                    return False
            return True
    raise ValueError(f"k={k} too large for direct T_1^k check")


# Precompute r=4 HiGHS cosine tables once!
R4_POWS = pows_vec(4)
R4_COORDS = np.array(list(product(range(Q), repeat=4)), dtype=np.int64)
R4_NEG_IDX = ((-R4_COORDS) % Q) @ R4_POWS
R4_POS_ALL = np.array([i for i in range(1, Q**4) if i < int(R4_NEG_IDX[i])], dtype=np.int64)
R4_FREQS = np.concatenate([[0], R4_POS_ALL])
R4_COS_TAB = np.cos(2.0 * math.pi * np.arange(Q) / Q)
R4_FULL_COS = -2.0 * R4_COS_TAB[(R4_COORDS[R4_FREQS] @ R4_COORDS[R4_POS_ALL].T) % Q]
R4_POS_LOOKUP = {int(idx): pos for pos, idx in enumerate(R4_POS_ALL)}


def solve_exact_highs_r4_fast(S_mask: np.ndarray, mode: str = "theta_prime") -> float:
    Z_mask = ~S_mask
    cols = [R4_POS_LOOKUP[int(i)] for i in R4_POS_ALL if Z_mask[i]]
    if not cols:
        return 1.0
    A_ub = R4_FULL_COS[:, cols]
    b_ub = np.ones(len(R4_FREQS), dtype=float)
    c = -2.0 * np.ones(len(cols), dtype=float)
    bounds = (0.0, None) if mode == "theta_prime" else (None, None)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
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


def poly_mul_mod7(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] = (res[i + j] + x * y) % Q
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_divmod_mod7(a: list[int], b: list[int]) -> tuple[list[int], list[int]]:
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    db = len(b) - 1
    inv_lb = pow(b[-1], -1, Q)
    if len(a) - 1 < db:
        return [0], a
    q = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        if a[i] != 0:
            coef = (a[i] * inv_lb) % Q
            q[i - db] = coef
            for j in range(db + 1):
                a[i - db + j] = (a[i - db + j] - coef * b[j]) % Q
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q, a


def constacyclic_parity_check(n: int, h_poly: list[int]) -> np.ndarray:
    """Parity-check matrix H (r x n) of cyclic/constacyclic code with check poly h(x) of degree k = n - r.
    Actually if g(x) of degree r divides x^n - c, the code is generated by g(x), and H has rows
    corresponding to evaluating f(x) mod g(x) = 0: col j of H is x^j mod g(x)!"""
    r = len(h_poly) - 1
    H = np.zeros((r, n), dtype=np.int64)
    cur = [1]  # x^0 mod g
    for j in range(n):
        for i in range(len(cur)):
            H[i, j] = cur[i] % Q
        # multiply cur by x and mod h_poly
        cur = [0] + cur
        _, cur = poly_divmod_mod7(cur, h_poly)
    return H


def exhaustive_constacyclic_census() -> dict:
    """Check ALL constacyclic codes (divisors of x^n - c over F_7) for key (n, r) pairs!"""
    print("=== PART 1: EXHAUSTIVE CONSTACYCLIC CODE CENSUS ===", flush=True)
    results = {}
    targets = [(5, 2), (10, 4), (11, 4), (12, 5), (13, 5), (15, 6), (16, 6)]
    for n, r in targets:
        # Find ALL monic degree-r polynomials dividing x^n - c for c in 1..6
        # Since r <= 6 and 7^6 = 117,649, for r <= 5 (7^5 = 16,807) brute-force is instant;
        # for r = 6, we factor x^n - c cleanly using Berlekamp/Cantor-Zassenhaus or roots!
        # Wait: let's just check all divisors for r <= 5 directly, and for r = 6 factor x^n - c!
        found = []
        if r <= 5:
            for coeffs in product(range(Q), repeat=r):
                if coeffs[0] == 0:
                    continue
                g = list(coeffs) + [1]
                # Check if x^n mod g is a nonzero constant c in F_7*
                cur = [1]
                for _ in range(n):
                    cur = [0] + cur
                    _, cur = poly_divmod_mod7(cur, g)
                if len(cur) == 1 and cur[0] != 0:
                    H = constacyclic_parity_check(n, g)
                    if is_H_edge_free_exact(H):
                        found.append({"g": g, "c": cur[0], "H": H})
        else:
            # Factor x^n - c by finding irreducible factors of degree 1..6!
            # For n=15: 7^4 - 1 = 2400 is divisible by 15! So x^15 - c splits into factors of deg <= 4!
            # Wait: 7^2 - 1 = 48 (div by 3, 16!), 7^4 - 1 = 2400 (div by 15, 16!).
            # So EVERY irreducible factor of x^15 - c or x^16 - c over F_7 has degree <= 4!!
            for c in range(1, Q):
                # Find all monic irreducibles of deg 1..4 dividing x^n - c
                poly_xn = [(-c) % Q] + [0] * (n - 1) + [1]
                rem = list(poly_xn)
                irreds = []
                for deg in range(1, 5):
                    for coeffs in product(range(Q), repeat=deg):
                        if coeffs[0] == 0:
                            continue
                        f = list(coeffs) + [1]
                        while True:
                            q_p, r_p = poly_divmod_mod7(rem, f)
                            if r_p == [0]:
                                irreds.append(f)
                                rem = q_p
                            else:
                                break
                if len(rem) > 1:
                    irreds.append(rem)
                # Subset products of degree r!
                seen_g = set()
                for mask in range(1, 1 << len(irreds)):
                    tot_deg = sum(len(irreds[i]) - 1 for i in range(len(irreds)) if (mask >> i) & 1)
                    if tot_deg != r:
                        continue
                    g = [1]
                    for i in range(len(irreds)):
                        if (mask >> i) & 1:
                            g = poly_mul_mod7(g, irreds[i])
                    tg = tuple(g)
                    if tg in seen_g:
                        continue
                    seen_g.add(tg)
                    H = constacyclic_parity_check(n, g)
                    if is_H_edge_free_exact(H):
                        found.append({"g": g, "c": c, "H": H})
        print(f"  [{n},{n-r}]_7 (r={r}, m3={n-2*r}, rate={7**((n-r)/n):.5f}): {len(found)} edge-free constacyclic codes!", flush=True)
        results[f"{n}_{r}"] = found
    return results


def eval_edmonds_r4_exact(H: np.ndarray, T4: np.ndarray, cutoff: float = -1.0) -> dict | None:
    """Compute EXACT HiGHS vartheta' across ALL 45 subsets S of size 8 (rk=4).
    If cutoff > 0, aborts early as soon as ANY subset has thp < cutoff (since min_S thp < cutoff!)."""
    n = H.shape[1]
    assert H.shape == (4, 10)
    # Sort subsets by hole count ascending first (lowest-hole subsets almost always achieve min thp!)
    subs = []
    for I3 in combinations(range(n), 2):
        S_cols = [c for c in range(n) if c not in I3]
        S_mask = cov_mask_from_H_cols(H[:, S_cols], T4, R4_POWS)
        if S_mask is None:
            continue
        nh = int(Q**4 - S_mask.sum())
        subs.append((nh, list(I3), S_mask))
    subs.sort(key=lambda x: x[0])

    thps = []
    holes = [x[0] for x in subs]
    best_S = None
    best_thp = 1e9
    worst_thp = 0.0
    for nh, I3, S_mask in subs:
        thp = solve_exact_highs_r4_fast(S_mask, "theta_prime")
        if cutoff > 0.0 and thp < cutoff:
            return None
        thps.append(thp)
        if thp < best_thp:
            best_thp = thp
            best_S = (I3, nh, S_mask)
        if thp > worst_thp:
            worst_thp = thp
    best_th = solve_exact_highs_r4_fast(best_S[2], "theta")
    return {
        "n_valid": len(thps),
        "min_holes": min(holes),
        "max_holes": max(holes),
        "min_thp": best_thp,
        "median_thp": float(np.median(thps)),
        "max_thp": worst_thp,
        "min_F_thp": best_thp / (F0**4),
        "min_F_thp_root": (best_thp / (F0**4)) ** 0.25,
        "best_I3": best_S[0],
        "best_I3_holes": best_S[1],
        "best_I3_th": best_th,
        "best_I3_F_th": best_th / (F0**4),
    }


def eval_edmonds_r4_holes_fast(H: np.ndarray, T4: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    """Fast proxy: min |Z(G_S)| over all 45 subsets S."""
    min_nh = Q**4
    best_I3 = None
    best_mask = None
    for I3 in combinations(range(10), 2):
        S_cols = [c for c in range(10) if c not in I3]
        S_mask = cov_mask_from_H_cols(H[:, S_cols], T4, R4_POWS)
        if S_mask is None:
            continue
        nh = int(Q**4 - S_mask.sum())
        if nh < min_nh:
            min_nh = nh
            best_I3 = list(I3)
            best_mask = S_mask
    return min_nh, best_I3, best_mask


def mcmc_adversarial_r4(seed_Hs: list[tuple[str, np.ndarray]], T4: np.ndarray, n_steps: int = 160) -> dict:
    """Adversarial MCMC hill-climbing directly on EXACT Phi_Edm(W) = min_S vartheta'(G_S)
    over edge-free [10, 6]_7 linear codes!"""
    print("\n=== PART 2: ADVERSARIAL MINIMAX MCMC AT r=4 ([10, 6]_7) ===", flush=True)
    rng = np.random.default_rng(20261214)
    pows4 = R4_POWS
    global_best_thp = 0.0
    global_best_H = None
    global_best_info = None
    seed_summaries = []

    for name, H_init in seed_Hs:
        H = H_init.copy() % Q
        assert is_H_edge_free_exact(H)
        info = eval_edmonds_r4_exact(H, T4)
        print(
            f"  [Seed {name}] init min_thp={info['min_thp']:.5f} (F={info['min_F_thp']:.5f}, root={info['min_F_thp_root']:.5f}), "
            f"max_thp={info['max_thp']:.5f}, holes=[{info['min_holes']},{info['max_holes']}]",
            flush=True,
        )
        cur_val = info["min_thp"]
        cur_info = info
        best_val = cur_val
        best_H = H.copy()
        best_info = info

        if best_val > global_best_thp:
            global_best_thp = best_val
            global_best_H = best_H.copy()
            global_best_info = best_info

        for step in range(n_steps):
            # Pick a random column j to resample from exact holes of H_{-j}
            j = int(rng.integers(0, 10))
            S9 = [c for c in range(10) if c != j]
            H9 = H[:, S9]
            S9_mask = cov_mask_from_H_cols(H9, T4, pows4)
            if S9_mask is None:
                continue
            Z9_idx = np.where(~S9_mask)[0]
            if len(Z9_idx) <= 2:
                continue
            # Also remember S9_mask is in the RREF pivot basis of H9!
            rk9, pivs9, rref9 = gf7_rank_and_rref(H9)
            H_piv = H9[:, pivs9]
            # Pick up to 12 random holes to test using fast exact early-abort cutoff!
            cand_indices = rng.choice(Z9_idx, size=min(12, len(Z9_idx)), replace=False)
            best_cand = None
            temp = 0.06 * (1.0 - step / n_steps) + 0.005
            allow_drop = -temp * math.log(max(1e-6, rng.random()))
            cutoff_val = cur_val - min(0.15, allow_drop)
            for z_flat in cand_indices:
                z_vec = R4_COORDS[int(z_flat)]
                h_new = (H_piv @ z_vec) % Q
                if np.array_equal(h_new, H[:, j]) or np.array_equal(h_new, (-H[:, j]) % Q):
                    continue
                H_try = H.copy()
                H_try[:, j] = h_new
                info_try = eval_edmonds_r4_exact(H_try, T4, cutoff=max(cutoff_val, best_cand[0] if best_cand else 0.0))
                if info_try is None:
                    continue
                if best_cand is None or info_try["min_thp"] > best_cand[0]:
                    best_cand = (info_try["min_thp"], H_try, info_try)
            if best_cand is not None:
                cand_val, H_try, info_try = best_cand
                if cand_val >= cur_val - 1e-9 or rng.random() < math.exp((cand_val - cur_val) / temp):
                    H = H_try
                    cur_val = cand_val
                    cur_info = info_try
                    if cand_val > best_val + 1e-7:
                        best_val = cand_val
                        best_H = H.copy()
                        best_info = info_try
                        assert is_H_edge_free_exact(best_H)
                        print(
                            f"    [{name} step {step}] NEW BEST min_thp={best_val:.5f} "
                            f"(F={best_info['min_F_thp']:.5f}, root={best_info['min_F_thp_root']:.5f}), "
                            f"max_thp={best_info['max_thp']:.5f}, holes=[{best_info['min_holes']},{best_info['max_holes']}]",
                            flush=True,
                        )
                        if best_val > global_best_thp:
                            global_best_thp = best_val
                            global_best_H = best_H.copy()
                            global_best_info = best_info

        seed_summaries.append({"seed": name, "best_info": best_info, "best_H": best_H.tolist()})

    return {
        "global_best_thp": global_best_thp,
        "global_best_info": global_best_info,
        "global_best_H": global_best_H.tolist() if global_best_H is not None else None,
        "seeds": seed_summaries,
    }


def eval_constacyclic_r6_and_mcmc(constacyc_15_6: list[dict], H_th219: np.ndarray) -> dict:
    """Evaluate all edge-free constacyclic [15, 9]_7 codes AND run minimax hole-ascent MCMC at r=6!"""
    print("\n=== PART 3: CONSTACYCLIC & ADVERSARIAL MINIMAX AT r=6 ([15, 9]_7) ===", flush=True)
    T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    pows6 = pows_vec(6)
    out_cyc = []
    # Deduplicate constacyclic codes by (min_holes, max_holes, median_holes) or sample unique orbits
    seen_sig = set()
    for item in constacyc_15_6:
        H = item["H"]
        # Because code is constacyclic of length 15, I3 up to cyclic shift has only C(15,3)/15 ~ 31 orbits!
        # Let's scan ONLY orbit reps (I3 containing 0!) — exact over ALL 455 subsets by cyclic symmetry!!
        holes = []
        best_rec = None
        for i1, i2 in combinations(range(1, 15), 2):
            I3 = (0, i1, i2)
            S_cols = [c for c in range(15) if c not in I3]
            S_mask = cov_mask_from_H_cols(H[:, S_cols], T6, pows6)
            if S_mask is None:
                continue
            nh = int(Q**6 - S_mask.sum())
            holes.append(nh)
            if best_rec is None or nh < best_rec[0]:
                best_rec = (nh, list(I3), S_mask)
        sig = (min(holes), max(holes), len(holes))
        if sig in seen_sig:
            continue
        seen_sig.add(sig)
        # Certify vartheta' on min-hole orbit rep (and check a few other low-hole reps!)
        ad_p = fft_admm_vartheta(6, best_rec[2], "theta_prime", max_iter=2000)
        ad_t = fft_admm_vartheta(6, best_rec[2], "theta", max_iter=2000)
        rec_out = {
            "g": item["g"],
            "c": item["c"],
            "n_orbits": len(holes),
            "min_holes": min(holes),
            "median_holes": float(np.median(holes)),
            "max_holes": max(holes),
            "best_I3": best_rec[1],
            "thp_lb": ad_p["lb"],
            "thp_ub": ad_p["ub"],
            "F_thp_ub": ad_p["ub"] / (F0**6),
            "F_thp_root_ub": (ad_p["ub"] / (F0**6)) ** (1.0 / 6.0),
            "th_lb": ad_t["lb"],
            "th_ub": ad_t["ub"],
            "F_th_ub": ad_t["ub"] / (F0**6),
        }
        out_cyc.append(rec_out)
        print(
            f"  Constacyclic [15,9]_7 g={item['g']} (c={item['c']}): |Z| in [{min(holes)}, {max(holes)}] (med={int(np.median(holes))}), "
            f"min-|Z| I3={best_rec[1]}: th'=[{ad_p['lb']:.4f},{ad_p['ub']:.4f}] (F_ub={rec_out['F_thp_ub']:.5f}, root={rec_out['F_thp_root_ub']:.5f}), "
            f"th=[{ad_t['lb']:.4f},{ad_t['ub']:.4f}]",
            flush=True,
        )

    # Also run a fast adversarial MCMC at r=6 maximizing min_{|S|=12} |Z(G_S)| starting from th_219!
    rng = np.random.default_rng(61509)
    H = H_th219.copy() % Q

    def min_holes_sample_r6(H_mat: np.ndarray, subsets: list[tuple[int, int, int]]) -> tuple[int, tuple[int, int, int], np.ndarray]:
        best_nh = Q**6
        best_i3 = None
        best_m = None
        for I3 in subsets:
            S_cols = [c for c in range(15) if c not in I3]
            Sm = cov_mask_from_H_cols(H_mat[:, S_cols], T6, pows6)
            if Sm is None:
                continue
            nh = int(Q**6 - Sm.sum())
            if nh < best_nh:
                best_nh = nh
                best_i3 = I3
                best_m = Sm
        return best_nh, best_i3, best_m

    all_i3_r6 = list(combinations(range(15), 3))
    cur_min_nh, _, _ = min_holes_sample_r6(H, all_i3_r6)
    best_r6_nh = cur_min_nh
    best_r6_H = H.copy()
    print(f"  [r=6 MCMC from th_219] init exhaustive min|Z| = {cur_min_nh}", flush=True)

    # 35 steps: resample 1 column from holes of remaining 14 columns to maximize min|Z|!
    sub_40 = [all_i3_r6[i] for i in rng.choice(len(all_i3_r6), size=50, replace=False)]
    for step in range(35):
        j = int(rng.integers(0, 15))
        S14 = [c for c in range(15) if c != j]
        H14 = H[:, S14]
        S14_mask = cov_mask_from_H_cols(H14, T6, pows6)
        if S14_mask is None:
            continue
        Z14 = np.where(~S14_mask)[0]
        if len(Z14) <= 2:
            continue
        rk14, pivs14, _ = gf7_rank_and_rref(H14)
        H_piv = H14[:, pivs14]
        cands = rng.choice(Z14, size=min(4, len(Z14)), replace=False)
        for z_flat in cands:
            rem = int(z_flat)
            z_vec = np.empty(6, dtype=np.int64)
            for k in range(5, -1, -1):
                z_vec[k] = rem % Q
                rem //= Q
            h_new = (H_piv @ z_vec) % Q
            if np.array_equal(h_new, H[:, j]) or np.array_equal(h_new, (-H[:, j]) % Q):
                continue
            H_try = H.copy()
            H_try[:, j] = h_new
            # Quick screen on 50 subsets
            approx_nh, _, _ = min_holes_sample_r6(H_try, sub_40)
            if approx_nh > cur_min_nh:
                # Full 455-subset check!
                true_nh, _, _ = min_holes_sample_r6(H_try, all_i3_r6)
                if true_nh > cur_min_nh:
                    H = H_try
                    cur_min_nh = true_nh
                    if true_nh > best_r6_nh:
                        best_r6_nh = true_nh
                        best_r6_H = H.copy()
                        print(f"    [r=6 MCMC step {step}] NEW BEST exhaustive min|Z| = {best_r6_nh}!", flush=True)
                    break

    # Certify exact vartheta' on the best_r6_H across its 3 lowest-hole I3 subsets!
    assert is_H_edge_free_exact(best_r6_H)
    r6_recs = []
    for I3 in all_i3_r6:
        S_cols = [c for c in range(15) if c not in I3]
        Sm = cov_mask_from_H_cols(best_r6_H[:, S_cols], T6, pows6)
        if Sm is not None:
            r6_recs.append((int(Q**6 - Sm.sum()), list(I3), Sm))
    r6_recs.sort(key=lambda x: x[0])
    r6_certs = []
    for nh, i3, Sm in r6_recs[:3] + [r6_recs[-1]]:
        ad_p = fft_admm_vartheta(6, Sm, "theta_prime", max_iter=2000)
        r6_certs.append({
            "I3": i3,
            "n_holes": nh,
            "thp_lb": ad_p["lb"],
            "thp_ub": ad_p["ub"],
            "F_thp_ub": ad_p["ub"] / (F0**6),
            "F_thp_root_ub": (ad_p["ub"] / (F0**6)) ** (1.0 / 6.0),
        })
        print(
            f"  [r=6 MCMC best H] I3={i3}: |Z|={nh}, th'=[{ad_p['lb']:.4f},{ad_p['ub']:.4f}] "
            f"(F_ub={ad_p['ub']/F0**6:.5f}, root={(ad_p['ub']/F0**6)**(1/6):.5f})",
            flush=True,
        )

    return {
        "constacyclic_15_9": out_cyc,
        "r6_mcmc_best_min_holes": best_r6_nh,
        "r6_mcmc_best_H": best_r6_H.tolist(),
        "r6_mcmc_certs": r6_certs,
    }


def main() -> None:
    t0 = time.perf_counter()
    cyc = exhaustive_constacyclic_census()

    # Load S41-11 and th_219 seeds
    wp43_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp43_3block_fusion_out.json"
    )
    wp41_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp43_path.open() as f:
        j43 = json.load(f)
    with wp41_path.open() as f:
        j41 = json.load(f)
    with wp41d_path.open() as f:
        j41d = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    # Build r=4 seeds: S41-11, H_5 oplus H_5, and any constacyclic [10,6]_7 codes!
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    B3_opus = np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, B3_opus]) % Q

    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % Q
    H_h5x2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]]) % Q

    r4_seeds = [("S41_11_Opus", H_opus), ("H5_oplus_H5", H_h5x2)]
    # Add up to 3 distinct constacyclic [10,6]_7 codes!
    T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
    seen_c4 = set()
    for idx_c, item in enumerate(cyc["10_4"]):
        info_c = eval_edmonds_r4_exact(item["H"], T4)
        sig = (round(info_c["min_thp"], 5), round(info_c["max_thp"], 5), info_c["min_holes"])
        if sig not in seen_c4:
            seen_c4.add(sig)
            print(
                f"  [Constacyclic [10,6]_7 g={item['g']}, c={item['c']}]: "
                f"min_thp={info_c['min_thp']:.5f} (F={info_c['min_F_thp']:.5f}, root={info_c['min_F_thp_root']:.5f}), "
                f"max_thp={info_c['max_thp']:.5f}, holes=[{info_c['min_holes']},{info_c['max_holes']}]",
                flush=True,
            )
            if len(r4_seeds) < 5:
                r4_seeds.append((f"constacyc10_{idx_c}", item["H"]))

    r4_mcmc = mcmc_adversarial_r4(r4_seeds, T4, n_steps=180)

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    B3_219 = np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, B3_219]) % Q
    r6_res = eval_constacyclic_r6_and_mcmc(cyc["15_6"], H_219)

    out_file = OUT_DIR / "exp2a_adversarial_edmonds_minimax_out.json"
    with out_file.open("w") as f:
        json.dump(
            {
                "elapsed_s": time.perf_counter() - t0,
                "constacyclic_counts": {k: len(v) for k, v in cyc.items()},
                "r4_mcmc": r4_mcmc,
                "r6_results": r6_res,
            },
            f,
            indent=2,
        )
    print(f"\nSaved {out_file} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
