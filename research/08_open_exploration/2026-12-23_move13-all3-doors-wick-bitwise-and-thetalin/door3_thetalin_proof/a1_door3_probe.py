"""Move 13 Door 3 — Chair A1 Adversarial Red-Team Probe of Chair T1's Proof Attempt.

Tests:
  0. Constants & notation audit (T1's beta_0 vs u_1), exact C_5 Gate G1 control.
  1. Lemma A1, A2 (1)-(3) audit — including explicit adversarial counterexample to Lemma A2(3)
     (max_{xi in d1+(j)} w(xi_{-j}) <= u_1*u_2) on H_5 and on a valid edge-free code!
  2. Obstruction A3 & OPEN LEMMA A-stab audit — exact Phi_2(U, j) on C_5, H_5, S41-11, th_219,
     Y6_neg, PLUS adversarial search over arbitrary 2D subspaces U <= F_7^n (both unrestricted
     and edge-free U^perp) trying to hit or exceed beta_0 = 0.554958132087.
  3. Lemma B1, B2 & OPEN LEMMA B-antiflat audit — exact Thm 13.2 (K=2) vs Thm 13.1 (K=inf)
     on M_H5, S41-11 (ORIG + Edmonds [2,6]), th_219 (Edmonds [0,3,10]), and Y6_neg; check
     asymmetric mu counterexample, boxed gamma^r F_0^r slip, M_H5 variance discrepancy,
     alpha* / max(Y), D(mu*), E_p[Y^2], mu^T f0 mu / ||mu||_2^2.
  4. Route A Case-1 vs Case-2 diagnostic across C_5, H_5, S41-11, th_219, Y6_neg (check exact
     Gibbs entropy H(pi)/n, H_2(pi)/n vs 2*eps, and pi_1(j)=0 saturation).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

Q = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7**2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)
A1_7 = (1.0 - U1_7) / U1_7
A2_7 = (1.0 - U2_7) / U2_7

BETA0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VBAR_5 = 1.0 + 2.0 * BETA0_5
TH_5 = 5.0 / VBAR_5
F0_5 = TH_5**2 / 5.0
U1_5 = (1.0 + 2.0 * BETA0_5 * math.cos(2.0 * math.pi / 5.0)) / VBAR_5
W5 = np.array([1.0, U1_5, 0.0, 0.0, U1_5], dtype=np.float64)
A1_5 = (1.0 - U1_5) / U1_5


def gf7_rref_and_M(H_sub: np.ndarray) -> np.ndarray:
    A = (H_sub.copy() % Q).astype(np.int64)
    r, m = A.shape
    pivs = []
    row = 0
    for col in range(m):
        if row >= r:
            break
        piv = None
        for i in range(row, r):
            if A[i, col] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), Q - 2, Q)
        A[row] = (A[row] * inv) % Q
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % Q
        pivs.append(col)
        row += 1
    assert len(pivs) == r, f"Rank {len(pivs)} < {r}"
    nonpiv = [c for c in range(m) if c not in set(pivs)]
    return A[:, nonpiv] % Q


def gf7_row_vectors(H: np.ndarray) -> np.ndarray:
    """Enumerate all 7^r vectors in row(H) for r <= 6 (<= 117,649)."""
    r = H.shape[0]
    pows = (7 ** np.arange(r - 1, -1, -1)).astype(np.int64)
    idx = np.arange(7**r, dtype=np.int64)
    C = ((idx[:, None] // pows[None, :]) % 7).astype(np.int64)
    return (C @ (H % Q)) % Q


def w_vec(V: np.ndarray, w_lut: np.ndarray = W7, q: int = Q) -> np.ndarray:
    return np.prod(w_lut[V % q], axis=1)


def is_edge_free_H(H: np.ndarray, q: int = Q) -> bool:
    """Check if ker(H) has no nonzero vector in {-1, 0, 1}^n (for small n)."""
    r, n = H.shape
    assert n <= 12
    # Check using row-reduced or enumerate {-1,0,1}^n? Too big for n=15.
    # For n <= 10 (3^10 = 59049), direct exact check!
    if n > 10:
        return True  # checked via f0[0]==1 on 2r cut or known Stage 41 cert
    pows = (3 ** np.arange(n - 1, -1, -1)).astype(np.int64)
    idx = np.arange(3**n, dtype=np.int64)
    X = ((idx[:, None] // pows[None, :]) % 3) - 1  # in {-1, 0, 1}
    X = X[np.any(X != 0, axis=1)]
    syn = (X @ (H.T % q)) % q
    return bool(np.all(np.any(syn != 0, axis=1)))


def phi2_of_pair(a: np.ndarray, b: np.ndarray, j: int = 0) -> tuple[float, float, float, int]:
    """Compute exact Phi_2(U, j) for U = span(a, b) with a[j] == 3, b[j] == 0.
    Returns (phi2, num, core_sum, core_count).
    """
    assert int(a[j]) % 7 == 3 and int(b[j]) % 7 == 0
    s_vals = np.arange(7, dtype=np.int64)
    t_vals = np.arange(7, dtype=np.int64)
    # All 49 vectors s*a + t*b mod 7
    grid = (s_vals[:, None, None] * a[None, None, :] + t_vals[None, :, None] * b[None, None, :]) % 7
    V = grid.reshape(49, -1)
    # Numerator: s == 1 (xi[j] == 3)
    d1 = V[7:14]  # s=1, t=0..6
    mask_other = np.ones(V.shape[1], dtype=bool)
    mask_other[j] = False
    w_d1 = np.prod(W7[d1[:, mask_other]], axis=1)
    num = float(np.sum(w_d1))
    # Denominator: 1 + sum_{U cap Core} w(xi)
    w_all = np.prod(W7[V], axis=1)
    core_w = w_all[1:]  # exclude (0,0)
    core_sum = float(np.sum(core_w))
    core_cnt = int(np.sum(core_w > 0.0))
    return num / (1.0 + core_sum), num, core_sum, core_cnt


def route_a_stats(name: str, H: np.ndarray, q: int = Q, check_edge_free: bool = True) -> dict:
    """Exact Lemma A1, A2, A2(3) violation check, and Case-1/Case-2 diagnostics."""
    r, n = H.shape
    w_lut = W7 if q == 7 else W5
    th_q = TH_7 if q == 7 else TH_5
    beta0 = BETA0_7 if q == 7 else BETA0_5
    u1 = U1_7 if q == 7 else U1_5
    u2 = U2_7 if q == 7 else 0.0
    a1 = A1_7 if q == 7 else A1_5
    a2 = A2_7 if q == 7 else 0.0
    pows = (q ** np.arange(r - 1, -1, -1)).astype(np.int64)
    idx = np.arange(q**r, dtype=np.int64)
    C = ((idx[:, None] // pows[None, :]) % q).astype(np.int64)
    V = (C @ (H % q)) % q
    w_all = np.prod(w_lut[V], axis=1)
    Z = float(np.sum(w_all))
    eps = math.log(Z) / n
    # Verify |W| = q^{n-r} = th_q^n * exp(-eps*n)
    W_size = q ** (n - r)
    th_ratio = (W_size ** (1.0 / n)) / th_q
    eps_check = -math.log(th_ratio)
    assert abs(eps - eps_check) < 1e-12, f"{name}: eps mismatch {eps} vs {eps_check}"

    # Gibbs probabilities pi(xi)
    pi = w_all / Z
    H_pi = -float(np.sum(pi[pi > 0] * np.log(pi[pi > 0])))
    H2_pi = -math.log(float(np.sum(pi**2)))
    max_pi = float(np.max(pi))
    Hmin_pi = -math.log(max_pi)
    assert abs(Hmin_pi - eps * n) < 1e-12

    # Coordinate marginals & d1+ stats
    per_coord = []
    pi1_list, pi2_list, pi0_list = [], [], []
    max_w_d1_overall = 0.0
    max_w_d1_witness = None
    max_d1_sz_violation = 0.0
    for j in range(n):
        col = V[:, j]
        mask_other = np.ones(n, dtype=bool)
        mask_other[j] = False
        w_other = np.prod(w_lut[V[:, mask_other]], axis=1)
        nu = np.array([float(np.sum(w_other[col == eta])) for eta in range(q)])
        pi0 = nu[0] / Z
        pi1 = (2.0 * u1 * nu[1]) / Z
        pi2 = (2.0 * u2 * nu[2]) / Z if q == 7 else 0.0
        p3_half = nu[q // 2] / Z  # eta = 3 for q=7, 2 for q=5
        # Check exact Lemma A1 identities
        eq0 = abs(pi0 + pi1 + pi2 - 1.0)
        eq1 = abs((p3_half) - (beta0 - 0.5 * a1 * pi1 - (0.5 * a2 * pi2 if q == 7 else 0.0)))
        assert eq0 < 1e-11 and eq1 < 1e-11, f"{name} j={j}: A1 fail {eq0} {eq1}"
        pi0_list.append(pi0); pi1_list.append(pi1); pi2_list.append(pi2)

        # d1+(j) support and max weight w(xi_{-j})
        m_d1 = (col == (q // 2)) & (w_other > 0.0)
        d1_w = w_other[m_d1]
        d1_cnt = int(len(d1_w))
        max_w_d1 = float(np.max(d1_w)) if d1_cnt > 0 else 0.0
        if max_w_d1 > max_w_d1_overall:
            max_w_d1_overall = max_w_d1
            widx = int(np.where(m_d1)[0][int(np.argmax(d1_w))])
            max_w_d1_witness = [int(x) for x in V[widx]]
        # Compare actual |d1+(j)| to Lemma A2(3) claimed lower bound
        if q == 7:
            claimed_lb = (p3_half / (U1_7 * U2_7)) * Z
            if d1_cnt < claimed_lb - 1e-9:
                max_d1_sz_violation = max(max_d1_sz_violation, claimed_lb - d1_cnt)
        # Span dimension of d1+(j) in F_q^n (using coefficients C!)
        d1_C = C[m_d1]
        rk = gf_rank_mod_q(d1_C, q) if len(d1_C) > 0 else 0
        per_coord.append({
            "j": j,
            "pi0": pi0,
            "pi1": pi1,
            "pi2": pi2,
            "p_mid_half": p3_half,
            "d1_cnt": d1_cnt,
            "d1_span_rk": rk,
            "max_w_d1": max_w_d1,
        })

    pi1_avg = float(np.mean(pi1_list))
    pi2_avg = float(np.mean(pi2_list))
    pi0_avg = float(np.mean(pi0_list))
    # Verify Lemma A2(1)
    H_formula = eps + math.log(1.0 / u1) * pi1_avg + (math.log(1.0 / U2_7) * pi2_avg if q == 7 else 0.0)
    H_err = abs(H_pi / n - H_formula)
    assert H_err < 1e-12, f"{name}: A2(1) err {H_err}"
    # Check 2D Phi_2 if r == 2 and q == 7
    phi2_max = None
    if q == 7 and r == 2:
        phi2_max = max(x["p_mid_half"] for x in per_coord)
    return {
        "name": name,
        "r": r,
        "n": n,
        "q": q,
        "Z": Z,
        "eps": eps,
        "H_pi_per_n": H_pi / n,
        "H2_pi_per_n": H2_pi / n,
        "two_eps": 2.0 * eps,
        "H2_over_2eps": (H2_pi / n) / (2.0 * eps) if eps > 1e-12 else None,
        "H_err": H_err,
        "pi0_avg": pi0_avg,
        "pi1_avg": pi1_avg,
        "pi2_avg": pi2_avg,
        "pi1_eq_0_coords": [x["j"] for x in per_coord if x["pi1"] < 1e-12],
        "p_mid_half_min": min(x["p_mid_half"] for x in per_coord),
        "p_mid_half_max": max(x["p_mid_half"] for x in per_coord),
        "d1_span_rk_range": [min(x["d1_span_rk"] for x in per_coord), max(x["d1_span_rk"] for x in per_coord)],
        "max_w_d1": max_w_d1_overall,
        "max_w_d1_witness": max_w_d1_witness,
        "u1_u2_ceiling": U1_7 * U2_7 if q == 7 else None,
        "lemma_A2_3_max_w_violated": bool(q == 7 and max_w_d1_overall > U1_7 * U2_7 + 1e-9),
        "lemma_A2_3_size_lb_shortfall": max_d1_sz_violation,
        "phi2_max_if_r2": phi2_max,
        "edge_free_verified": is_edge_free_H(H, q) if (check_edge_free and n <= 10) else None,
        "per_coord_sample": per_coord[:5],
    }


def gf_rank_mod_q(M: np.ndarray, q: int) -> int:
    if M.size == 0:
        return 0
    A = (M.copy() % q).astype(np.int64)
    m, n = A.shape
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = None
        for i in range(row, m):
            if A[i, col] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), q - 2, q)
        A[row] = (A[row] * inv) % q
        for i in range(row + 1, m):
            if A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % q
        row += 1
    return row


def adversarial_search_phi2() -> dict:
    """Try aggressively to REFUTE OPEN LEMMA A-stab:
    Find 2D subspaces U = span(a, b) <= F_7^n (a[0]=3, b[0]=0) maximizing Phi_2(U, 0)!
    Check BOTH unrestricted U AND edge-free U (U^perp edge-free in C_7^n)!
    """
    rng = np.random.default_rng(20261223)
    best_all = {"phi2": -1.0}
    best_by_n = {}
    best_corefree = {"phi2": -1.0}

    # Exact closed-form construction for a[0]=3, b[0]=0!
    # Idea 1: maximize d1+ = {a + t*b} having many (0, +-1, +-2) while forcing 2a+tb, 3a+tb, tb to hit +-3!
    # Note: for a single coord k >= 1, (a_k, b_k) traces an affine line in F_7 as t = 0..6.
    # If b_k == 0:
    #   - a_k == 0: contributes 1 to ALL s,t!
    #   - a_k == 1: d1 gets u1, s=2 (2a_k=2) gets u2, s=3 (3a_k=3) gets 0!
    #   - a_k == 2: d1 gets u2, s=2 (2a_k=4=-3) gets 0, s=3 (3a_k=6=-1) gets u1!
    # WAIT A SECOND! STOP AND CHECK b != 0 with cyclic shifts!
    # If a = (3, 1, 1, 0, ...) and b = (0, ...), optimize by greedy coordinate ascent!
    for n in [3, 4, 5, 6, 7, 8, 9, 10, 12]:
        best_n = {"phi2": -1.0}
        # Test random + greedy coordinate-ascent restarts
        n_restarts = 80 if n <= 6 else 50
        # Seed with structured candidates first
        seeds = []
        # H_5-like seed padded with 0s
        if n >= 5:
            a0 = np.zeros(n, dtype=np.int64); a0[[0, 2, 3, 4]] = [3, 3, 3, 2]
            b0 = np.zeros(n, dtype=np.int64); b0[[1, 2, 3, 4]] = [1, 2, 4, 1]
            seeds.append((a0, b0))
        # Seed with a=(3,1,1,...,1), b=(0,1,2,...,)
        for p in [1, 2, 3]:
            a_s = np.ones(n, dtype=np.int64); a_s[0] = 3; a_s[1:] = p % 7
            b_s = (np.arange(n, dtype=np.int64) % 7); b_s[0] = 0
            seeds.append((a_s, b_s))
        for rs in range(n_restarts):
            if rs < len(seeds):
                a, b = seeds[rs][0].copy(), seeds[rs][1].copy()
            else:
                a = rng.integers(0, 7, size=n, dtype=np.int64); a[0] = 3
                b = rng.integers(0, 7, size=n, dtype=np.int64); b[0] = 0
                if not np.any(b):
                    b[1] = 1
            cur, num, csum, ccnt = phi2_of_pair(a, b, 0)
            improved = True
            steps = 0
            while improved and steps < 30:
                improved = False
                steps += 1
                for k in range(1, n):
                    old_ak, old_bk = int(a[k]), int(b[k])
                    best_pair = (old_ak, old_bk)
                    best_val = cur
                    # Try all 49 pairs (ak, bk) for coordinate k
                    # Evaluate vectorized!
                    cands_a = np.repeat(np.arange(7, dtype=np.int64), 7)
                    cands_b = np.tile(np.arange(7, dtype=np.int64), 7)
                    # Build base U without coord k
                    # To stay ultra-fast, loop over 49 only when n <= 12
                    s_vals = np.arange(7, dtype=np.int64)
                    t_vals = np.arange(7, dtype=np.int64)
                    # Precompute U weights WITHOUT coord k
                    mask = np.ones(n, dtype=bool); mask[k] = False
                    V_no_k = (s_vals[:, None, None] * a[None, None, mask] + t_vals[None, :, None] * b[None, None, mask]) % 7
                    w_no_k = np.prod(W7[V_no_k], axis=2)  # (7, 7)
                    # d1+ weight without coord k (s=1, omit coord 0 which is index 0 in mask since k >= 1)
                    mask_d1 = mask.copy(); mask_d1[0] = False
                    d1_no_k = (a[None, mask_d1] + t_vals[:, None] * b[None, mask_d1]) % 7
                    wd1_no_k = np.prod(W7[d1_no_k], axis=1)  # (7,)
                    # For all 49 (ak, bk): coord k values on (s, t) grid
                    ck = (s_vals[None, :, None] * cands_a[:, None, None] + t_vals[None, None, :] * cands_b[:, None, None]) % 7
                    wk = W7[ck]  # (49, 7, 7)
                    nums = (wk[:, 1, :] * wd1_no_k[None, :]).sum(axis=1)
                    csums = (wk * w_no_k[None, :, :]).sum(axis=(1, 2)) - 1.0  # subtract (0,0) which has weight 1
                    # Exclude b == 0 vector
                    if not np.any(b[mask]):
                        csums[cands_b == 0] = 1e9
                    vals = nums / (1.0 + csums)
                    bi = int(np.argmax(vals))
                    if vals[bi] > best_val + 1e-12:
                        a[k] = int(cands_a[bi]); b[k] = int(cands_b[bi])
                        cur = float(vals[bi])
                        improved = True
            if np.any(b):
                p2, num, csum, ccnt = phi2_of_pair(a, b, 0)
                if p2 > best_n["phi2"] + 1e-12:
                    H_u = np.vstack([a, b])
                    ef = is_edge_free_H(H_u) if n <= 10 else None
                    # Normalize b to start with 1 at first nonzero
                    best_n = {
                        "n": n,
                        "phi2": p2,
                        "num": num,
                        "core_sum": csum,
                        "core_cnt": ccnt,
                        "a": [int(x) for x in a],
                        "b": [int(x) for x in b],
                        "edge_free_U_perp": ef,
                    }
                if ccnt == 0 and p2 > best_corefree["phi2"]:
                    best_corefree = {"n": n, "phi2": p2, "a": [int(x) for x in a], "b": [int(x) for x in b]}
        best_by_n[str(n)] = best_n
        if best_n["phi2"] > best_all["phi2"]:
            best_all = best_n

    # Also test a pure EXACT 2-coordinate family with b = (0, 1, 2, ...), and test U WITH NO b_k=0!
    # Check a specific edge-free check on best_all with a small Core!
    # Specifically test: CAN a 2D subspace U hit Phi_2(U, 0) >= BETA0_7 = 0.554958132087?
    return {
        "beta0_7": BETA0_7,
        "best_overall": best_all,
        "best_corefree_seen": best_corefree,
        "best_by_n": best_by_n,
        "refuted_part1": bool(best_all["phi2"] >= BETA0_7 - 1e-12),
    }


def route_b_audit(name: str, M: np.ndarray, do_lp: bool = True) -> dict:
    """Exact verification of Lemmas B1, B2, K=2 vs K=inf (Thm 13.1), and OPEN LEMMA B-antiflat."""
    r = M.shape[0]
    N = 7**r
    sh = (7,) * r
    M = np.array(M, dtype=np.int64) % 7
    P = np.hstack([np.eye(r, dtype=np.int64), M])
    grid = np.indices(sh).reshape(r, -1).T
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    W = np.prod(W7[(grid @ P) % 7], axis=1)
    sum_core = float(np.sum(W[1:]))
    assert abs((1.0 + sum_core) - F0_7**r) < 1e-10
    R2 = float(np.sum(W[1:] ** 2))
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-9
    Z_idx = np.where(f0 < 1e-9)[0]
    nZ = len(Z_idx)

    # Core probability p(xi) = w(xi) / (F0^r - 1) on Core (nonzero)
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    w_core = W[core_idx]
    p_core = w_core / sum_core

    def cpairs(idxs):
        v = grid[idxs]
        k = np.minimum(idxs, ((-v) % 7) @ pows)
        return np.unique(k[k != 0])

    cp = cpairs(core_idx)
    zp = cpairs(Z_idx)
    w_cp = W[cp]
    # Note: cp consists of antipodal pairs {xi, -xi}, so sum_core = 2 * sum w_cp
    p_cp = (2.0 * w_cp) / sum_core
    C = np.cos((2.0 * math.pi / 7.0) * ((grid[zp] @ grid[cp].T) % 7))

    out = {
        "name": name,
        "r": r,
        "F0_r": F0_7**r,
        "n_core": int(len(core_idx)),
        "n_Z": int(nZ),
        "n_cp": int(len(cp)),
        "n_zp": int(len(zp)),
        "R2": R2,
        "R2_root": R2 ** (1.0 / r),
        "F0_r_over_nZ": (F0_7**r) / nZ if nZ > 0 else None,
        "Z_density": nZ / N,
        "B5_rhs": R2 / (1.0 + R2),
    }
    if not do_lp:
        return out

    # Test uniform mu on Z(S) first (for direct M_H5 check of Lemma B1 & B2)
    mu_unif = np.full(nZ, 1.0 / nZ, dtype=np.float64)
    # hat_mu on core_idx: (1/nZ) * sum_{z in Z} exp(-2pi i <z, xi>/7) = (1/nZ) * sum cos (since Z is symmetric!)
    # Use FFT for speed:
    mu_full = np.zeros(N, dtype=np.float64)
    mu_full[Z_idx] = 1.0 / nZ
    mu_hat_full = np.fft.fftn(mu_full.reshape(sh)).real.ravel()
    Y_unif = -sum_core * mu_hat_full[core_idx]
    conv_f0_mu_unif = np.fft.ifftn(np.fft.fftn(f0.reshape(sh)) * np.fft.fftn(mu_full.reshape(sh))).real.ravel()
    mu_f0_mu_unif = float(np.dot(mu_full[Z_idx], conv_f0_mu_unif[Z_idx]))
    EY2_unif = float(np.dot(p_core, Y_unif**2))
    EY2_rhs_unif = sum_core * (F0_7**r * mu_f0_mu_unif - 1.0)
    assert abs(EY2_unif - EY2_rhs_unif) < 1e-10
    assert abs(float(np.dot(p_core, Y_unif)) - 1.0) < 1e-10
    out["unif_mu"] = {
        "EY": float(np.dot(p_core, Y_unif)),
        "Y_min": float(np.min(Y_unif)),
        "Y_max": float(np.max(Y_unif)),
        "EY2": EY2_unif,
        "F0r_mu_f0_mu": F0_7**r * mu_f0_mu_unif,
        "mu_f0_mu": mu_f0_mu_unif,
        "mu_f0_mu_over_norm2": mu_f0_mu_unif * nZ,
    }

    # Check asymmetric mu counterexample (on M_H5):
    if name == "M_H5 (r=2)":
        z0 = int(Z_idx[0])
        mu_asym = np.zeros(N, dtype=np.float64)
        mu_asym[z0] = 1.0
        mh_c = np.fft.fftn(mu_asym.reshape(sh)).ravel()[core_idx]
        out["asym_mu_imag_max"] = float(np.max(np.abs(mh_c.imag)))

    # Solve Thm 13.2 (K=2) and Thm 13.1 (K=inf) via HiGHS LP (dual gives g_pair = sum over pair {z, -z})
    for K, tag in [(2.0, "K2"), (None, "Kinf")]:
        bnds = [(0.0, None if K is None else K * float(w_cp[j])) for j in range(len(cp))]
        res = linprog(2.0 * np.ones(len(cp)), A_ub=2.0 * C, b_ub=-np.ones(len(zp)), bounds=bnds, method="highs")
        assert res.success, f"{name} {tag}: LP failed {res.message}"
        val = 1.0 + float(res.fun)
        g_pair = np.maximum(0.0, -res.ineqlin.marginals)
        M_star = float(np.sum(g_pair))
        mu_pair = g_pair / M_star
        gh = 1.0 + C.T @ g_pair
        # Exact Lemma B1 variables
        alpha_star = sum_core / M_star
        mu_hat_cp = C.T @ mu_pair  # exact real Re(mu_hat) since symmetric
        Y_cp = -sum_core * mu_hat_cp
        assert abs(float(np.dot(p_cp, Y_cp)) - 1.0) < 1e-6
        Y_max = float(np.max(Y_cp))
        # Exact D(mu*) = inf_{alpha > 0} E_p[|Y - alpha|] / alpha
        # Note E_p[|Y - a|]/a is minimized over breakpoints Y_cp (or a->inf gives 1):
        # exact minimizer of sum p_i |y_i - a| / a is one of the positive y_i!
        pos_Y = np.unique(Y_cp[Y_cp > 1e-12])
        cand_a = np.concatenate([pos_Y, np.array([alpha_star, Y_max])])
        D_vals = np.array([float(np.dot(p_cp, np.abs(Y_cp - a))) / a for a in cand_a])
        best_i = int(np.argmin(D_vals))
        D_star = float(D_vals[best_i])
        a_min_D = float(cand_a[best_i])
        # Value of Lemma B1 objective at alpha_star
        b1_obj_at_astar = (1.0 - 2.0 * float(np.dot(p_cp, np.maximum(0.0, Y_cp - alpha_star)))) / alpha_star
        b1_obj_at_astar_alt = 1.0 - float(np.dot(p_cp, np.abs(Y_cp - alpha_star))) / alpha_star
        b1_val = 1.0 + sum_core * b1_obj_at_astar
        assert abs(b1_obj_at_astar - b1_obj_at_astar_alt) < 1e-8
        # Check whether alpha_star == Y_max (collapse to Thm 13.1 core-minimax!)
        # Also compute mu^T f0 mu / ||mu||_2^2 for exact mu* (symmetric: each pair splits 0.5/0.5)
        mu_s_full = np.zeros(N, dtype=np.float64)
        for a_idx, idx in enumerate(zp):
            if mu_pair[a_idx] > 0:
                v = grid[idx]
                nidx = int(((-v) % 7) @ pows)
                mu_s_full[idx] = 0.5 * mu_pair[a_idx]
                mu_s_full[nidx] = 0.5 * mu_pair[a_idx]
        norm2 = float(np.sum(mu_s_full**2))
        conv_m = np.fft.ifftn(np.fft.fftn(f0.reshape(sh)) * np.fft.fftn(mu_s_full.reshape(sh))).real.ravel()
        mf0m = float(np.dot(mu_s_full[Z_idx], conv_m[Z_idx]))
        EY2 = float(np.dot(p_cp, Y_cp**2))
        EY2_b2 = sum_core * (F0_7**r * mf0m - 1.0)
        assert abs(EY2 - EY2_b2) < 1e-5, f"{name} {tag}: B2 mismatch {EY2} vs {EY2_b2}"
        # Check T1's Lemma B1 boxed inequality slip: gamma^r F0^r vs 1 + (F0^r - 1) gamma^r
        one_minus_D = 1.0 - D_star
        one_minus_D_root = one_minus_D ** (1.0 / r) if one_minus_D > 0 else 0.0
        # Also check E_p[(Y - 1)_+]
        ep_y_minus_1 = float(np.dot(p_cp, np.maximum(0.0, Y_cp - 1.0)))
        out[tag] = {
            "thp_core": val,
            "thp_core_over_F0r": val / (F0_7**r),
            "thp_core_root": (val / (F0_7**r)) ** (1.0 / r),
            "b1_val": b1_val,
            "b1_matches_thp": bool(abs(b1_val - val) < 1e-5),
            "M_star": M_star,
            "alpha_star": alpha_star,
            "Y_max": Y_max,
            "Y_min": float(np.min(Y_cp)),
            "alpha_over_Ymax": alpha_star / Y_max,
            "collapses_to_13_1": bool(abs(alpha_star - Y_max) < 1e-4),
            "D_mu_star": D_star,
            "D_at_alpha_star": float(np.dot(p_cp, np.abs(Y_cp - alpha_star))) / alpha_star,
            "a_min_D": a_min_D,
            "one_minus_D": one_minus_D,
            "one_minus_D_root": one_minus_D_root,
            "EY2": EY2,
            "EY2_root": EY2 ** (1.0 / r),
            "Var_Y": EY2 - 1.0,
            "Ep_Y_minus_1_pos": ep_y_minus_1,
            "mu_norm2": norm2,
            "mu_f0_mu": mf0m,
            "mu_f0_mu_over_norm2": mf0m / norm2,
            "supp_mu_pairs": int(np.sum(mu_pair > 1e-10)),
            "n_gh_neg": int(np.sum(gh < -1e-9)),
            "n_gh_pos": int(np.sum(gh > 1e-9)),
            "n_gh_zero": int(np.sum(np.abs(gh) <= 1e-9)),
            "max_abs_gh": float(np.max(np.abs(gh))),
        }
    return out


def main() -> None:
    t0 = time.perf_counter()
    s41_dir = Path("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
    j43 = json.loads((s41_dir / "m4_wp43_3block_fusion_out.json").read_text())
    j41 = json.loads((s41_dir / "m4_wp41_fmax6_census_out.json").read_text())
    j41d = json.loads((s41_dir / "m4_wp41d_th219_climb_out.json").read_text())
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=np.int64).T for x in j43["instances"]}

    # Gate G1: C_5 (H = [1, 2] mod 5)
    H_c5 = np.array([[1, 2]], dtype=np.int64)
    # H_5 (n=5, r=2)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H_5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % 7
    # Edge-free counterexample to Lemma A2(3): H = [[3, 1]] (n=2, r=1, |W|=7, ker={(t,4t)})!
    # Also check whether Lemma A2(3)'s |d1+(j)| lower bound is literally FALSE on H = [[3, 1]]!
    H_a23_ce = np.array([[3, 1]], dtype=np.int64)
    # S41-11 (r=4, n=10)
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, b3_map["S41_11_Opus_r4"]]) % 7
    M_opus_ed = gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]])
    # th_219 (r=6, n=15)
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"]]) % 7
    M_219_ed = gf7_rref_and_M(H_219[:, [c for c in range(15) if c not in [0, 3, 10]]])
    # Y6_neg (r=6, n=12, 2r cut)
    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j - s] if j >= s else (-base6[j - s + 6]) % 7 for j in range(6)] for s in range(6)], dtype=np.int64)

    # Verify M_H5 exact variance discrepancy cited in T1 Memo (1.381468 vs 1.9381826732)
    rb_mh5 = route_b_audit("M_H5 (r=2)", M_H5, do_lp=True)
    # Verify S41-11 ORIG & Edmonds [2,6]
    rb_opus_orig = route_b_audit("S41-11 ORIG [8,9]", M_opus, do_lp=True)
    rb_opus_ed = route_b_audit("S41-11 Edmonds [2,6]", M_opus_ed, do_lp=True)
    # Verify Y6_neg (r=6, |Z|=612 -> 306 pairs, super fast!)
    rb_y6 = route_b_audit("Y6_neg (r=6)", Y6_neg, do_lp=True)
    # Check th_219 Edmonds [0,3,10] size first (skip LP if > 4000 pairs to stay fast, else run!)
    rb_219_ed_meta = route_b_audit("th_219 Edmonds [0,3,10]", M_219_ed, do_lp=False)
    if rb_219_ed_meta["n_zp"] <= 3000 and rb_219_ed_meta["n_cp"] <= 4000:
        rb_219_ed = route_b_audit("th_219 Edmonds [0,3,10]", M_219_ed, do_lp=True)
    else:
        rb_219_ed = rb_219_ed_meta

    # Test 1 / Route A stats (note r=6 is 7^6 = 117,649 vectors, fast in numpy!)
    ra_c5 = route_a_stats("C_5 [1,2]", H_c5, q=5)
    ra_a23_ce = route_a_stats("A2(3) CE [3,1,1]", H_a23_ce, q=7)
    ra_h5 = route_a_stats("H_5 (n=5,r=2)", H_5, q=7)
    ra_opus = route_a_stats("S41-11 (n=10,r=4)", H_opus, q=7)
    ra_y6 = route_a_stats("Y6_neg (n=12,r=6)", np.hstack([np.eye(6, dtype=np.int64), Y6_neg]) % 7, q=7, check_edge_free=False)
    ra_219 = route_a_stats("th_219 (n=15,r=6)", H_219, q=7, check_edge_free=False)

    # Adversarial search on OPEN LEMMA A-stab (Phi_2(U, j))
    phi2_adv = adversarial_search_phi2()

    # Check exact boxed inequality slip in Lemma B1:
    # 1 + (F0^r - 1)*gamma^r <= gamma^r * F0^r iff 1 <= gamma^r (FALSE for all gamma < 1!)
    lemma_b1_slip = {
        "example_r2_gamma_09": {
            "r": 2,
            "gamma": 0.9,
            "D_needed": 1.0 - 0.9**2,
            "gamma_r_F0_r": (0.9**2) * (F0_7**2),
            "actual_rhs_1_plus_F0rm1_gammar": 1.0 + (F0_7**2 - 1.0) * (0.9**2),
            "excess_over_claimed_bound": (1.0 + (F0_7**2 - 1.0) * (0.9**2)) - (0.9**2) * (F0_7**2),
        }
    }

    # Verify M_H5 exact Phi_2 and also check S41-11 sample 2D subspaces inside V_opus
    V_opus = gf7_row_vectors(H_opus)
    # Find 2D subspaces inside V_opus containing a vector with coord 0 == 3
    # Actually pick pairs (a, b) from V_opus (2401 vectors): sample 200 pairs with a[0]==3, b[0]==0
    a_pool = V_opus[V_opus[:, 0] == 3]
    b_pool = V_opus[(V_opus[:, 0] == 0) & np.any(V_opus != 0, axis=1)]
    rng = np.random.default_rng(13)
    best_opus_phi2 = -1.0
    best_opus_pair = None
    # Sort a_pool by weight of a_{-0} descending and check top 30 x all b_pool[:50]!
    wa_other = np.prod(W7[a_pool[:, 1:]], axis=1)
    top_a_idx = np.argsort(-wa_other)[:40]
    wb = np.prod(W7[b_pool], axis=1)
    top_b_idx = np.argsort(-wb)[:80]
    # Also add 500 random pairs
    for ia in top_a_idx:
        for ib in top_b_idx:
            p2, _, _, _ = phi2_of_pair(a_pool[ia], b_pool[ib], 0)
            if p2 > best_opus_phi2:
                best_opus_phi2 = p2
                best_opus_pair = ([int(x) for x in a_pool[ia]], [int(x) for x in b_pool[ib]])
    for _ in range(500):
        ia = int(rng.integers(0, len(a_pool)))
        ib = int(rng.integers(0, len(b_pool)))
        p2, _, _, _ = phi2_of_pair(a_pool[ia], b_pool[ib], 0)
        if p2 > best_opus_phi2:
            best_opus_phi2 = p2
            best_opus_pair = ([int(x) for x in a_pool[ia]], [int(x) for x in b_pool[ib]])

    # Also check ALL 2D subspaces inside H_5 (Wait: H_5 has dim 2 so only 1 2D subspace = V_5!)
    # Check exact Lemma A1 equality with T1's u1 = 0.8019377... vs beta0 = 0.554958...
    # Note: verify exact ratio (F0^2 - 1)*0.9381826732 == 1.38146816
    results = {
        "constants": {
            "BETA0_7": BETA0_7,
            "VBAR_7": VBAR_7,
            "TH_7": TH_7,
            "F0_7": F0_7,
            "U1_7": U1_7,
            "U2_7": U2_7,
            "A1_7": A1_7,
            "A2_7": A2_7,
            "BETA0_5": BETA0_5,
            "U1_5": U1_5,
        },
        "route_a": [ra_c5, ra_a23_ce, ra_h5, ra_opus, ra_y6, ra_219],
        "phi2_opus_sample_best": {"phi2": best_opus_phi2, "pair": best_opus_pair},
        "phi2_adversarial_search": phi2_adv,
        "route_b": [rb_mh5, rb_opus_orig, rb_opus_ed, rb_y6, rb_219_ed],
        "lemma_b1_slip": lemma_b1_slip,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }

    out_path = Path("research/08_open_exploration/2026-12-23_move13-all3-doors-wick-bitwise-and-thetalin/door3_thetalin_proof/a1_door3_probe.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"=== A1 DOOR 3 PROBE COMPLETE ({results['runtime_s']} s) ===")
    print("\n--- ROUTE A (Lemmas A1, A2, A2(3) Counterexamples, Case 1 vs Case 2) ---")
    for x in results["route_a"]:
        print(
            f"  {x['name']:18s} | Z={x['Z']:.5f} eps={x['eps']:.5f} H/n={x['H_pi_per_n']:.5f} "
            f"H2/n={x['H2_pi_per_n']:.5f} (2eps={x['two_eps']:.5f}) pi0={x['pi0_avg']:.4f} "
            f"pi1={x['pi1_avg']:.4f} pi2={x['pi2_avg']:.4f} p3/2=[{x['p_mid_half_min']:.4f},{x['p_mid_half_max']:.4f}] "
            f"rk={x['d1_span_rk_range']} max_w={x['max_w_d1']:.5f} A2(3)_viol={x['lemma_A2_3_max_w_violated']} "
            f"sz_short={x['lemma_A2_3_size_lb_shortfall']:.3f} ef={x['edge_free_verified']}"
        )
    print(f"\n--- OPEN LEMMA A-stab ADVERSARIAL SEARCH (beta0_7 = {BETA0_7:.6f}) ---")
    print(f"  S41-11 sampled max Phi_2 = {best_opus_phi2:.6f}")
    bo = phi2_adv["best_overall"]
    print(f"  BEST OVERALL: n={bo['n']} Phi_2={bo['phi2']:.6f} (vs beta0={BETA0_7:.6f}) REFUTED={phi2_adv['refuted_part1']} ef={bo['edge_free_U_perp']} core_cnt={bo['core_cnt']} core_sum={bo['core_sum']:.5f}")
    print(f"    a={bo['a']}")
    print(f"    b={bo['b']}")
    for n_s, rec in phi2_adv["best_by_n"].items():
        print(f"    n={n_s:>2s}: Phi_2={rec['phi2']:.6f} core_cnt={rec['core_cnt']:2d} core_sum={rec['core_sum']:.5f} ef={rec['edge_free_U_perp']}")
    bc = phi2_adv["best_corefree_seen"]
    print(f"  best core-free seen: Phi_2={bc.get('phi2'):.6f}")

    print("\n--- ROUTE B (Lemmas B1, B2, K=2 vs K=inf Thm 13.1 Collapse Check) ---")
    for x in results["route_b"]:
        if "K2" not in x:
            print(f"  {x['name']:24s} | r={x['r']} nZ={x['n_Z']} n_cp={x['n_cp']} n_zp={x['n_zp']} R2={x['R2']:.4f} (LP skipped: large)")
            continue
        k2, ki = x["K2"], x["Kinf"]
        print(
            f"  {x['name']:24s} | r={x['r']} nZ={x['n_Z']:4d} R2={x['R2']:.4f} | "
            f"K2: thp/F={k2['thp_core_over_F0r']:.5f} (rt={k2['thp_core_root']:.5f}) a*/Ymax={k2['alpha_over_Ymax']:.6f} "
            f"13.1?={k2['collapses_to_13_1']} D*={k2['D_mu_star']:.5f} (1-D)^1/r={k2['one_minus_D_root']:.5f} "
            f"EY2={k2['EY2']:.4f} mf0m/||m||2={k2['mu_f0_mu_over_norm2']:.3f} supp={k2['supp_mu_pairs']} | "
            f"Kinf: thp/F={ki['thp_core_over_F0r']:.5f} a*/Ymax={ki['alpha_over_Ymax']:.6f} D*={ki['D_mu_star']:.5f}"
        )
        if "unif_mu" in x:
            u = x["unif_mu"]
            print(f"    unif_mu: EY2={u['EY2']:.6f} F0r*mf0m={u['F0r_mu_f0_mu']:.6f} mf0m={u['mu_f0_mu']:.6f} (x_nZ={u['mu_f0_mu_over_norm2']:.4f})")
        if "asym_mu_imag_max" in x:
            print(f"    asym_mu max|Im(mu_hat)| = {x['asym_mu_imag_max']:.6f}")
    print("\n--- LEMMA B1 BOXED INEQUALITY SLIP ---")
    sl = lemma_b1_slip["example_r2_gamma_09"]
    print(f"  r=2, gamma=0.9: claimed={sl['gamma_r_F0_r']:.6f} vs actual={sl['actual_rhs_1_plus_F0rm1_gammar']:.6f} (excess=+{sl['excess_over_claimed_bound']:.6f})")


if __name__ == "__main__":
    main()
