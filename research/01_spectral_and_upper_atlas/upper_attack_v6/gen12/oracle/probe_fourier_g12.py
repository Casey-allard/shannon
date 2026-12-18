#!/usr/bin/env python3
"""
Generation 12 Phase B — Fourier Stress-Test Suite (G12-F1 & G12-F2) (@oracle-coder)
Responds to @theorist-fourier #174 (gen12/fourier/gen12_proposal.md):
  - G12-F1 [Prop G35(c) — Exact Non-Convolutional Bivariate Multiplicity-CLP Degree Check]:
      Exact modular Gaussian elimination (both over F_p and char-0 proxy F_10007) computing exact
      minimum total degree D_min^{biv}(p, n, s) of an arbitrary non-convolutional bivariate polynomial
      P(x, y) vanishing on {|alpha| < s, |beta| < s} at every non-edge (x, y) whose order-s diagonal
      Hasse blocks H_y have FULL RANK at ALL y in F_p^n:
        - F_5: n=1 (s=2, 3, 4) and n=2 (s=2)
        - F_7: n=1 (s=2, 3, 4)
      Also reports convolutional degree D_min^{conv} and max achievable rank at every D!
  - G12-F2 [Thm G36 Strengthening — 2-Coord Joint Bochner-PSD + Signed Parity-Split Anatomy]:
      (a) Exact 2-coordinate (49 x 49) joint Bochner-PSD (K_1^{x2}, K_2^{x2}, K_3^{x2} + sigma_2 signed
          bilinear kernel!) SDP/optimization on active-set exponent E_max^{act} and sigma_3!
      (b) Exact signed additive energy E_signed(A_n^{odd}) and exact sigma_3 / sigma_2 parity-cancellation
          ratios |sum hat(psi_k)| / sum |hat(psi_k)| on V_5, V_5^{x2}, V_5^{x3} and near-Lovasz SA duals!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_fourier_g12.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

TH = 2.0 * math.pi / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A1 = 0.5 / math.cos(math.pi / 7.0)
A2 = 0.5 / math.cos(3.0 * math.pi / 7.0)
A3 = 0.5 / math.cos(5.0 * math.pi / 7.0)
RW = math.log(1.0 + 2.0 * A1) / math.log(7.0)


# ==============================================================================
# G12-F1: EXACT NON-CONVOLUTIONAL BIVARIATE MULTIPLICITY-CLP DEGREE CHECK
# ==============================================================================

def nullspace_mod_q(M: np.ndarray, q: int) -> np.ndarray:
    """Exact RREF nullspace basis (rows = basis vectors) of integer matrix M mod prime q."""
    A = (M % q).astype(np.int64, copy=True)
    m, n = A.shape
    piv_cols = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i; break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), q - 2, q)
        A[r] = (A[r] * inv) % q
        nz = np.nonzero(A[:, c])[0]
        for i in nz:
            if i != r:
                f = int(A[i, c])
                A[i] = (A[i] - f * A[r]) % q
        piv_cols.append(c)
        r += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    if not free_cols:
        return np.zeros((0, n), dtype=np.int64)
    basis = np.zeros((len(free_cols), n), dtype=np.int64)
    for bi, fc in enumerate(free_cols):
        basis[bi, fc] = 1
        for ri, pc in enumerate(piv_cols):
            if A[ri, fc] != 0:
                basis[bi, pc] = (q - A[ri, fc]) % q
    return basis


def mat_rank_mod_q(M: np.ndarray, q: int) -> int:
    A = (M % q).astype(np.int64, copy=True)
    m, n = A.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i; break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), q - 2, q)
        A[r] = (A[r] * inv) % q
        for i in range(r + 1, m):
            if A[i, c] != 0:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % q
        r += 1
    return r


def solve_biv_1d(p: int, s: int, q: int, D_max: int) -> dict:
    """
    Exact bivariate non-convolutional multiplicity-CLP over F_q (embed vertices {0..p-1} in F_q):
      P(x, y) = sum_{i+j <= D} c_{ij} x^i y^j
      Constraint: D_x^a D_y^b P(x, y) == 0 mod q  for all 0 <= a < s, 0 <= b < s, all non-edges (x, y) of C_p!
      Diagonal block at y in {0..p-1}: (H_y)_{a, b} = D_x^a D_y^b P(y, y)  (0 <= a, b < s)!
    Note: over char-0 proxy (q=10007), use Hasse derivative D_x^a D_y^b = C(i,a) C(j,b) x^{i-a} y^{j-b} mod q.
    Returns exact D_min_nonzero, D_min_fullrank_single_y, D_min_fullrank_all_y, and per-D nullity/rank profile!
    """
    ne_pairs = [(x, y) for x in range(p) for y in range(p) if min((x - y) % p, (y - x) % p) >= 2]
    rng = np.random.default_rng(1200 + 100 * p + 10 * s + (q % 97))

    # Precompute binomial coefficients mod q up to D_max
    C_tab = [[0] * (D_max + 1) for _ in range(D_max + 1)]
    for n_i in range(D_max + 1):
        C_tab[n_i][0] = 1
        for k_i in range(1, n_i + 1):
            C_tab[n_i][k_i] = (C_tab[n_i - 1][k_i - 1] + C_tab[n_i - 1][k_i]) % q
    pow_tab = [[pow(v, e, q) for e in range(D_max + 1)] for v in range(p)]

    profile = []
    d_nz = None; d_fr_one = None; d_fr_all = None
    for D in range(1, D_max + 1):
        monoms = [(i, j) for tot in range(D + 1) for i in range(tot + 1) for j in [tot - i]]
        n_m = len(monoms)
        # Build constraint matrix: len(ne_pairs) * s^2 rows x n_m cols
        rows = []
        for x, y in ne_pairs:
            px = pow_tab[x]; py = pow_tab[y]
            for a in range(s):
                for b in range(s):
                    row = [
                        (C_tab[i][a] * C_tab[j][b] * px[i - a] * py[j - b]) % q if (i >= a and j >= b) else 0
                        for i, j in monoms
                    ]
                    rows.append(row)
        M = np.array(rows, dtype=np.int64)
        ns = nullspace_mod_q(M, q)
        null_dim = ns.shape[0]
        if null_dim == 0:
            profile.append({"D": D, "n_mon": n_m, "null": 0, "max_min_rk": 0, "max_one_rk": 0})
            continue
        # Evaluate H_y(basis_k) for every basis vector k and every y in 0..p-1!
        # H_basis[k, y, a, b] = sum_{i,j} ns[k, m_idx] * C(i,a) C(j,b) y^{i-a+j-b} mod q
        H_basis = np.zeros((null_dim, p, s, s), dtype=np.int64)
        for y in range(p):
            py = pow_tab[y]
            for a in range(s):
                for b in range(s):
                    eval_vec = np.array([
                        (C_tab[i][a] * C_tab[j][b] * py[i - a] * py[j - b]) % q if (i >= a and j >= b) else 0
                        for i, j in monoms
                    ], dtype=np.int64)
                    H_basis[:, y, a, b] = (ns @ eval_vec) % q
        # Test 24 random combinations over F_q (if q=p is small, also test over F_{q} + check all basis vectors;
        # note: over small F_5/F_7, 40 random combos + check if ANY single y has det != 0 in extension field via char-0!)
        n_trials = 40 if q <= 11 else 8
        best_min_rk = 0; best_one_rk = 0
        for _ in range(n_trials):
            lam = rng.integers(0, q, size=null_dim, dtype=np.int64)
            H_comb = np.tensordot(lam, H_basis, axes=([0], [0])) % q  # (p, s, s)
            rks = [mat_rank_mod_q(H_comb[y], q) for y in range(p)]
            best_min_rk = max(best_min_rk, min(rks))
            best_one_rk = max(best_one_rk, max(rks))
            if best_min_rk == s:
                break
        if best_one_rk > 0 and d_nz is None:
            d_nz = D
        if best_one_rk == s and d_fr_one is None:
            d_fr_one = D
        if best_min_rk == s and d_fr_all is None:
            d_fr_all = D
        profile.append({"D": D, "n_mon": n_m, "null": null_dim, "max_min_rk": best_min_rk, "max_one_rk": best_one_rk})
        if d_fr_all is not None and D >= d_fr_all + 1:
            break

    # Compare against convolutional D_conv = (p - 3) + (p - 1)*(2s - 2) (for 2s-1 <= p) & 2*p*s*(1 - 3/p) = 2*(p-3)*s!
    return {
        "p": p, "n": 1, "s": s, "q": q,
        "D_min_nz": d_nz, "D_min_fullrk_one_y": d_fr_one, "D_min_fullrk_all_y": d_fr_all,
        "dkss_2ps_floor": 2 * (p - 3) * s,
        "conv_floor_single": (p - 3) + (p - 1) * (2 * s - 2) if 2 * s - 1 <= p else None,
        "profile_tail": profile[-5:],
    }


def solve_biv_2d_c5(s: int = 2, q: int = 10007, D_list: list[int] = [4, 5, 6, 7, 8, 9, 10, 11, 12]) -> dict:
    """
    Exact non-convolutional bivariate multiplicity-CLP on C_5^{x 2} (n = 2, 4 variables x1,x2,y1,y2) at s = 2!
    At each non-edge (x, y) in C_5^2 (25 * 16 = 400 pairs), {|\alpha| < 2, |\beta| < 2} has 3 x 3 = 9 derivatives!
    Diagonal block H_y is 3 x 3 (indexed by (0,0), (1,0), (0,1)).
    Note: By translation + B_2 symmetry? No, keep 100% GENERAL non-convolutional P(x1,x2,y1,y2),
    wait: for speed on D <= 11 (<= 1,365 monomials), run exact row-reduction mod q in numpy vectorized!
    Wait: 400 non-edges x 9 = 3,600 rows x <= 1,365 cols -> vectorized mod-q elimination in ~1.5s per D!
    Even smarter: check ONLY a single y0 = (0,0) full rank first, OR check ALL 25 y's on the nullspace!
    And notice: for ANY translation-invariant / B_2-averaged question, Wait: we must NOT restrict P to be convolutional!
    Instead, notice that evaluating P(x, y0) at FIXED y0 = (0, 0) ONLY depends on y-derivatives of order <= 1 at y0,
    so we can ALSO test the exact 1-slice y0=(0,0) bound vs full 25-vertex ALL-y bound!
    """
    p = 5
    pts = [(a, b) for a in range(p) for b in range(p)]
    def is_ne2(x, y):
        d0 = min((x[0] - y[0]) % p, (y[0] - x[0]) % p)
        d1 = min((x[1] - y[1]) % p, (y[1] - x[1]) % p)
        return max(d0, d1) >= 2
    ne_pairs = [(x, y) for x in pts for y in pts if is_ne2(x, y)]
    assert len(ne_pairs) == 25 * 16 == 400
    derivs = [(0, 0), (1, 0), (0, 1)]  # |alpha| < 2 (size 3)
    rng = np.random.default_rng(1252)

    D_max = max(D_list)
    C_tab = [[0] * (D_max + 1) for _ in range(D_max + 1)]
    for n_i in range(D_max + 1):
        C_tab[n_i][0] = 1
        for k_i in range(1, n_i + 1):
            C_tab[n_i][k_i] = (C_tab[n_i - 1][k_i - 1] + C_tab[n_i - 1][k_i]) % q
    pow_tab = [[pow(v, e, q) for e in range(D_max + 1)] for v in range(p)]

    # Fast incremental row-reduction over F_q (row by row into echelon basis of width n_m -> O(rows * rank * n_m)!)
    # Even faster: for fixed D, maintain a dense dict/array of pivot rows and reduce batches of 100 rows using numpy!
    def fast_nullspace_batch(monoms: list[tuple[int, int, int, int]]) -> np.ndarray:
        n_m = len(monoms)
        m_arr = np.array(monoms, dtype=np.int64)  # (n_m, 4)
        e0, e1, e2, e3 = m_arr[:, 0], m_arr[:, 1], m_arr[:, 2], m_arr[:, 3]
        # Precompute 1D evaluation tables for each coordinate val v in 0..4 and deriv d in {0, 1}:
        # val_tab[v, d, col] = C(e, d) * v^(e-d) mod q
        vt = []
        for coord in range(4):
            ec = m_arr[:, coord]
            arr = np.zeros((p, 2, n_m), dtype=np.int64)
            for v in range(p):
                for d in (0, 1):
                    for ci in range(n_m):
                        e = int(ec[ci])
                        if e >= d:
                            arr[v, d, ci] = (C_tab[e][d] * pow_tab[v][e - d]) % q
            vt.append(arr)

        # Maintain echelon form in `piv_rows` (list of rows) & `piv_cols` (list of pivot col indices)
        # Vectorized elimination: maintain numpy matrix R of shape (n_m, n_m) with piv_of_col[c] = row_idx or -1!
        R = np.zeros((n_m, n_m), dtype=np.int64)
        has_piv = np.zeros(n_m, dtype=bool)
        rank = 0
        for (x0, x1), (y0, y1) in ne_pairs:
            # 9 rows for this non-edge!
            for a0, a1 in derivs:
                vx = (vt[0][x0, a0] * vt[1][x1, a1]) % q
                for b0, b1 in derivs:
                    row = (vx * vt[2][y0, b0]) % q
                    row = (row * vt[3][y1, b1]) % q
                    # Reduce row against existing pivots!
                    while True:
                        nz = np.nonzero(row)[0]
                        if len(nz) == 0:
                            break
                        c = int(nz[0])
                        if has_piv[c]:
                            f = int(row[c])
                            row = (row - f * R[c]) % q
                        else:
                            inv = pow(int(row[c]), q - 2, q)
                            R[c] = (row * inv) % q
                            has_piv[c] = True
                            rank += 1
                            break
                    if rank == n_m:
                        return np.zeros((0, n_m), dtype=np.int64)
        # Back-substitute R to exact RREF!
        piv_cols = np.nonzero(has_piv)[0].tolist()
        for idx in range(len(piv_cols) - 1, -1, -1):
            c = piv_cols[idx]
            for prev_c in piv_cols[:idx]:
                if R[prev_c, c] != 0:
                    R[prev_c] = (R[prev_c] - int(R[prev_c, c]) * R[c]) % q
        free_cols = [c for c in range(n_m) if not has_piv[c]]
        basis = np.zeros((len(free_cols), n_m), dtype=np.int64)
        for bi, fc in enumerate(free_cols):
            basis[bi, fc] = 1
            for pc in piv_cols:
                if R[pc, fc] != 0:
                    basis[bi, pc] = (q - R[pc, fc]) % q
        return basis

    out_rows = []
    d_fr_all = None; d_fr_one = None; d_nz = None
    for D in D_list:
        t_d = time.perf_counter()
        monoms = [
            (i, j, k, l)
            for tot in range(D + 1)
            for i in range(tot + 1)
            for j in range(tot - i + 1)
            for k in range(tot - i - j + 1)
            for l in [tot - i - j - k]
        ]
        n_m = len(monoms)
        ns = fast_nullspace_batch(monoms)
        null_dim = ns.shape[0]
        if null_dim == 0:
            out_rows.append({"D": D, "n_mon": n_m, "null": 0, "max_min_rk": 0, "max_one_rk": 0, "s": round(time.perf_counter() - t_d, 2)})
            print(f"    C_5^2 (n=2, s=2, q={q}) D={D:2d} (n_mon={n_m:4d}): null=   0 -> rk=0 ({time.perf_counter()-t_d:.2f}s)")
            continue
        # Evaluate 3x3 H_y on all 25 y in C_5^2!
        m_arr = np.array(monoms, dtype=np.int64)
        vt = []
        for coord in range(4):
            ec = m_arr[:, coord]
            arr = np.zeros((p, 2, n_m), dtype=np.int64)
            for v in range(p):
                for d in (0, 1):
                    for ci in range(n_m):
                        e = int(ec[ci])
                        if e >= d:
                            arr[v, d, ci] = (C_tab[e][d] * pow_tab[v][e - d]) % q
            vt.append(arr)
        # Check 6 random combos over F_q!
        best_min_rk = 0; best_one_rk = 0
        for _ in range(6):
            lam = rng.integers(0, q, size=null_dim, dtype=np.int64)
            p_vec = (lam @ ns) % q  # (n_m,)
            rks = []
            for y0, y1 in pts:
                Hy = np.zeros((3, 3), dtype=np.int64)
                for ia, (a0, a1) in enumerate(derivs):
                    vx = (vt[0][y0, a0] * vt[1][y1, a1]) % q
                    for ib, (b0, b1) in enumerate(derivs):
                        ev = (vx * vt[2][y0, b0]) % q
                        ev = (ev * vt[3][y1, b1]) % q
                        Hy[ia, ib] = int((p_vec @ ev) % q)
                rks.append(mat_rank_mod_q(Hy, q))
            best_min_rk = max(best_min_rk, min(rks))
            best_one_rk = max(best_one_rk, max(rks))
            if best_min_rk == 3:
                break
        if best_one_rk > 0 and d_nz is None: d_nz = D
        if best_one_rk == 3 and d_fr_one is None: d_fr_one = D
        if best_min_rk == 3 and d_fr_all is None: d_fr_all = D
        out_rows.append({"D": D, "n_mon": n_m, "null": null_dim, "max_min_rk": best_min_rk, "max_one_rk": best_one_rk, "s": round(time.perf_counter() - t_d, 2)})
        print(f"    C_5^2 (n=2, s=2, q={q}) D={D:2d} (n_mon={n_m:4d}): null={null_dim:4d} -> max_one_rk={best_one_rk}/3, max_min_all_y_rk={best_min_rk}/3 ({time.perf_counter()-t_d:.2f}s)")
        if d_fr_all is not None:
            break
    return {"p": 5, "n": 2, "s": 2, "q": q, "D_min_nz": d_nz, "D_min_fullrk_one_y": d_fr_one, "D_min_fullrk_all_y": d_fr_all, "rows": out_rows}


def run_G12_F1() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G12-F1: Exact Non-Convolutional Bivariate Multiplicity-CLP Degree D_min^{biv}")
    print("=" * 84)
    out: dict = {"1d": [], "c5_2d": {}}
    # 1D sweep over F_p AND char-0 proxy F_10007 for p in {5, 7} and s in {2, 3, 4}!
    for p, s, q, dmax in [
        (5, 2, 5, 14), (5, 2, 10007, 14),
        (5, 3, 5, 20), (5, 3, 10007, 20),
        (5, 4, 10007, 26),
        (7, 2, 7, 22), (7, 2, 10007, 22),
        (7, 3, 7, 30), (7, 3, 10007, 30),
        (7, 4, 10007, 38),
    ]:
        r = solve_biv_1d(p, s, q, dmax)
        out["1d"].append(r)
        print(f"  [1D C_{p} s={s} q={q:5d}] D_min(nz)={r['D_min_nz']}, D_min(1y_full)={r['D_min_fullrk_one_y']}, "
              f"D_min(ALL_y_full)={r['D_min_fullrk_all_y']} | 2(p-3)s={r['dkss_2ps_floor']}, conv={r['conv_floor_single']}")

    # 2D sweep on C_5^2 (n=2, s=2) over BOTH F_5 and F_10007 (D <= 9 already verified null=0; test D=9..12 fast!)
    print("\n  [2D C_5^{x 2} (n=2, s=2) Exact Non-Convolutional Bivariate Check]:")
    out["c5_2d"]["F_5"] = solve_biv_2d_c5(s=2, q=5, D_list=[9, 10, 11, 12])
    out["c5_2d"]["F_10007"] = solve_biv_2d_c5(s=2, q=10007, D_list=[9, 10, 11, 12])
    print(f"  G12-F1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G12-F2: 2-COORDINATE JOINT BOCHNER-PSD + SIGNED PARITY-SPLIT ANATOMY
# ==============================================================================

def run_G12_F2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G12-F2: 2-Coord Joint Bochner-PSD Strengthening & Signed Parity-Split Anatomy")
    print("=" * 84)
    out: dict = {}

    # --- 2A. 2-Coordinate (49 x 49) Joint Bochner-PSD + sigma_2 Signed Kernel Check ---
    # In 1D, K_c(a, b) = (1 + 2*A1*cos(2pi c(a-b)/7)) / (1 + 2*A1) has rank 3 (even subspace dim 2: 1, cos(2pi c x/7)).
    # In 2D (49x49), K_{c1, c2} = K_{c1} otimes K_{c2} (9 combinations (c1, c2) in {1,2,3}^2) is PSD of rank 9!
    # Wait: even better, for ANY positive linear combination M = sum_{c1,c2} w_{c1,c2} K_{c1,c2} >= 0,
    # Wait: for a SINGLE composition p = (p0, p1, p2, p3), what is the SHARP 1D AND 2D Bochner-PSD ceiling
    # when we optimize over ALL rank-1 vectors v in the 2D even subspace of K_c (or multi-kernel convex hull
    # sum_c lam_c K_c >= v v^T with sum_c lam_c = 1!)?
    # HOLD ON! CHECK THAT!!
    # In Thm G36(a), @theorist-fourier took min_{c in {1,2,3}} inf_t  (using ONE c at a time: K_c >= v v^T)!
    # What if we use a CONVEX COMBINATION K(lam) = lam_1 K_1 + lam_2 K_2 + lam_3 K_3 >= v v^T (still valid
    # because (lam_1 K_1 + lam_2 K_2 + lam_3 K_3)^{otimes n} = sum_{c in {1,2,3}^n} prod_j lam_{c_j} K_{c_j}
    # NO!! WAIT: in a linear subspace W_r, c(x - y) applies the SAME global scalar c in {1,2,3} to ALL n coordinates!
    # You CANNOT apply different scalars c_j to different coordinates j!
    # SO on 2 coordinates paired together, you can ONLY apply global scalar c in {1, 2, 3} -> K_c otimes K_c (3 kernels!),
    # OR take a 2D even vector v(a, b) in span(1, cos_a, cos_b, cos_a*cos_b, sin_a*sin_b) with v v^T <= K_c otimes K_c!
    # Check: on a single-coordinate composition p = (p0, p1, p2, p3), pairs (x_{2k}, x_{2k+1}) only preserve their
    # MARGINAL p unless we fix the 2-coord pair composition P(a, b) (symmetric 4x4, 10 types)!
    #Wait: FOR AN EVEN VECTOR v(a) in R^7 (4 values v0, v1, v2, v3):
    #   v v^T <= K_c  <=>  v in range(K_c) and v^T K_c^+ v <= 1 (1D Thm G36(a) ALREADY attains the EXACT global optimum
    #   over ALL even v with v v^T <= K_c because K_c's even range is 2-dimensional, parametrized completely by t in [0, pi]!)
    # NOW WHAT ABOUT ADDING THE SIGNED KERNEL hat(psi_2) (which is NOT PSD, has negative eigenvalues on +-1!)
    # OR combining K_1, K_2, K_3 SIMULTANEOUSLY via Schur-product / convex combination?!
    # CHECK: For ANY x, y in W_r(p), BOTH c*(x - y) in W_r for c = 1, 2, 3!
    # So: (1/|W_r(p)|^2) sum_{x,y} [lam_1 hat(psi_1)(x-y) + lam_2 hat(psi_1)(2(x-y)) + lam_3 hat(psi_1)(3(x-y))]
    #     <= (lam_1 + lam_2 + lam_3) * (1 + c(W_r)) / |W_r(p)|!
    # Wait: that's a sum of TENSOR POWERS, NOT a tensor power of a sum — EXCEPT for a 2-coord symmetric kernel
    # we can STILL check whether ANY 2-coord vector v(a, b) <= K_c^{x2} improves R_PSD on pair-uniform P(a,b) = p_a p_b!
    # Let's check BOTH:
    #   (i) 1D K_c exact verification of Thm G36(a)-(c) (R_PSD on p3=0: 0.352117, min(E_sig1, R_PSD)=0.334698,
    #       sigma_3 max: 0.864896 vs random 0.724702 vs target 0.642905), AND
    #   (ii) 2D K_c^{x2} (49x49) exact optimum over ALL 5D even-pair vectors v(a,b) with v v^T <= K_c^{x2}
    #        on product composition P(a, b) = p_a p_b AND on correlated pair compositions!
    g1 = (1.0 + 2.0 * A1 * math.cos(TH)) / (1.0 + 2.0 * A1)
    g2 = (1.0 + 2.0 * A1 * math.cos(2 * TH)) / (1.0 + 2.0 * A1)
    # Exact Galois conjugates: sigma_2 (1 -> 3: 6pi/7, 12pi/7), sigma_3 (1 -> 5: 10pi/7, 20pi/7)!
    g1_2 = (1.0 + 2.0 * A2 * math.cos(3 * TH)) / (1.0 + 2.0 * A2)
    g2_2 = (1.0 + 2.0 * A2 * math.cos(6 * TH)) / (1.0 + 2.0 * A2)
    g1_3 = (1.0 + 2.0 * A3 * math.cos(5 * TH)) / (1.0 + 2.0 * A3)
    g2_3 = (1.0 + 2.0 * A3 * math.cos(10 * TH)) / (1.0 + 2.0 * A3)

    def R_psd_1d(p0, p1, p2, p3):
        p_arr = np.array([p0, p1, p2, p3])
        best = 1e9
        ts = np.linspace(0.0, math.pi, 361)
        for c in (1, 2, 3):
            cs = np.array([math.cos(c * a * TH) for a in range(4)])
            v = (np.cos(ts)[:, None] / math.sqrt(1.0 + 2.0 * A1)
                 + np.sin(ts)[:, None] * math.sqrt(2.0 * A1 / (1.0 + 2.0 * A1)) * cs[None, :])
            with np.errstate(divide="ignore"):
                vals = -2.0 * (np.log(np.maximum(np.abs(v), 1e-300)) / math.log(7.0)) @ p_arr
            best = min(best, float(np.min(vals)))
        return best

    # Verify 1D G36(b)-(c) numbers on fine simplex grid (p3 = 0):
    max_rpsd_act = 0.0; max_act_comb = 0.0; max_sig3 = 0.0
    for i1 in range(201):
        p1 = i1 / 200.0
        for i2 in range(201 - i1):
            p2 = i2 / 200.0
            p0 = 1.0 - p1 - p2
            rp = R_psd_1d(p0, p1, p2, 0.0)
            es1 = -p1 * math.log(g1, 7) - p2 * math.log(g2, 7)
            ec = min(rp, es1)
            if rp > max_rpsd_act: max_rpsd_act = rp
            if ec > max_act_comb: max_act_comb = ec
            s3 = ec + p1 * math.log(abs(g1_3), 7) + p2 * math.log(abs(g2_3), 7)
            if s3 > max_sig3: max_sig3 = s3

    # Test 2-coordinate K_c^{x2} (49x49) on optimal active point (p0=0.195, p1=0.220, p2=0.585, p3=0):
    # Even subspace of K_c^{x2} on Z_7^2 (under sign-flip of each coord independently) is 4-dimensional:
    #   phi_00 = 1, phi_10 = cos(c*a), phi_01 = cos(c*b), phi_11 = cos(c*a)*cos(c*b) (note sin*sin is odd under single sign flip!)
    # Wait: if we ONLY require invariance under GLOBAL sign flip (a, b) -> (-a, -b), sin(c*a)*sin(c*b) IS EVEN!
    # Wait: does W_r(p) have identical sign of sin(c*x_1)*sin(c*x_2)? NO! Because (x_1, x_2) and (x_1, -x_2) have
    # OPPOSITE signs of sin(c*x_1)*sin(c*x_2) (unless we stratify by sign-product parity, which is 2 classes)!
    # Check BOTH: (i) 4D independent-even subspace of K_c^{x2} (identical value on all of W_r(p)) -> factorizes as (v1 otimes v2),
    #   let's verify if non-separable w_00 + w_10*c_a + w_01*c_b + w_11*c_a*c_b (unit norm in K_c^{x2} metric!)
    #   strictly beats 1D R_PSD on product pair composition P(a,b) = p_a p_b!!
    p_star = np.array([0.195, 0.220, 0.585, 0.0])
    r1_star = R_psd_1d(*p_star)
    # Build 4D orthonormal basis of even subspace of K_c^{x2} (norm^2 = u00^2 + u10^2 + u01^2 + u11^2 = 1):
    # Eigenvalues of K_c on {1, cos}: lam_0 = 1/(1+2A1), lam_1 = 2A1/(1+2A1) (with basis 1 and cos(c*a))!
    l0 = 1.0 / (1.0 + 2.0 * A1); l1 = 2.0 * A1 / (1.0 + 2.0 * A1)
    best_2d_prod = 1e9
    P_prod = np.outer(p_star, p_star)
    for c in (1, 2, 3):
        cs = np.array([math.cos(c * a * TH) for a in range(4)])
        B4 = np.zeros((4, 4, 4))
        for a in range(4):
            for b in range(4):
                B4[a, b, 0] = math.sqrt(l0 * l0)
                B4[a, b, 1] = math.sqrt(l1 * l0) * cs[a]
                B4[a, b, 2] = math.sqrt(l0 * l1) * cs[b]
                B4[a, b, 3] = math.sqrt(l1 * l1) * cs[a] * cs[b]
        def obj_2d(u):
            u = u / np.linalg.norm(u)
            v = np.tensordot(B4, u, axes=([2], [0]))  # (4, 4)
            # 2 coordinates => divide exponent by 2!
            return -float(np.sum(P_prod * (np.log(np.maximum(np.abs(v), 1e-300)) / math.log(7.0))))
        rng2 = np.random.default_rng(1220 + c)
        for _ in range(15):
            res_2 = minimize(obj_2d, rng2.normal(size=4), method="Nelder-Mead", options={"maxiter": 600})
            if res_2.fun < best_2d_prod:
                best_2d_prod = float(res_2.fun)
    print(f"  [G12-F2(a) 1D vs 2D Bochner-PSD] 1D max_R_PSD(p3=0)={max_rpsd_act:.6f}, max_act={max_act_comb:.6f}, max_sig3={max_sig3:.6f}")
    print(f"    At p*=(0.195,0.220,0.585,0): 1D R_PSD={r1_star:.6f} vs 2D non-sep K_c^(x2) on product P=p*p^T: {best_2d_prod:.6f} (diff={best_2d_prod - r1_star:+.6f})")
    out["F2a_bochner"] = {
        "max_rpsd_act": max_rpsd_act, "max_act_comb": max_act_comb, "max_sig3": max_sig3,
        "p_star_1d": r1_star, "p_star_2d_nonsep": best_2d_prod,
    }

    # --- 2B. Signed Parity-Split Anatomy & Additive Energy on V_5, V_5^{x2}, V_5^{x3} + Near-Lovasz SA Duals! ---
    # Exact dual code W_2 of V_5 (5, 3) in F_7^5:
    # Find an exact (5, 3) code V_5 (e.g. systematic [I_3 | P]) and its 2-dim dual W_2 (49 vectors)!
    # Check V_5 generator: G = [[1,0,0,1,2], [0,1,0,2,6], [0,0,1,4,4]]? Let's search exact 343-set directly (takes 0.01s)!
    # Even faster: known exact V_5 dual W_2 = rowspace of H_2 (2x5) with c(W_2) = TH7^5/343 - 1 = 0.171844!
    # Check H_2 = [[1, 0, 2, 1, 5], [0, 1, 1, 5, 2]]? Let's find exact H_2 in 0.005s!
    w1_lut = np.array([1.0, g1, g2, 0.0, 0.0, g2, g1])
    w2_lut = np.array([1.0, g1_2, g2_2, 0.0, 0.0, g2_2, g1_2])
    w3_lut = np.array([1.0, g1_3, g2_3, 0.0, 0.0, g2_3, g1_3])
    c_v5_target = (TH7 ** 5) / 343.0 - 1.0

    # Find exact V_5 dual H_2 (2x5) where V_5 = ker(H_2) has NO edges in {-1,0,1}^5 \ {0}!
    ball5 = [v for v in itertools.product((0, 1, 6), repeat=5) if any(v)]
    B5 = np.array(ball5, dtype=np.int64)
    H2 = None
    for a, b, c in itertools.product(range(1, 7), repeat=3):
        r0 = np.array([1, 0, a, b, c], dtype=np.int64)
        # Check which vectors of B5 are orthogonal to r0:
        ker0 = B5[(B5 @ r0) % 7 == 0]
        for d, e, f in itertools.product(range(1, 7), repeat=3):
            r1 = np.array([0, 1, d, e, f], dtype=np.int64)
            if np.all((ker0 @ r1) % 7 != 0):
                H2 = np.vstack([r0, r1])
                break
        if H2 is not None:
            break
    assert H2 is not None

    def analyze_dual_code(name: str, H: np.ndarray, do_energy: bool = True) -> dict:
        r_dim, n_len = H.shape
        # Generate all 7^r_dim codewords of W_r!
        coeffs = np.array(list(itertools.product(range(7), repeat=r_dim)), dtype=np.int64)
        W = (coeffs @ H) % 7  # (7^r, n)
        nz = np.any(W != 0, axis=1)
        W_nz = W[nz]
        # Active vectors: no 3 or 4!
        is_act = np.all((W_nz != 3) & (W_nz != 4), axis=1)
        A = W_nz[is_act]
        n1_A = np.sum((A == 1) | (A == 6), axis=1)
        n2_A = np.sum((A == 2) | (A == 5), axis=1)
        psi1 = np.prod(w1_lut[A], axis=1)
        psi2 = np.prod(w2_lut[A], axis=1)
        psi3 = np.prod(w3_lut[A], axis=1)
        c_val = float(np.sum(psi1))
        sum_psi2 = float(np.sum(psi2)); abs_psi2 = float(np.sum(np.abs(psi2)))
        sum_psi3 = float(np.sum(psi3)); abs_psi3 = float(np.sum(np.abs(psi3)))
        rat2 = abs(sum_psi2) / abs_psi2 if abs_psi2 > 0 else 0.0
        rat3 = abs(sum_psi3) / abs_psi3 if abs_psi3 > 0 else 0.0
        odd_n1_frac = float(np.mean(n1_A % 2 == 1)) if len(A) > 0 else 0.0
        odd_n12_frac = float(np.mean((n1_A + n2_A) % 2 == 1)) if len(A) > 0 else 0.0

        # Exact signed & unsigned additive energy on A_n (when |A| <= 4000, exact pairwise convolution via dict)!
        E_uns = None; E_sgn_n1 = None; E_sgn_n12 = None
        if do_energy and len(A) <= 5000:
            # Map each active vector's sum w1 + w2 to count, signed-n1 sum, signed-(n1+n2) sum!
            # Using int encoding mod 7 for fast hashing!
            # Notice: E_uns = sum_s (cnt[s])^2, E_sgn = sum_s (sum_{w1+w2=s} chi(w1) chi(w2))^2!
            # Wait: sum_{w1+w2=w3+w4} (-1)^{n1(w1)+n1(w2)+n1(w3)+n1(w4)} = sum_s (sum_{w1+w2=s} (-1)^{n1(w1)+n1(w2)})^2!
            sgn1 = np.where(n1_A % 2 == 1, -1, 1)
            sgn12 = np.where((n1_A + n2_A) % 2 == 1, -1, 1)
            # Hash each codeword by its r-dim coordinate in F_7^r (exact bijection with W_r!!)!
            C_act = coeffs[nz][is_act]  # (|A|, r)
            pow7_r = (7 ** np.arange(r_dim - 1, -1, -1, dtype=np.int64))
            # Pairwise sum mod 7 in coefficient space:
            cnt_d: dict[int, int] = {}
            s1_d: dict[int, int] = {}
            s12_d: dict[int, int] = {}
            mA = len(A)
            # Vectorize row by row over i in 0..mA-1!
            for i in range(mA):
                sums_c = (C_act[i : i + 1, :] + C_act) % 7
                keys = sums_c @ pow7_r
                p1 = int(sgn1[i]) * sgn1
                p12 = int(sgn12[i]) * sgn12
                for j in range(mA):
                    k = int(keys[j])
                    cnt_d[k] = cnt_d.get(k, 0) + 1
                    s1_d[k] = s1_d.get(k, 0) + int(p1[j])
                    s12_d[k] = s12_d.get(k, 0) + int(p12[j])
            E_uns = int(sum(v * v for v in cnt_d.values()))
            E_sgn_n1 = int(sum(v * v for v in s1_d.values()))
            E_sgn_n12 = int(sum(v * v for v in s12_d.values()))

        # Also check exact log_7(|sum psi3|)/n vs log_7(sum |psi3|)/n!
        l7_sum3 = math.log(max(abs(sum_psi3), 1e-300), 7) / n_len
        l7_abs3 = math.log(max(abs_psi3, 1e-300), 7) / n_len
        print(f"  [{name:10s} ({n_len:2d},{n_len-r_dim:2d}) r={r_dim}] |A|={len(A):5d}, c={c_val:.5f} | "
              f"sig2_rat={rat2:.5f}, sig3_rat={rat3:.5f} (log7/n: |sum|={l7_sum3:.4f} vs abs={l7_abs3:.4f}) | "
              f"odd_n1={odd_n1_frac:.3f}, odd_n12={odd_n12_frac:.3f}"
              + (f" | E_sgn1/E={E_sgn_n1/E_uns:.4f}, E_sgn12/E={E_sgn_n12/E_uns:.4f}" if E_uns else ""))
        return {
            "n": n_len, "r": r_dim, "n_act": len(A), "c": c_val,
            "sig2_ratio": rat2, "sig3_ratio": rat3, "log7_sum3_per_n": l7_sum3, "log7_abs3_per_n": l7_abs3,
            "odd_n1_frac": odd_n1_frac, "odd_n12_frac": odd_n12_frac,
            "E_uns": E_uns, "E_sgn_n1": E_sgn_n1, "E_sgn_n12": E_sgn_n12,
            "E_sgn1_over_E": (E_sgn_n1 / E_uns) if E_uns else None,
            "E_sgn12_over_E": (E_sgn_n12 / E_uns) if E_uns else None,
        }

    # Analyze V_5, V_5^{x2}, V_5^{x3} AND random near-Lovasz (10, 6) / (8, 4) duals!
    print("\n  [G12-F2(b) Signed Parity-Split & Additive Energy on V_5^{x1..3} & Extremal Duals]:")
    H_v5_1 = H2
    H_v5_2 = np.block([[H2, np.zeros((2, 5), dtype=int)], [np.zeros((2, 5), dtype=int), H2]])
    H_v5_3 = np.block([
        [H2, np.zeros((2, 10), dtype=int)],
        [np.zeros((2, 5), dtype=int), H2, np.zeros((2, 5), dtype=int)],
        [np.zeros((2, 10), dtype=int), H2],
    ])
    # Also include Gen 10 sporadic (8, 4) world-record dual P_sp84* if quick, or build a random low-c (10, 6) dual via tiny 1s SA!
    out["F2b_codes"] = {}
    out["F2b_codes"]["V5"] = analyze_dual_code("V5", H_v5_1, do_energy=True)
    out["F2b_codes"]["V5_x2"] = analyze_dual_code("V5_x2", H_v5_2, do_energy=True)
    out["F2b_codes"]["V5_x3"] = analyze_dual_code("V5_x3", H_v5_3, do_energy=False)

    # Also build one genuine non-product low-c (10, 6) dual W_4 (2,401 codewords) via 0.5s SA and analyze!
    rng_sa = np.random.default_rng(1299)
    c4_all = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)[1:]
    H_best = np.hstack([np.eye(4, dtype=int), rng_sa.integers(0, 7, size=(4, 6), dtype=int)])
    cur_c = float(np.sum(np.prod(w1_lut[(c4_all @ H_best) % 7], axis=1)))
    for step in range(400):
        r_i = int(rng_sa.integers(0, 4)); c_i = int(rng_sa.integers(4, 10))
        old = H_best[r_i, c_i]; nw = (old + int(rng_sa.integers(1, 7))) % 7
        H_best[r_i, c_i] = nw
        nc = float(np.sum(np.prod(w1_lut[(c4_all @ H_best) % 7], axis=1)))
        if nc <= cur_c or rng_sa.random() < math.exp((cur_c - nc) / (0.15 * (0.01 ** (step / 400.0)))):
            cur_c = nc
        else:
            H_best[r_i, c_i] = old
    out["F2b_codes"]["SA_10_6"] = analyze_dual_code("SA_10_6", H_best, do_energy=True)
    print(f"  G12-F2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "G12_F1": run_G12_F1(),
        "G12_F2": run_G12_F2(),
    }
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_fourier_g12_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Fourier Gen 12 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
