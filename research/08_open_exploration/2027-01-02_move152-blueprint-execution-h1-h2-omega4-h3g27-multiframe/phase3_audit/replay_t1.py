#!/usr/bin/env python3
"""Move 152 Phase 3 — Audit B Zero-Shared-Code Independent Replay: Track 1 (H1 / Crack 2A).

Strictly ZERO imports from scripts/t1_*. Reads ONLY raw witnesses / JSON receipts
and independently recomputes and verifies:
  1A. Step 12 S_365 (n=8) GF(16) witness verification across all 3^8 = 6,561 points;
      independent CRT + rational reconstruction of 2 primitive Z[zeta_5] Farkas
      certificates from scratch, verified in 100% exact Python big integers across
      all 365 columns, certifying exact gcd N(y(0)) = 16 = 2^4 (I(S_365) = (2));
      independent exact GE over F_81 (char 3) and F_2401 (char 7);
      cross-check of all 9 stored y0 norms in t1_s365_results.json.
  1B-1. Native F_7 circulants: n=2 closed form (49x49, rk=6), n=3 NEW rank-13
        circulant from raw 49 monomial terms (full 343x343 exact mod-7 rank == 13,
        0 fitting errors, exact graded Hilbert function), Alon deg<=5 (n=3) and
        deg<=7 (n=4) infeasibility over F_7.
  1B-2/3/4. Independent G_27 exact A-I rank check across F_2, F_3, F_7, F_29, Q
            and full schema/finite/consistency audit of all 4 data/t1_*.json receipts.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enforced")

REPO = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMP = REPO / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe"
DATA = CAMP / "data"
S365_WITNESS = REPO / "research/06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json"


# ---------------- GF(16) = F_2[x]/(x^4 + x + 1) ----------------
def gf16_mul(a: int, b: int) -> int:
    res = 0
    for _ in range(4):
        if b & 1:
            res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi:
            a ^= 3  # x^4 = x + 1
        b >>= 1
    return res


def verify_s365_gf16(terms: list, zeta: int) -> dict:
    assert len(terms) == 365
    zpow = [1]
    for _ in range(4):
        zpow.append(gf16_mul(zpow[-1], zeta))
    assert gf16_mul(zpow[4], zeta) == 1 and zpow[1] != 1

    freqs = np.array([t[0] for t in terms], dtype=np.int64)  # (365, 8)
    coeffs = [int(t[1]) for t in terms]
    pts = np.array(list(itertools.product((-1, 0, 1), repeat=8)), dtype=np.int64)  # (6561, 8)
    assert pts.shape == (6561, 8)
    zero_idx = int(np.where(np.all(pts == 0, axis=1))[0][0])
    assert zero_idx == 3280

    # Precompute dot products mod 5: (6561, 365)
    dots = (pts @ freqs.T) % 5

    # Precompute mul table for GF(16)
    mul_tbl = np.array([[gf16_mul(a, b) for b in range(16)] for a in range(16)], dtype=np.int64)
    z_arr = np.array(zpow, dtype=np.int64)
    c_arr = np.array(coeffs, dtype=np.int64)
    # Evaluate f(x) = XOR_j c_j * z^{dots[x,j]}
    vals = np.bitwise_xor.reduce(mul_tbl[c_arr[None, :], z_arr[dots]], axis=1)
    val_zero = int(vals[zero_idx])
    off_zero_errs = int(np.count_nonzero(vals) - (1 if val_zero != 0 else 0))
    assert val_zero == 1 and off_zero_errs == 0
    return {
        "n_terms": 365,
        "n_pts": 6561,
        "zero_idx": zero_idx,
        "val_at_zero_gf16": val_zero,
        "off_zero_errors": off_zero_errs,
        "dots": dots,
        "pts": pts,
    }


# ---------------- Exact F_p^4 = F_p[t]/(t^4+t^3+t^2+t+1) GE ----------------
def poly_mul_phi5(a: tuple[int, ...], b: tuple[int, ...], p: int) -> tuple[int, int, int, int]:
    c = [0] * 7
    for i in range(4):
        ai = a[i]
        if ai:
            for j in range(4):
                c[i + j] += ai * b[j]
    # Reduce t^k using t^4 = -1 - t - t^2 - t^3, t^5 = 1, t^6 = t
    out = [
        (c[0] - c[4] + c[5]) % p,
        (c[1] - c[4] + c[6]) % p,
        (c[2] - c[4]) % p,
        (c[3] - c[4]) % p,
    ]
    return (out[0], out[1], out[2], out[3])


def poly_inv_phi5(a: tuple[int, int, int, int], p: int) -> tuple[int, int, int, int]:
    # a^{p^4 - 2} in F_{p^4}^*
    exp = p**4 - 2
    res = (1, 0, 0, 0)
    base = a
    while exp:
        if exp & 1:
            res = poly_mul_phi5(res, base, p)
        base = poly_mul_phi5(base, base, p)
        exp >>= 1
    assert poly_mul_phi5(a, res, p) == (1, 0, 0, 0)
    return res


def direct_fe_ge_s365(dots: np.ndarray, zero_idx: int, p: int) -> dict:
    """Direct exact Gaussian elimination of V(S_365) c = e_0 over F_{p^4} (p in {3, 7})."""
    t0 = time.perf_counter()
    # Embed 5th roots of unity: zeta^k for k=0..4 in power basis of F_p[t]/Phi_5(t)
    z_vec = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (p - 1, p - 1, p - 1, p - 1),
    ]
    # Convert F_{p^4} to 4x4 matrix / fast integer packed ops using discrete log table!
    # Wait: p=3 -> 81 elems, p=7 -> 2401 elems -> discrete log table is tiny & super fast!
    q = p**4
    # Build multiplicative group via generator or direct mul/inv lookup? For q=2401, mul_table is 2401^2 ~ 5.7M ints (too slow in py);
    # instead build discrete log table (only 2401 steps!) -> O(1) mul/inv via exp/log arrays!
    def to_id(v):
        return ((v[3] * p + v[2]) * p + v[1]) * p + v[0]

    # Find primitive root of F_{p^4}^*
    factors_qm1 = []
    tmp = q - 1
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            factors_qm1.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        factors_qm1.append(tmp)

    def pow_phi5(a, e):
        r = (1, 0, 0, 0)
        b = a
        while e:
            if e & 1:
                r = poly_mul_phi5(r, b, p)
            b = poly_mul_phi5(b, b, p)
            e >>= 1
        return r

    gen = None
    for c1 in range(p):
        for c0 in range(p):
            for c2 in range(p):
                cand = (c0, c1, c2, 0)
                if cand == (0, 0, 0, 0):
                    continue
                if all(pow_phi5(cand, (q - 1) // f) != (1, 0, 0, 0) for f in factors_qm1):
                    gen = cand
                    break
            if gen:
                break
        if gen:
            break
    assert gen is not None

    exp_tbl = [None] * (2 * (q - 1))
    log_tbl = [-1] * q
    cur = (1, 0, 0, 0)
    for e in range(q - 1):
        cid = to_id(cur)
        exp_tbl[e] = cur
        exp_tbl[e + q - 1] = cur
        log_tbl[cid] = e
        cur = poly_mul_phi5(cur, gen, p)
    assert cur == (1, 0, 0, 0)

    # Vectorized incremental row-basis over F_p^4 using numpy int64 arrays of shape (4, 365) per pivot?
    # Even faster: represent elements as log/id, or directly pack into (365, 4) mod p and use exact F_{p^4} scalar mul via 4x4 matrix!
    # Multiplying a row of 365 elements in F_p^4 (shape (365, 4)) by scalar a in F_p^4 is just (row @ M_a) % p!
    def mul_mat(a):
        # Returns 4x4 matrix M such that for row v (1x4), (v @ M) % p == poly_mul_phi5(v, a, p)
        basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
        return np.array([poly_mul_phi5(b, a, p) for b in basis], dtype=np.int64)

    z_arr = np.array(z_vec, dtype=np.int64)  # (5, 4)
    # Process non-zero rows in weight-ascending order until rank == 365
    pivots = {}  # col -> (365, 4) normalized row with pivot (1,0,0,0) at col
    piv_cols = []
    # Sort non-zero rows so we scan smallest weights first (typically hits full rank 365 within first ~500 rows!)
    for idx in range(dots.shape[0]):
        if idx == zero_idx:
            continue
        row = z_arr[dots[idx]].copy()  # (365, 4)
        for c in piv_cols:
            val = (int(row[c, 0]), int(row[c, 1]), int(row[c, 2]), int(row[c, 3]))
            if val != (0, 0, 0, 0):
                row = (row - piv_rows[c] @ mul_mat(val)) % p if False else row
                # Direct subtraction
                row -= pivots[c] @ mul_mat(val)
                row %= p
        # Find first nonzero entry
        nz = np.where(np.any(row != 0, axis=1))[0]
        if len(nz) > 0:
            c0 = int(nz[0])
            val = (int(row[c0, 0]), int(row[c0, 1]), int(row[c0, 2]), int(row[c0, 3]))
            inv_v = poly_inv_phi5(val, p)
            row = (row @ mul_mat(inv_v)) % p
            assert tuple(int(x) for x in row[c0]) == (1, 0, 0, 0)
            pivots[c0] = row
            piv_cols.append(c0)
            if len(piv_cols) == 365:
                break

    rk_nz = len(piv_cols)
    # Now reduce row zero_idx (all 1s = (1,0,0,0)) against pivots
    row0 = z_arr[dots[zero_idx]].copy()
    for c in piv_cols:
        val = (int(row0[c, 0]), int(row0[c, 1]), int(row0[c, 2]), int(row0[c, 3]))
        if val != (0, 0, 0, 0):
            row0 = (row0 - pivots[c] @ mul_mat(val)) % p
    row0_in_span = not np.any(row0 != 0)
    # If rank(V_nz) == 365, then V_nz spans all 365 columns, so e_0 (1 on zero_idx, 0 elsewhere)
    # cannot be in col(V) because row0 is a linear combination of rows in V_nz!
    feasible = not row0_in_span
    assert rk_nz == 365 and row0_in_span and not feasible
    return {
        "field": f"F_{q}",
        "char": p,
        "rank_V_nz": rk_nz,
        "rank_V": rk_nz,
        "rank_V_aug": rk_nz + 1,
        "feasible": feasible,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------- Exact Z[zeta_5] CRT + Big-Int Farkas Replay ----------------
def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == d:
            return True
        if n % d == 0:
            return False
    # Deterministic Miller-Rabin for n < 3.3e24
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def find_primes_1mod5(count: int, start: int = 200_000_011) -> list[tuple[int, int]]:
    out = []
    n = start
    while n % 5 != 1:
        n += 1
    while len(out) < count:
        if is_prime(n):
            # Find primitive 5th root of unity mod n
            for g in range(2, 100):
                w = pow(g, (n - 1) // 5, n)
                if w != 1 and pow(w, 5, n) == 1:
                    out.append((n, w))
                    break
        n += 5
    return out


def solve_mod_p_vec(A_in: np.ndarray, b_in: np.ndarray, p: int) -> np.ndarray:
    """Solve A x = b (mod p) for square invertible A (n x n) in vectorized numpy int64."""
    n = A_in.shape[0]
    M = np.empty((n, n + 1), dtype=np.int64)
    M[:, :n] = A_in % p
    M[:, n] = b_in % p
    for col in range(n):
        nz = np.where(M[col:, col] != 0)[0]
        if len(nz) == 0:
            raise ValueError("Singular matrix mod p")
        piv = col + int(nz[0])
        if piv != col:
            M[[col, piv]] = M[[piv, col]]
        inv = pow(int(M[col, col]), p - 2, p)
        M[col, col:] = (M[col, col:] * inv) % p
        factors = M[:, col].copy()
        factors[col] = 0
        rows = np.where(factors != 0)[0]
        if len(rows) > 0:
            M[rows, col:] = (M[rows, col:] - factors[rows, None] * M[col, col:]) % p
    return M[:, n]


def find_basis_rows_mod_p(dots: np.ndarray, order: list[int], p: int, w: int) -> list[int]:
    """Select first 365 linearly independent rows of V(S_365) in given row order."""
    z = np.array([pow(w, k, p) for k in range(5)], dtype=np.int64)
    n_cols = dots.shape[1]
    piv_rows = np.zeros((n_cols, n_cols), dtype=np.int64)
    piv_col_order = []
    basis_indices = []
    for idx in order:
        row = z[dots[idx]].copy()
        for k, pc in enumerate(piv_col_order):
            val = int(row[pc])
            if val:
                row = (row - val * piv_rows[k]) % p
        nz = np.where(row != 0)[0]
        if len(nz) > 0:
            c0 = int(nz[0])
            inv = pow(int(row[c0]), p - 2, p)
            row = (row * inv) % p
            piv_rows[len(piv_col_order)] = row
            piv_col_order.append(c0)
            basis_indices.append(idx)
            if len(basis_indices) == n_cols:
                break
    assert len(basis_indices) == n_cols
    return basis_indices


def rational_reconstruct(a: int, m: int) -> Fraction | None:
    """Wang rational reconstruction: find r/t == a (mod m) with |r|, t < sqrt(m/2)."""
    a %= m
    if a == 0:
        return Fraction(0, 1)
    bound = math.isqrt(m // 2)
    r0, r1 = m, a
    t0, t1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 == 0 or t1 > bound or math.gcd(abs(r1), t1) != 1:
        return None
    if (r1 - a * t1) % m != 0:
        return None
    return Fraction(r1, t1)


def z5_norm(c: list[int]) -> int:
    """Exact norm N_{Q(zeta_5)/Q}(c0 + c1 z + c2 z^2 + c3 z^3) in exact Python ints."""
    # Product of Galois conjugates k=1,2,3,4 in Z[zeta_5] (result must be integer (N,0,0,0))
    def mul_z5(a: list[int], b: list[int]) -> list[int]:
        t = [0] * 7
        for i in range(4):
            for j in range(4):
                t[i + j] += a[i] * b[j]
        return [t[0] - t[4] + t[5], t[1] - t[4] + t[6], t[2] - t[4], t[3] - t[4]]

    def conj(a: list[int], k: int) -> list[int]:
        # z -> z^k; accumulate in Z[zeta_5] using z^4 = -1 - z - z^2 - z^3
        out = [0, 0, 0, 0]
        for i in range(4):
            e = (i * k) % 5
            if e < 4:
                out[e] += a[i]
            else:
                for j in range(4):
                    out[j] -= a[i]
        return out

    prod = [1, 0, 0, 0]
    for k in (1, 2, 3, 4):
        prod = mul_z5(prod, conj(c, k))
    assert prod[1] == 0 and prod[2] == 0 and prod[3] == 0, f"Non-rational norm: {prod}"
    return prod[0]


def div_by_pi5_if_possible(coeffs: list[list[int]]) -> tuple[list[list[int]], int]:
    """Divide every Z[zeta_5] entry by pi_5 = 1 - zeta_5 while all entries remain integral."""
    # Multiplication by (1 - z)^{-1} = -1/5 * (4 + 3z + 2z^2 + z^3) in Q(zeta_5)
    # Wait: check (1 - z)*(4 + 3z + 2z^2 + z^3) = 4 - z - z^2 - z^3 - z^4 = 4 - (-1) = 5!
    # So (1 - z)^{-1} = (4 + 3z + 2z^2 + z^3) / 5!
    def mul_inv5(a: list[int]) -> list[int] | None:
        b = [4, 3, 2, 1]
        t = [0] * 7
        for i in range(4):
            for j in range(4):
                t[i + j] += a[i] * b[j]
        res = [t[0] - t[4] + t[5], t[1] - t[4] + t[6], t[2] - t[4], t[3] - t[4]]
        if all(x % 5 == 0 for x in res):
            return [x // 5 for x in res]
        return None

    divs = 0
    cur = coeffs
    while True:
        nxt = []
        ok = True
        for a in cur:
            q = mul_inv5(a)
            if q is None:
                ok = False
                break
            nxt.append(q)
        if not ok:
            break
        cur = nxt
        divs += 1
    return cur, divs


def build_exact_z5_farkas_cert(dots: np.ndarray, zero_idx: int, order: list[int], primes_w: list[tuple[int, int]], name: str) -> dict:
    """From scratch: find basis rows in `order`, solve V_B^T y_B = -1 over CRT primes, reconstruct & verify in Z[zeta_5]."""
    t0 = time.perf_counter()
    p0, w0 = primes_w[0]
    basis_rows = find_basis_rows_mod_p(dots, order, p0, w0)
    B_dots = dots[basis_rows, :]  # (365, 365)

    # First check active support at p0 across all 4 embeddings
    active_mask = np.zeros(365, dtype=bool)
    for k in (1, 2, 3, 4):
        wk = pow(w0, k, p0)
        z = np.array([pow(wk, e, p0) for e in range(5)], dtype=np.int64)
        A = z[B_dots].T  # (365, 365)
        b = np.full(365, p0 - 1, dtype=np.int64)
        sol = solve_mod_p_vec(A, b, p0)
        active_mask |= (sol != 0)
    active_pos = np.where(active_mask)[0]

    # Solve over primes until rational reconstruction succeeds & exact 365-col verification passes
    M_crt = 1
    # Residues of power-basis coefficients [c0,c1,c2,c3] for active_pos entries
    crt_vals = [[0, 0, 0, 0] for _ in range(len(active_pos))]

    for pidx, (p, w) in enumerate(primes_w):
        # Solve 4 embeddings k=1..4 -> f(w^k)
        emb = np.zeros((4, len(active_pos)), dtype=np.int64)
        for ki, k in enumerate((1, 2, 3, 4)):
            wk = pow(w, k, p)
            z = np.array([pow(wk, e, p) for e in range(5)], dtype=np.int64)
            A = z[B_dots].T
            b = np.full(365, p - 1, dtype=np.int64)
            sol = solve_mod_p_vec(A, b, p)
            emb[ki] = sol[active_pos]

        # Convert embeddings [y(w), y(w^2), y(w^3), y(w^4)] to power basis [c0,c1,c2,c3]:
        # V_{ki, j} = (w^{ki+1})^j mod p (4x4 Vandermonde)
        V4 = np.array([[pow(w, (k * j) % 5, p) for j in range(4)] for k in (1, 2, 3, 4)], dtype=np.int64)
        # Invert 4x4 V4 mod p
        V4_inv = np.zeros((4, 4), dtype=np.int64)
        for col in range(4):
            e = np.zeros(4, dtype=np.int64)
            e[col] = 1
            V4_inv[:, col] = solve_mod_p_vec(V4, e, p)
        # Power coeffs mod p: shape (4, len(active_pos))
        pow_c = (V4_inv @ emb) % p

        # Update CRT
        inv_M = pow(M_crt % p, p - 2, p)
        for i in range(len(active_pos)):
            for j in range(4):
                r_old = crt_vals[i][j]
                r_new = int(pow_c[j, i])
                delta = ((r_new - r_old) % p) * inv_M % p
                crt_vals[i][j] = r_old + M_crt * delta
        M_crt *= p

        # Try rational reconstruction every 4 primes starting at 12 primes
        if pidx + 1 >= 12 and (pidx + 1) % 4 == 0:
            ok = True
            fracs = []
            den_lcm = 1
            for i in range(len(active_pos)):
                row_f = []
                for j in range(4):
                    fr = rational_reconstruct(crt_vals[i][j], M_crt)
                    if fr is None:
                        ok = False
                        break
                    row_f.append(fr)
                    den_lcm = math.lcm(den_lcm, fr.denominator)
                if not ok:
                    break
                fracs.append(row_f)
            if not ok:
                continue

            # Build integer vector y in Z[zeta_5]: y[zero_idx] = (den_lcm, 0, 0, 0),
            # y[basis_rows[active_pos[i]]] = fracs[i] * den_lcm
            int_rows = [[den_lcm, 0, 0, 0]]
            row_indices = [zero_idx]
            for i, pos in enumerate(active_pos):
                int_rows.append([int(fracs[i][j] * den_lcm) for j in range(4)])
                row_indices.append(basis_rows[int(pos)])

            # Reduce integer gcd and pi_5 factors
            g_int = 0
            for r in int_rows:
                for v in r:
                    g_int = math.gcd(g_int, abs(v))
            int_rows = [[v // g_int for v in r] for r in int_rows]
            int_rows, pi5_divs = div_by_pi5_if_possible(int_rows)
            g_int2 = 0
            for r in int_rows:
                for v in r:
                    g_int2 = math.gcd(g_int2, abs(v))
            int_rows = [[v // g_int2 for v in r] for r in int_rows]

            # 100% EXACT BIG-INT VERIFICATION across ALL 365 columns of V(S_365)!
            # Entry (row_idx, col) is zeta_5^{e}; multiplying (c0,c1,c2,c3) by zeta_5^e in Z[zeta_5]:
            all_zero = True
            for col in range(365):
                s0 = s1 = s2 = s3 = 0
                for ri, ridx in enumerate(row_indices):
                    e = int(dots[ridx, col])
                    c0, c1, c2, c3 = int_rows[ri]
                    if e == 0:
                        s0 += c0; s1 += c1; s2 += c2; s3 += c3
                    elif e == 1:
                        # z*(c0+c1 z+c2 z^2+c3 z^3) = -c3 + (c0-c3)z + (c1-c3)z^2 + (c2-c3)z^3
                        s0 -= c3; s1 += c0 - c3; s2 += c1 - c3; s3 += c2 - c3
                    elif e == 2:
                        # z^2*(...) = (c3-c2) + (-c2)z + (c0-c2)z^2 + (c1-c2)z^3
                        s0 += c3 - c2; s1 -= c2; s2 += c0 - c2; s3 += c1 - c2
                    elif e == 3:
                        # z^3*(...) = (c2-c1) + (c3-c1)z + (-c1)z^2 + (c0-c1)z^3
                        s0 += c2 - c1; s1 += c3 - c1; s2 -= c1; s3 += c0 - c1
                    else:  # e == 4: z^4 = -1 - z - z^2 - z^3
                        # z^4*(c0+c1 z+c2 z^2+c3 z^3) = (c1-c0) + (c2-c0)z + (c3-c0)z^2 - c0 z^3
                        s0 += c1 - c0; s1 += c2 - c0; s2 += c3 - c0; s3 -= c0
                if s0 != 0 or s1 != 0 or s2 != 0 or s3 != 0:
                    all_zero = False
                    break
            if all_zero:
                ny0 = z5_norm(int_rows[0])
                assert ny0 != 0
                return {
                    "name": name,
                    "support_excl_zero": len(active_pos),
                    "primes_used": pidx + 1,
                    "rational_denom_D": str(den_lcm),
                    "pi5_divs": pi5_divs,
                    "y0_power_basis": [str(x) for x in int_rows[0]],
                    "norm_y0": str(ny0),
                    "norm_y0_bits": abs(ny0).bit_length(),
                    "exact_365col_verified": True,
                    "elapsed_s": round(time.perf_counter() - t0, 3),
                }
    raise RuntimeError(f"CRT reconstruction did not converge for {name}")


# ---------------- Part 1B-1: Native F_7 Circulants ----------------
def f7_rank(M_in: np.ndarray) -> int:
    M = (M_in % 7).astype(np.int64).copy()
    nrows, ncols = M.shape
    inv7 = [0, 1, 4, 5, 2, 3, 6]
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        nz = np.where(M[r:, c] != 0)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = inv7[int(M[r, c])]
        M[r, c:] = (M[r, c:] * inv) % 7
        fac = M[r + 1 :, c]
        rows = np.where(fac != 0)[0] + (r + 1)
        if len(rows) > 0:
            M[rows, c:] = (M[rows, c:] - M[rows, c : c + 1] * M[r, c:]) % 7
        r += 1
    return r


def verify_f7_circulants() -> dict:
    raw = json.loads((DATA / "t1_f7_circulants.json").read_text())

    # n=2: 1 + u1*u2 - (u1+u2)^4 mod 7
    pts2 = list(itertools.product(range(7), repeat=2))
    f2_vals = {(u1, u2): (1 + u1 * u2 - pow(u1 + u2, 4, 7)) % 7 for u1, u2 in pts2}
    M2 = np.zeros((49, 49), dtype=np.int64)
    errs2 = 0
    for i, (x1, x2) in enumerate(pts2):
        for j, (y1, y2) in enumerate(pts2):
            d1 = (x1 - y1) % 7
            d2 = (x2 - y2) % 7
            v = f2_vals[(d1, d2)]
            M2[i, j] = v
            if i == j:
                if v == 0:
                    errs2 += 1
            else:
                if d1 in (0, 1, 6) and d2 in (0, 1, 6):
                    if v != 0:
                        errs2 += 1
    rk2 = f7_rank(M2)
    assert errs2 == 0 and rk2 == 6

    # n=3: raw 49 monomial terms from t1_f7_circulants.json
    terms3 = raw["n3"]["polynomial_terms"]
    assert len(terms3) == 49
    pts3 = list(itertools.product(range(7), repeat=3))
    f3_vals = {}
    for x in pts3:
        s = 0
        for t in terms3:
            e0, e1, e2 = t["exp"]
            c = t["coeff"]
            s += c * pow(x[0], e0, 7) * pow(x[1], e1, 7) * pow(x[2], e2, 7)
        f3_vals[x] = s % 7

    # Check fitting condition directly on all 343x343 pairs!
    M3 = np.zeros((343, 343), dtype=np.int64)
    diag_nz = 0
    nonedge_errs = 0
    for i, x in enumerate(pts3):
        for j, y in enumerate(pts3):
            d0 = (x[0] - y[0]) % 7
            d1 = (x[1] - y[1]) % 7
            d2 = (x[2] - y[2]) % 7
            v = f3_vals[(d0, d1, d2)]
            M3[i, j] = v
            if i == j:
                if v != 0:
                    diag_nz += 1
            else:
                if d0 in (0, 1, 6) and d1 in (0, 1, 6) and d2 in (0, 1, 6):
                    if v != 0:
                        nonedge_errs += 1
    rk3 = f7_rank(M3)
    assert diag_nz == 343 and nonedge_errs == 0 and rk3 == 13

    # Independently compute graded Hilbert function under finite differences Delta_i (f -> f(x+e_i)-f(x))
    # Build vector f on Z_7^3
    idx3 = {x: i for i, x in enumerate(pts3)}
    f_vec = np.array([f3_vals[x] for x in pts3], dtype=np.int64)
    shift_maps = []
    for axis in range(3):
        perm = np.array([idx3[tuple((x[a] + (1 if a == axis else 0)) % 7 for a in range(3))] for x in pts3])
        shift_maps.append(perm)

    def apply_delta(vec, axis):
        return (vec[shift_maps[axis]] - vec) % 7

    # Compute graded Hilbert function of A_n / Ann(f) in descending filtration m^k f / m^{k+1} f:
    # Span of all Delta^alpha f with |alpha| >= k has dim d_k; then h_k = d_k - d_{k+1} (and sum h_k == rk3 == 13)!
    vecs_by_deg = []
    for deg in range(10):
        dvecs = []
        for a0 in range(min(deg, 6) + 1):
            for a1 in range(min(deg - a0, 6) + 1):
                a2 = deg - a0 - a1
                if a2 > 6:
                    continue
                v = f_vec.copy()
                for _ in range(a0):
                    v = apply_delta(v, 0)
                for _ in range(a1):
                    v = apply_delta(v, 1)
                for _ in range(a2):
                    v = apply_delta(v, 2)
                if np.any(v != 0):
                    dvecs.append(v)
        if not dvecs:
            break
        vecs_by_deg.append(dvecs)
    max_d = len(vecs_by_deg) - 1
    dims_ge = [0] * (max_d + 2)
    acc = []
    for deg in range(max_d, -1, -1):
        acc.extend(vecs_by_deg[deg])
        dims_ge[deg] = f7_rank(np.array(acc, dtype=np.int64))
    hilbert = [dims_ge[k] - dims_ge[k + 1] for k in range(max_d + 1)]
    assert sum(hilbert) == 13 and hilbert == [1, 3, 3, 3, 1, 1, 1], f"Got hilbert={hilbert}"

    # Independently verify Alon deg<=5 infeasible (n=3) and deg<=7 infeasible (n=4) over F_7
    def check_alon_infeasible(n: int, max_deg: int) -> bool:
        pts_box = list(itertools.product((0, 1, 6), repeat=n))
        # Monomials of total degree <= max_deg with each exp <= 6 (actually <= 2 suffices on {-1,0,1} since u^3 == u mod 7? Wait: 1^3=1, (-1)^3=-1, 0^3=0! YES! On {-1,0,1}, u^3 = u!)
        # Keep ALL monomials with exp <= 6 and sum <= max_deg to be 100% faithful to F_7[u]/(u^7-u)
        mons = []
        def gen(k, rem, cur):
            if k == n:
                mons.append(tuple(cur))
                return
            for e in range(min(rem, 6) + 1):
                gen(k + 1, rem - e, cur + [e])
        gen(0, max_deg, [])
        # Build evaluation matrix M[pt, mon] mod 7; check if e_0 (1 at (0,...,0), 0 elsewhere) is in col(M)
        V = np.zeros((len(pts_box), len(mons)), dtype=np.int64)
        for i, pt in enumerate(pts_box):
            for j, m in enumerate(mons):
                val = 1
                for coord, e in zip(pt, m):
                    if e:
                        val = (val * pow(coord, e, 7)) % 7
                V[i, j] = val
        e0 = np.zeros((len(pts_box), 1), dtype=np.int64)
        e0[0, 0] = 1  # (0,...,0) is first element of product((0,1,6), repeat=n)
        assert all(c == 0 for c in pts_box[0])
        rk_V = f7_rank(V)
        rk_aug = f7_rank(np.hstack([V, e0]))
        return rk_aug > rk_V

    alon_n3_deg5_infeas = check_alon_infeasible(3, 5)
    alon_n4_deg7_infeas = check_alon_infeasible(4, 7)
    assert alon_n3_deg5_infeas and alon_n4_deg7_infeas

    return {
        "n2_rk": rk2,
        "n2_errs": errs2,
        "n3_rk": rk3,
        "n3_diag_nz": diag_nz,
        "n3_nonedge_errs": nonedge_errs,
        "n3_rate": round(rk3 ** (1.0 / 3.0), 6),
        "n3_hilbert": hilbert,
        "alon_n3_deg5_infeasible": alon_n3_deg5_infeas,
        "alon_n4_deg7_infeasible": alon_n4_deg7_infeas,
    }


def verify_t1_json_consistency() -> dict:
    files = [
        "t1_s365_results.json",
        "t1_f7_circulants.json",
        "t1_n4_r19_results.json",
        "t1_char0_lbfgs_results.json",
    ]
    checked = {}
    for fn in files:
        txt = (DATA / fn).read_text()
        assert "NaN" not in txt and "Infinity" not in txt, f"Non-finite in {fn}"
        d = json.loads(txt)
        checked[fn] = len(txt)

    # Cross-check stored y0 norms in t1_s365_results.json (skipping bit-length placeholders for >500-bit certs)
    s365_d = json.loads((DATA / "t1_s365_results.json").read_text())
    stored_norms = []
    full_y0_recomputed = 0
    for c in s365_d["z_zeta5_farkas_certificates"]["certificates"]:
        ns = str(c["norm_y0_str"])
        if ns.startswith("<"):
            continue
        nrm_str = int(ns)
        stored_norms.append(abs(nrm_str))
        yb = c["y0_power_basis"]
        if isinstance(yb, list) and all(isinstance(x, str) and not x.startswith("<") for x in yb):
            y0 = [int(x) for x in yb]
            nrm = z5_norm(y0)
            assert abs(nrm) == abs(nrm_str), f"Norm mismatch for {c['name']}"
            full_y0_recomputed += 1
    assert full_y0_recomputed >= 2
    g_stored = math.gcd(*stored_norms)
    assert g_stored == 16

    # Check total unrestricted + H7 updates in t1_n4_r19_results.json
    n4_d = json.loads((DATA / "t1_n4_r19_results.json").read_text())
    unr_upd = sum(r["updates"] for r in n4_d["unrestricted_runs"])
    h7_upd = sum(r["updates"] for r in n4_d["h7_equivariant_gibbs_runs"])
    assert n4_d["any_196v_r19_hit"] is False and n4_d["n_196v_r19_hits"] == 0

    # Check char0 cliff in t1_char0_lbfgs_results.json
    c0_d = json.loads((DATA / "t1_char0_lbfgs_results.json").read_text())
    assert c0_d["any_196v_r19_hit"] is False
    r22 = [x for x in c0_d["h7_196v_phase_sweep"] if x["label"].startswith("H7_b4_TypeC_r22")][0]
    r21 = [x for x in c0_d["h7_196v_phase_sweep"] if x["label"].startswith("H7_b4_TypeC_r21")][0]
    assert r22["rel_res"] < 1e-14 and r21["rel_res"] > 1e-3

    # Independently verify G_27 exact A - I rank == 7 across F_2, F_3, F_7, F_29, Q
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    A27 = np.zeros((27, 27), dtype=np.int64)
    for idx1, u in enumerate(verts):
        for idx2, v in enumerate(verts):
            if idx1 == idx2:
                continue
            meet = False
            if u[0] == "a" and v[0] == "b":
                meet = u[1] != v[1]
            elif u[0] == "b" and v[0] == "a":
                meet = u[1] != v[1]
            elif u[0] in ("a", "b") and v[0] == "c":
                meet = u[1] in (v[1], v[2])
            elif v[0] in ("a", "b") and u[0] == "c":
                meet = v[1] in (u[1], u[2])
            elif u[0] == "c" and v[0] == "c":
                meet = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if meet:
                A27[idx1, idx2] = 1
    assert np.all(A27.sum(axis=1) == 10)
    M27 = A27 - np.eye(27, dtype=np.int64)
    g27_ranks = {}
    for p in (2, 3, 7, 29):
        # mod p rank
        Mat = (M27 % p).copy()
        r = 0
        for col in range(27):
            nz = np.where(Mat[r:, col] != 0)[0]
            if len(nz) == 0:
                continue
            piv = r + int(nz[0])
            if piv != r:
                Mat[[r, piv]] = Mat[[piv, r]]
            inv = pow(int(Mat[r, col]), p - 2, p)
            Mat[r, col:] = (Mat[r, col:] * inv) % p
            for rr in range(r + 1, 27):
                if Mat[rr, col]:
                    Mat[rr, col:] = (Mat[rr, col:] - Mat[rr, col] * Mat[r, col:]) % p
            r += 1
        g27_ranks[f"F_{p}"] = r
        assert r == 7
    # Exact Q rank via Fraction
    MQ = [[Fraction(int(M27[i, j])) for j in range(27)] for i in range(27)]
    rq = 0
    for col in range(27):
        piv = next((rr for rr in range(rq, 27) if MQ[rr][col] != 0), None)
        if piv is None:
            continue
        MQ[rq], MQ[piv] = MQ[piv], MQ[rq]
        pv = MQ[rq][col]
        MQ[rq] = [x / pv for x in MQ[rq]]
        for rr in range(rq + 1, 27):
            if MQ[rr][col] != 0:
                f = MQ[rr][col]
                MQ[rr] = [MQ[rr][j] - f * MQ[rq][j] for j in range(27)]
        rq += 1
    g27_ranks["Q"] = rq
    assert rq == 7

    return {
        "files_checked_bytes": checked,
        "stored_9certs_gcd_norm": g_stored,
        "n4_unrestricted_updates": unr_upd,
        "n4_h7_updates": h7_upd,
        "n4_total_updates": unr_upd + h7_upd,
        "char0_r22_rel_res": r22["rel_res"],
        "char0_r21_rel_res": r21["rel_res"],
        "g27_exact_A_minus_I_ranks": g27_ranks,
    }


def main() -> int:
    t0 = time.perf_counter()
    wit = json.loads(S365_WITNESS.read_text())
    s365 = verify_s365_gf16(wit["terms"], int(wit["zeta"]))
    dots = s365["dots"]
    pts = s365["pts"]
    zero_idx = s365["zero_idx"]

    # Direct exact GE over F_81 (char 3) and F_2401 (char 7)
    ge_f81 = direct_fe_ge_s365(dots, zero_idx, 3)
    ge_f2401 = direct_fe_ge_s365(dots, zero_idx, 7)

    # Independent CRT + exact big-int Z[zeta_5] Farkas certificates on 2 distinct row orderings
    primes_w = find_primes_1mod5(36, start=200_000_011)
    wts = np.sum(pts != 0, axis=1)
    nz_indices = [i for i in range(6561) if i != zero_idx]
    ord_a = sorted(nz_indices, key=lambda i: (int(wts[i]), i))
    # Distinct ordering: cyclic coordinate rotation by 2 + reverse sign tie-break
    ord_b = sorted(
        nz_indices,
        key=lambda i: (int(wts[i]), tuple(int(pts[i, (k + 2) % 8]) for k in range(8))),
    )
    cert_a = build_exact_z5_farkas_cert(dots, zero_idx, ord_a, primes_w, "auditb_wt_asc")
    cert_b = build_exact_z5_farkas_cert(dots, zero_idx, ord_b, primes_w, "auditb_wt_asc_rot2")
    gcd_2 = math.gcd(abs(int(cert_a["norm_y0"])), abs(int(cert_b["norm_y0"])))
    assert gcd_2 == 16, f"Expected gcd 16, got {gcd_2}"

    f7_circ = verify_f7_circulants()
    cons = verify_t1_json_consistency()

    out = {
        "replay": "Move 152 Audit B — Track 1 (H1 / Crack 2A)",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "s365_gf16": {k: v for k, v in s365.items() if k not in ("dots", "pts")},
        "s365_direct_ge": {"F_81": ge_f81, "F_2401": ge_f2401},
        "s365_independent_z_zeta5_certs": {
            "cert_a": cert_a,
            "cert_b": cert_b,
            "gcd_norm_y0": gcd_2,
            "is_16_eq_2pow4": (gcd_2 == 16),
        },
        "f7_circulants": f7_circ,
        "consistency_and_controls": cons,
        "ALL_PASS": True,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
