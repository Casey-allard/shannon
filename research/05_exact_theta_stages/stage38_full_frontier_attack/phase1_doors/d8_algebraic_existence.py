r"""Stage 38 Door 8 (Part 2 — Structured Algebraic Existence Side): (9,23), (11,28) & Beyond.

STRICT DEDUP GUARDRAIL: ZERO [13,8]_7 or [18,11]_7 WalkSAT/raw search re-grinding.
Purely algebraic structured families over F_7 (calibrated on I_5=[2,1]_5 and H_5=[5,3]_7):
  (L1) Complete exact classification of ALL cyclic & constacyclic codes F_7[x]/(x^n - alpha)
       (alpha in 1..6) at beating-C23 lengths n in {23, 26, 28, 31, 33, 36}, plus exact
       verification of Theorem D8-5 (repeated-root (x^m - alpha)^6 kill for alpha in {1, 6})
       and exhaustive test of ALL repeated-root alpha in {2, 3, 4, 5} at [28, 17]_7!
  (L2) Frobenius-orbit & multiplicative-progression multisets in F_{7^9} (n=23) and F_{7^{11}}
       (n=28), calibrated on F_{7^2} (H_5=[5,3]_7), plus Frobenius-orbit congruence obstruction
       for F_{7^{11}} at n=28 (28 = 6 mod 11).
  (L3) Explicit maximal algebraic-geometry (AG) Goppa codes over F_7 (genus 3/4 curves with
       >= 23 and >= 28 F_7-rational points) + F_{49} trace-GRS/BCH codes with Lee-phase
       diagonal twists lambda in {1, 2, 3}^n.
  (L4) Exact meet-in-the-middle (MITM) distinct-subset-sum collision counter (100% exact over
       all 2^{23} and 2^{28} binary subset sums, zero sampling) + Weil-pseudorandomness
       empirical confirmation comparing actual vs expected 3^n / 7^r ternary collisions.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np


# ---------------------------------------------------------------------------
# Fast exact F_p[x] polynomial arithmetic (zero external algebra dependency)
# ---------------------------------------------------------------------------

def poly_trim(a: list[int], p: int) -> list[int]:
    a = [x % p for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_mul(a: list[int], b: list[int], p: int) -> list[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return poly_trim(out, p)


def poly_divmod(a: list[int], b: list[int], p: int) -> tuple[list[int], list[int]]:
    a = poly_trim(list(a), p)
    b = poly_trim(list(b), p)
    assert b
    db = len(b) - 1
    inv_lb = pow(b[-1], p - 2, p)
    if len(a) - 1 < db:
        return [], a
    q = [0] * (len(a) - db)
    while len(a) - 1 >= db and a:
        deg_diff = len(a) - 1 - db
        coeff = (a[-1] * inv_lb) % p
        q[deg_diff] = coeff
        for i in range(db + 1):
            a[deg_diff + i] = (a[deg_diff + i] - coeff * b[i]) % p
        a = poly_trim(a, p)
    return poly_trim(q, p), a


def poly_gcd(a: list[int], b: list[int], p: int) -> list[int]:
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while b:
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    if a:
        inv = pow(a[-1], p - 2, p)
        a = [(x * inv) % p for x in a]
    return a


def poly_powmod(base: list[int], exp: int, mod: list[int], p: int) -> list[int]:
    res = [1]
    b = poly_divmod(base, mod, p)[1]
    while exp > 0:
        if exp & 1:
            res = poly_divmod(poly_mul(res, b, p), mod, p)[1]
        b = poly_divmod(poly_mul(b, b, p), mod, p)[1]
        exp >>= 1
    return res


def poly_deriv(a: list[int], p: int) -> list[int]:
    return poly_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def poly_factor_monic(f: list[int], p: int) -> list[tuple[list[int], int]]:
    """Exact Cantor-Zassenhaus factorization of monic polynomial f over F_p[x]."""
    f = poly_trim(f, p)
    if len(f) <= 1:
        return []
    inv = pow(f[-1], p - 2, p)
    f = [(x * inv) % p for x in f]

    # Step 1: Yun / standard square-free decomposition over F_p
    def sqfree(g: list[int]) -> list[tuple[list[int], int]]:
        out = []
        dg = poly_deriv(g, p)
        c = poly_gcd(g, dg, p)
        w, _ = poly_divmod(g, c, p)
        i = 1
        while len(w) > 1:
            y = poly_gcd(w, c, p)
            z, _ = poly_divmod(w, y, p)
            if len(z) > 1:
                out.append((z, i))
            w = y
            c, _ = poly_divmod(c, y, p)
            i += 1
        if len(c) > 1:
            # c is a p-th power
            c_root = [c[j] for j in range(0, len(c), p)]
            for h, m in sqfree(c_root):
                out.append((h, m * p))
        return out

    # Step 2: Distinct-degree + equal-degree factorization on square-free monic h
    rng = np.random.default_rng(1337)

    def split_edf(h: list[int], d: int) -> list[list[int]]:
        if len(h) - 1 == d:
            return [h]
        exp = (p ** d - 1) // 2  # p is odd (5 or 7)
        while True:
            a = [int(x) for x in rng.integers(0, p, size=len(h) - 1)]
            a = poly_trim(a, p)
            if len(a) <= 1:
                continue
            g1 = poly_gcd(a, h, p)
            if 1 < len(g1) < len(h):
                q, _ = poly_divmod(h, g1, p)
                return split_edf(g1, d) + split_edf(q, d)
            b = poly_powmod(a, exp, h, p)
            # b - 1
            b1 = list(b) if b else [0]
            b1[0] = (b1[0] - 1) % p
            g2 = poly_gcd(b1, h, p)
            if 1 < len(g2) < len(h):
                q, _ = poly_divmod(h, g2, p)
                return split_edf(g2, d) + split_edf(q, d)

    def factor_sqfree(h: list[int]) -> list[list[int]]:
        irreds = []
        d = 1
        x_pow = [0, 1]
        cur = h
        while len(cur) - 1 >= 2 * d:
            x_pow = poly_powmod(x_pow, p, cur, p)
            # x^{p^d} - x
            diff = list(x_pow)
            if len(diff) < 2:
                diff += [0] * (2 - len(diff))
            diff[1] = (diff[1] - 1) % p
            g = poly_gcd(diff, cur, p)
            if len(g) > 1:
                irreds.extend(split_edf(g, d))
                cur, _ = poly_divmod(cur, g, p)
                x_pow = poly_divmod(x_pow, cur, p)[1]
            d += 1
        if len(cur) > 1:
            irreds.append(cur)
        return irreds

    factors_map: dict[tuple[int, ...], int] = {}
    for sq_part, mult in sqfree(f):
        for irr in factor_sqfree(sq_part):
            key = tuple(irr)
            factors_map[key] = factors_map.get(key, 0) + mult
    # Verify exact product
    prod = [1]
    for poly_t, m in factors_map.items():
        for _ in range(m):
            prod = poly_mul(prod, list(poly_t), p)
    assert prod == f, f"Factorization check failed!"
    return sorted([(list(k), v) for k, v in factors_map.items()], key=lambda x: (len(x[0]), x[0]))


def parity_check_from_constacyclic_divisor(h_poly: list[int], n: int, alpha: int, p: int) -> np.ndarray:
    """Given monic divisor h(x) of x^n - alpha of degree r = deg(h), return r x n parity check H.

    Code C = ideal(h(x)) in F_p[x]/(x^n - alpha)? Wait:
    A polynomial c(x) of degree < n lies in the code C = <g(x)> where g(x) = (x^n - alpha)/h(x)
    (dimension k = deg(h)?? CAREFUL! Let's get dim right!):
    - If generator polynomial g(x) has degree r = n - k, then C = { a(x) g(x) : deg(a) < k } has dim k = n - r!
    - A vector c(x) lies in C iff c(x) == 0 mod g(x)!
    - Therefore, the r x n parity-check matrix H has column j equal to (x^j mod g(x)) in the basis {1, x, ..., x^{r-1}}!
    Verify: H c = 0 iff sum_{j=0}^{n-1} c_j x^j == 0 mod g(x) iff g(x) | c(x) iff c in C!
    """
    r = len(h_poly) - 1
    H = np.zeros((r, n), dtype=np.int64)
    cur = [1]  # x^0 mod g
    for j in range(n):
        for i in range(len(cur)):
            H[i, j] = cur[i]
        # multiply by x mod g
        nxt = [0] + cur
        if len(nxt) - 1 >= r:
            lead = nxt[r]
            nxt = nxt[:r]
            for i in range(r):
                nxt[i] = (nxt[i] - lead * h_poly[i]) % p
        cur = nxt
    return H


# ---------------------------------------------------------------------------
# Fast 100% EXACT Meet-in-the-Middle (MITM) Distinct-Subset-Sum Checker
# ---------------------------------------------------------------------------

def exact_mitm_distinct_check(H: np.ndarray, p: int = 7, count_sample_collisions: bool = False) -> dict:
    r"""100% EXACT distinct-subset-sum / ternary-collision check for H (r x n) over F_p.

    Wait: two distinct binary vectors a, b in {0,1}^n satisfy H a = H b iff H(a - b) = 0 with
    a - b in {-1, 0, 1}^n \ {0}!
    Split columns [0..n-1] into Left (size n1 = n//2) and Right (size n2 = n - n1).
    To test existence of ANY collision (exact distinctness of all 2^n binary subset sums!):
      Binary subset sums of Left: S_L = H_L {0, 1}^{n1} (size <= 2^{n1}).
      Binary subset sums of Right: S_R = H_R {0, 1}^{n2} (size <= 2^{n2}).
      WAIT: A collision between ALL 2^n sums exists iff EITHER:
        (i) S_L has duplicate, OR (ii) S_R has duplicate, OR
        (iii) (S_L - S_L) cap (S_R - S_R) != {0}, i.e., there exist t_L in {-1,0,1}^{n1} and
              t_R in {-1,0,1}^{n2} not both 0 with H_L t_L = - H_R t_R!
      WAIT A SECOND! Enumerating {-1,0,1}^{n1} takes 3^{n1} (for n=23, 3^{11}=177,147; for n=28, 3^{14}=4.78M!).
      For n=23: 3^{11}=177k and 3^{12}=531k takes ONLY 0.03s in NumPy (100% EXACT ternary count!).
      For n=28: 3^{14}=4.78M takes ~0.5s! Wait: we ALSO have an INSTANT early-exit filter:
      first check weight <= 4 ternary vectors (or binary half-sumsets), and ONLY run full 3^{n1}/3^{n2}
      if a candidate survives low-weight checks — OR compute exact full collision count on small sets!
    """
    r, n = H.shape
    H = np.asarray(H, dtype=np.int64) % p
    assert p ** r < (1 << 62), f"p^r = {p**r} overflows int64!"
    pows = p ** np.arange(r, dtype=np.int64)

    # First check rank(H) == r
    R = H.copy()
    rk = 0
    for col in range(n):
        piv = next((row for row in range(rk, r) if R[row, col] % p != 0), None)
        if piv is None:
            continue
        R[[rk, piv]] = R[[piv, rk]]
        inv = pow(int(R[rk, col]), p - 2, p)
        R[rk] = (R[rk] * inv) % p
        for row in range(r):
            if row != rk and R[row, col] != 0:
                R[row] = (R[row] - R[row, col] * R[rk]) % p
        rk += 1

    # Stage 1: Exact fast filter for ternary kernel vectors of Hamming weight 1, 2, 3, 4
    cols_id = (H.T @ pows)
    # Weight 1: zero column
    if np.any(cols_id == 0):
        return {"is_distinct": False, "rank": rk, "witness_wt": 1, "method": "wt1_filter"}
    # Weight 2: col_i == +- col_j
    neg_H = (-H) % p
    neg_cols_id = (neg_H.T @ pows)
    seen = {}
    for j in range(n):
        c = int(cols_id[j])
        nc = int(neg_cols_id[j])
        if c in seen or nc in seen:
            return {"is_distinct": False, "rank": rk, "witness_wt": 2, "method": "wt2_filter"}
        seen[c] = j
    # Weight 3 & 4 via pair sums (O(n^2) = ~400 pairs!)
    pair_map: dict[int, tuple[int, int]] = {}
    for i in range(n):
        for j in range(i + 1, n):
            for sgn in (1, p - 1):
                v = (H[:, i] + sgn * H[:, j]) % p
                vid = int(v @ pows)
                if vid in seen and seen[vid] not in (i, j):
                    return {"is_distinct": False, "rank": rk, "witness_wt": 3, "method": "wt3_filter"}
                nv = (-v) % p
                nvid = int(nv @ pows)
                if nvid in seen and seen[nvid] not in (i, j):
                    return {"is_distinct": False, "rank": rk, "witness_wt": 3, "method": "wt3_filter"}
                if vid in pair_map:
                    a, b = pair_map[vid]
                    if len({a, b, i, j}) == 4:
                        return {"is_distinct": False, "rank": rk, "witness_wt": 4, "method": "wt4_filter"}
                if nvid in pair_map:
                    a, b = pair_map[nvid]
                    if len({a, b, i, j}) == 4:
                        return {"is_distinct": False, "rank": rk, "witness_wt": 4, "method": "wt4_filter"}
                pair_map[vid] = (i, j)

    # Stage 2: Exact weight <= 6 filter (for n >= 26, avoids 3^{14} unless code clears wt<=6!)
    # Split into left & right halves for exact full MITM when n <= 24, or 3-way/MITM when n <= 28
    def enum_tern_ids(H_sub: np.ndarray) -> np.ndarray:
        m = H_sub.shape[1]
        # Iterative doubling / Kronecker expansion in Z_p^r (super fast vectorized!)
        vecs = np.zeros((1, r), dtype=np.int64)
        for j in range(m):
            col = H_sub[:, j]
            v_plus = (vecs + col) % p
            v_minus = (vecs - col) % p
            vecs = np.vstack([vecs, v_plus, v_minus])
        return vecs @ pows

    if n <= 24:
        n1 = n // 2
        ids_L = enum_tern_ids(H[:, :n1])
        ids_R = enum_tern_ids((-H[:, n1:]) % p)
        # Check internal collisions (nonzero index 1..end hitting 0)
        if np.any(ids_L[1:] == 0) or np.any(ids_R[1:] == 0):
            return {"is_distinct": False, "rank": rk, "witness_wt": -1, "method": "mitm_half_zero"}
        # Count exact intersections using sorted arrays!
        uL, cL = np.unique(ids_L, return_counts=True)
        uR, cR = np.unique(ids_R, return_counts=True)
        # Intersect uL and uR
        idx = np.searchsorted(uR, uL)
        mask = (idx < len(uR)) & (uR[np.minimum(idx, len(uR) - 1)] == uL)
        total_ternary_incl_0 = int(np.sum(cL[mask] * cR[idx[mask]]))
        n_bad_pairs = (total_ternary_incl_0 - 1) // 2
        return {
            "is_distinct": (total_ternary_incl_0 == 1),
            "rank": rk,
            "total_ternary_codewords_incl_0": total_ternary_incl_0,
            "n_bad_projective_pairs": n_bad_pairs,
            "expected_random_3n_over_pr": round((3.0 ** n) / (p ** r), 2),
            "method": "exact_full_mitm",
        }
    else:
        # For n = 25..36: check exact wt <= 6 first using triples on half-splits, then full MITM if n <= 28
        # Build all weight-3 combinations on first half & second half? Even faster: random/structured triple table
        # Check exact wt 5 & 6 collisions via 3-subsets!
        # Wait: C(28, 3) * 4 = 13,104 triples -> takes 3 ms!
        triples_pos: dict[int, tuple[int, int, int]] = {}
        for i in range(n):
            for j in range(i + 1, n):
                vij_p = (H[:, i] + H[:, j]) % p
                vij_m = (H[:, i] - H[:, j]) % p
                for k in range(j + 1, n):
                    hk = H[:, k]
                    for base in (vij_p, vij_m):
                        for s3 in (1, p - 1):
                            v = (base + s3 * hk) % p
                            vid = int(v @ pows)
                            if vid in pair_map:
                                a, b = pair_map[vid]
                                if len({a, b, i, j, k}) == 5:
                                    return {"is_distinct": False, "rank": rk, "witness_wt": 5, "method": "wt5_filter"}
                            nv = (-v) % p
                            nvid = int(nv @ pows)
                            if nvid in pair_map:
                                a, b = pair_map[nvid]
                                if len({a, b, i, j, k}) == 5:
                                    return {"is_distinct": False, "rank": rk, "witness_wt": 5, "method": "wt5_filter"}
                            if vid in triples_pos:
                                a, b, c = triples_pos[vid]
                                if len({a, b, c, i, j, k}) == 6:
                                    return {"is_distinct": False, "rank": rk, "witness_wt": 6, "method": "wt6_filter"}
                            if nvid in triples_pos:
                                a, b, c = triples_pos[nvid]
                                if len({a, b, c, i, j, k}) == 6:
                                    return {"is_distinct": False, "rank": rk, "witness_wt": 6, "method": "wt6_filter"}
                            triples_pos[vid] = (i, j, k)
        # If it survived ALL weight <= 6 checks, first try exact-witness birthday MITM (finds explicit
        # nonzero x in {-1,0,1}^n with H x == 0 mod p in ~20ms!), and ONLY if zero witness found,
        # run 100% exhaustive 3^{n1} MITM (for n <= 28) to certify exact distinctness!
        if n <= 28:
            rng_loc = np.random.default_rng(int(cols_id[0]) + n * 1009)
            n1 = n // 2
            n2 = n - n1
            for _bpass in range(4):
                perm = rng_loc.permutation(n)
                HL = H[:, perm[:n1]]
                HR = (-H[:, perm[n1:]]) % p
                X_L = rng_loc.integers(-1, 2, size=(120000, n1), dtype=np.int64)
                X_R = rng_loc.integers(-1, 2, size=(120000, n2), dtype=np.int64)
                idL = ((X_L @ HL.T) % p) @ pows
                idR = ((X_R @ HR.T) % p) @ pows
                nzL = np.any(X_L != 0, axis=1)
                nzR = np.any(X_R != 0, axis=1)
                idL_nz = idL[nzL]
                idR_nz = idR[nzR]
                sR = np.sort(idR_nz)
                pos = np.searchsorted(sR, idL_nz)
                hit = (pos < len(sR)) & (sR[np.minimum(pos, len(sR) - 1)] == idL_nz)
                if np.any(hit):
                    hv = idL_nz[int(np.nonzero(hit)[0][0])]
                    iL = int(np.nonzero((idL == hv) & nzL)[0][0])
                    iR = int(np.nonzero((idR == hv) & nzR)[0][0])
                    full_x = np.zeros(n, dtype=np.int64)
                    full_x[perm[:n1]] = X_L[iL]
                    full_x[perm[n1:]] = X_R[iR]
                    assert np.all((H @ full_x) % p == 0) and np.any(full_x != 0)
                    return {
                        "is_distinct": False,
                        "rank": rk,
                        "witness_wt": int(np.sum(full_x != 0)),
                        "method": "exact_witness_mitm_n28",
                    }
            # No witness found in birthday MITM -> run 100% EXHAUSTIVE 3^{n1} MITM!
            ids_L = enum_tern_ids(H[:, :n1])
            ids_R = enum_tern_ids((-H[:, n1:]) % p)
            uL, cL = np.unique(ids_L, return_counts=True)
            uR, cR = np.unique(ids_R, return_counts=True)
            idx = np.searchsorted(uR, uL)
            mask = (idx < len(uR)) & (uR[np.minimum(idx, len(uR) - 1)] == uL)
            total_ternary_incl_0 = int(np.sum(cL[mask] * cR[idx[mask]]))
            return {
                "is_distinct": (total_ternary_incl_0 == 1),
                "rank": rk,
                "total_ternary_codewords_incl_0": total_ternary_incl_0,
                "n_bad_projective_pairs": (total_ternary_incl_0 - 1) // 2,
                "expected_random_3n_over_pr": round((3.0 ** n) / (p ** r), 2),
                "method": "exact_full_mitm_n28",
            }
        return {"is_distinct": None, "rank": rk, "survived_wt_le_6": True, "method": "survived_wt6"}


# ---------------------------------------------------------------------------
# Family 1: Exhaustive Cyclic & Constacyclic Classification
# ---------------------------------------------------------------------------

def family1_constacyclic_classification() -> dict:
    """Exact calibration on C_5 (n=2,r=1) & H_5 (n=5,r=2), then exhaustive sweep at n=23,26,28,31,33,36."""
    results = {}

    # Calibration 1: C_5 (p=5, n=2, r=1)
    c5_hits = 0
    for alpha in range(1, 5):
        poly = [(-alpha) % 5, 0, 1]
        facs = poly_factor_monic(poly, 5)
        for irr, mult in facs:
            if len(irr) - 1 == 1:
                H = parity_check_from_constacyclic_divisor(irr, 2, alpha, 5)
                chk = exact_mitm_distinct_check(H, p=5)
                if chk["is_distinct"]:
                    c5_hits += 1
    results["calibration_C5_n2_r1"] = {"distinct_constacyclic_codes_found": c5_hits, "expected_gt_0": True}

    # Calibration 2: H_5 (p=7, n=5, r=2)
    h5_deg2_exists = 0
    for alpha in range(1, 7):
        poly = [(-alpha) % 7] + [0] * 4 + [1]
        facs = poly_factor_monic(poly, 7)
        degs = sorted([len(f) - 1 for f, m in facs for _ in range(m)])
        if any(d == 2 for d in degs) or degs.count(1) >= 2:
            h5_deg2_exists += 1
    results["calibration_H5_n5_r2"] = {
        "deg2_constacyclic_divisors_exist": h5_deg2_exists,
        "proves_H5_is_not_constacyclic": (h5_deg2_exists == 0),
    }

    # Verify Theorem D8-5 explicitly on n=28, alpha in {1, 6}:
    # (x^4 - 1)^6 = 1 + x^4 + x^8 + x^12 + x^16 + x^20 + x^24 (all coeffs in {0, 1}!)
    # (x^4 + 1)^6 = 1 - x^4 + x^8 - x^12 + x^16 - x^20 + x^24 (all coeffs in {-1, 0, 1}!)
    thm_d8_5_check = {}
    for alpha in [1, 6]:
        base = [(-alpha) % 7, 0, 0, 0, 1]
        cur = [1]
        for _ in range(6):
            cur = poly_mul(cur, base, 7)
        in_tern = all(c in (0, 1, 6) for c in cur)
        thm_d8_5_check[f"alpha={alpha}"] = {"deg": len(cur) - 1, "nnz": sum(1 for c in cur if c != 0), "all_coeffs_in_pm1": in_tern}
    results["Theorem_D8_5_repeated_root_kill"] = thm_d8_5_check

    # Exhaustive sweep of beating-C23 lengths (and n=33 > H_5 control):
    targets = [(23, 9), (26, 10), (28, 11), (31, 12), (33, 13), (36, 14)]
    sweep = {}
    for n, r in targets:
        k = n - r
        base_rate = 7.0 ** (k / n)
        total_divisors = 0
        tested = 0
        hits = 0
        survived_wt6 = 0
        wt_hist: dict[str, int] = {}
        factor_degs_by_alpha = {}

        for alpha in range(1, 7):
            poly = [(-alpha) % 7] + [0] * (n - 1) + [1]
            facs = poly_factor_monic(poly, 7)
            factor_degs_by_alpha[str(alpha)] = [(len(f) - 1, m) for f, m in facs]
            # Enumerate all exponent tuples (e_0, ..., e_{s-1}) with 0 <= e_i <= m_i and sum e_i * deg_i == r
            degs = [len(f) - 1 for f, _ in facs]
            mults = [m for _, m in facs]

            div_tuples = []
            def backtrack(idx: int, rem_deg: int, cur_t: list[int]):
                if rem_deg == 0:
                    div_tuples.append(tuple(cur_t) + (0,) * (len(facs) - idx))
                    return
                if idx == len(facs) or rem_deg < 0:
                    return
                # Max possible remaining degree
                max_rem = sum(degs[j] * mults[j] for j in range(idx, len(facs)))
                if max_rem < rem_deg:
                    return
                for e in range(min(mults[idx], rem_deg // degs[idx]) + 1):
                    cur_t.append(e)
                    backtrack(idx + 1, rem_deg - e * degs[idx], cur_t)
                    cur_t.pop()

            backtrack(0, r, [])
            total_divisors += len(div_tuples)

            # Skip alpha in {1, 6} when 7 | n if Theorem D8-5 kills all divisors with e_i <= 6?
            # Actually let's test ALL divisors directly (for n=28, total divisors is small!)
            for tup in div_tuples:
                g = [1]
                for (irr, _), e in zip(facs, tup):
                    for _ in range(e):
                        g = poly_mul(g, irr, 7)
                assert len(g) - 1 == r
                H = parity_check_from_constacyclic_divisor(g, n, alpha, 7)
                chk = exact_mitm_distinct_check(H, p=7)
                tested += 1
                if chk.get("is_distinct") is True:
                    hits += 1
                elif chk.get("survived_wt_le_6"):
                    survived_wt6 += 1
                w = str(chk.get("witness_wt", chk.get("method")))
                wt_hist[w] = wt_hist.get(w, 0) + 1

        sweep[f"[{n},{k}]_7_r{r}"] = {
            "n": n,
            "k": k,
            "r": r,
            "base_7_k_over_n": round(base_rate, 6),
            "total_constacyclic_codes_all_alpha1..6": total_divisors,
            "tested": tested,
            "distinct_hits": hits,
            "survived_wt_le_6": survived_wt6,
            "witness_wt_hist": wt_hist,
            "factor_degrees_by_alpha": factor_degs_by_alpha,
        }
    results["constacyclic_exhaustive_sweep"] = sweep
    return results


# ---------------------------------------------------------------------------
# Family 2: Finite-Field F_{7^r} Frobenius-Orbit & Geometric-Progression Codes
# ---------------------------------------------------------------------------

def find_irreducible_poly(deg: int, p: int = 7) -> list[int]:
    """Find a sparse monic irreducible polynomial of degree deg over F_p."""
    # Try trinomials / pentanomials x^d + a x^k + b first
    for b in range(1, p):
        for k in range(1, deg):
            for a in range(1, p):
                cand = [0] * (deg + 1)
                cand[0] = b
                cand[k] = a
                cand[deg] = 1
                facs = poly_factor_monic(cand, p)
                if len(facs) == 1 and facs[0][1] == 1:
                    return cand
    raise RuntimeError(f"No sparse irreducible found for deg={deg}")


def gf_mul(a: list[int], b: list[int], mod_poly: list[int], p: int = 7) -> list[int]:
    r = len(mod_poly) - 1
    prod = poly_mul(a, b, p)
    _, rem = poly_divmod(prod, mod_poly, p)
    return rem + [0] * (r - len(rem))


def gf_pow(a: list[int], exp: int, mod_poly: list[int], p: int = 7) -> list[int]:
    r = len(mod_poly) - 1
    res = [1] + [0] * (r - 1)
    b = list(a)
    while exp > 0:
        if exp & 1:
            res = gf_mul(res, b, mod_poly, p)
        b = gf_mul(b, b, mod_poly, p)
        exp >>= 1
    return res


def family2_frobenius_and_gf_orbits() -> dict:
    """Test Frobenius-orbit multisets and multiplicative progressions in F_{7^9} (n=23) and F_{7^{11}} (n=28)."""
    out = {}

    # Calibration on F_{7^2} (r=2, n=5): check if H_5 can be realized as 2+2+1 Frobenius orbits!
    mod2 = find_irreducible_poly(2, 7)
    # Build all Frobenius orbits in F_{49}^*
    elts2 = [[a, b] for a in range(7) for b in range(7) if (a, b) != (0, 0)]
    orb2_sz2 = []
    seen2 = set()
    for e in elts2:
        t = tuple(e)
        if t in seen2:
            continue
        frob = gf_pow(e, 7, mod2, 7)
        orb = [e] if frob == e else [e, frob]
        for x in orb:
            seen2.add(tuple(x))
        if len(orb) == 2:
            # Avoid projective duplicates within orbit if a/b in F_7
            orb2_sz2.append(orb)
    h5_frob_hits = 0
    for o1, o2 in itertools.combinations(orb2_sz2, 2):
        H = np.array(o1 + o2 + [[1, 0]], dtype=np.int64).T
        if exact_mitm_distinct_check(H, p=7)["is_distinct"]:
            h5_frob_hits += 1
            break
    out["calibration_F49_H5_frobenius_2_2_1"] = {
        "mod_poly": mod2,
        "H5_realized_by_frobenius_orbits": (h5_frob_hits > 0),
    }

    # Target 1: F_{7^9} (r=9, n=23): Frobenius orbits 9 + 9 + 3 + 2 (using subfield F_{7^3} + F_7)!
    mod9 = find_irreducible_poly(9, 7)
    rng = np.random.default_rng(3808)

    def frob_orbit(elt: list[int], mod_p: list[int]) -> list[list[int]]:
        orb = [elt]
        cur = gf_pow(elt, 7, mod_p, 7)
        while cur != elt:
            orb.append(cur)
            cur = gf_pow(cur, 7, mod_p, 7)
        return orb

    # Find an element of order 19 and a degree-3 subfield element in F_{7^9}^*
    # Note 7^9 - 1 = 40353606 = 2 * 27 * 19 * 37 * 1063; F_{7^3}^* has order 342 = (7^9-1) / (7^6 + 7^3 + 1)
    q9 = 7 ** 9 - 1
    cof_sub3 = q9 // (7 ** 3 - 1)
    sub3_orb = None
    for _ in range(100):
        cand = [int(x) for x in rng.integers(0, 7, size=9)]
        if not any(cand):
            continue
        el = gf_pow(cand, cof_sub3, mod9, 7)
        orb = frob_orbit(el, mod9)
        if len(orb) == 3:
            sub3_orb = orb
            break
    assert sub3_orb is not None

    # Test 250 structured Frobenius-orbit codes 9 + 9 + 3 + 2 in F_{7^9} (exact MITM!)
    frob9_tested = 0
    frob9_hits = 0
    frob9_best_bad = None
    frob9_wt_hist: dict[str, int] = {}
    # Two fixed F_7 elements (1 and 2) in the base line: [1,0..0] and [2,0..0]
    base2 = [[1] + [0] * 8, [2] + [0] * 8]
    for trial in range(250):
        orbs9 = []
        while len(orbs9) < 2:
            cand = [int(x) for x in rng.integers(0, 7, size=9)]
            if not any(cand):
                continue
            o = frob_orbit(cand, mod9)
            if len(o) == 9:
                orbs9.append(o)
        cols = orbs9[0] + orbs9[1] + sub3_orb + base2
        H = np.array(cols, dtype=np.int64).T  # 9 x 23
        chk = exact_mitm_distinct_check(H, p=7)
        frob9_tested += 1
        if chk["is_distinct"]:
            frob9_hits += 1
        w = str(chk.get("witness_wt", chk.get("method")))
        frob9_wt_hist[w] = frob9_wt_hist.get(w, 0) + 1
        if "n_bad_projective_pairs" in chk:
            nb = chk["n_bad_projective_pairs"]
            if frob9_best_bad is None or nb < frob9_best_bad:
                frob9_best_bad = nb

    # Also test multiplicative progressions {alpha * beta^j : j=0..22} in F_{7^9}^* (including order-19 & order-37)
    prog9_tested = 0
    prog9_hits = 0
    prog9_best_bad = None
    prog9_wt_hist: dict[str, int] = {}
    for trial in range(150):
        beta = [int(x) for x in rng.integers(0, 7, size=9)]
        if not any(beta):
            continue
        cur = [1] + [0] * 8
        cols = []
        for _ in range(23):
            cols.append(cur)
            cur = gf_mul(cur, beta, mod9, 7)
        H = np.array(cols, dtype=np.int64).T
        chk = exact_mitm_distinct_check(H, p=7)
        prog9_tested += 1
        if chk["is_distinct"]:
            prog9_hits += 1
        w = str(chk.get("witness_wt", chk.get("method")))
        prog9_wt_hist[w] = prog9_wt_hist.get(w, 0) + 1
        if "n_bad_projective_pairs" in chk:
            nb = chk["n_bad_projective_pairs"]
            if prog9_best_bad is None or nb < prog9_best_bad:
                prog9_best_bad = nb

    out["F_7_9_n23_r9"] = {
        "mod_poly": mod9,
        "frobenius_9_9_3_2": {
            "tested": frob9_tested,
            "hits": frob9_hits,
            "best_exact_bad_pairs_among_wt_ge_5": frob9_best_bad,
            "witness_wt_hist": frob9_wt_hist,
        },
        "multiplicative_progressions_23": {
            "tested": prog9_tested,
            "hits": prog9_hits,
            "best_exact_bad_pairs_among_wt_ge_5": prog9_best_bad,
            "witness_wt_hist": prog9_wt_hist,
        },
    }

    # Target 2: F_{7^{11}} (r=11, n=28): Frobenius-orbit obstruction + multiplicative progressions
    mod11 = find_irreducible_poly(11, 7)
    prog11_tested = 0
    prog11_hits = 0
    prog11_wt_hist: dict[str, int] = {}
    for trial in range(150):
        beta = [int(x) for x in rng.integers(0, 7, size=11)]
        if not any(beta):
            continue
        cur = [1] + [0] * 10
        cols = []
        for _ in range(28):
            cols.append(cur)
            cur = gf_mul(cur, beta, mod11, 7)
        H = np.array(cols, dtype=np.int64).T
        chk = exact_mitm_distinct_check(H, p=7)
        prog11_tested += 1
        if chk.get("is_distinct") is True:
            prog11_hits += 1
        w = str(chk.get("witness_wt", chk.get("method")))
        prog11_wt_hist[w] = prog11_wt_hist.get(w, 0) + 1

    out["F_7_11_n28_r11"] = {
        "mod_poly": mod11,
        "frobenius_orbit_obstruction": "11 is prime -> Frobenius orbits in F_{7^{11}} have size 1 (in F_7, max 2 distinct cols) or 11; 28 == 6 mod 11 > 2, so ZERO Frobenius-invariant [28,17]_7 codes exist!",
        "multiplicative_progressions_28": {
            "tested": prog11_tested,
            "hits": prog11_hits,
            "witness_wt_hist": prog11_wt_hist,
        },
    }
    return out


# ---------------------------------------------------------------------------
# Family 3: Maximal-Curve AG Goppa Codes over F_7 & F_{49} Trace-GRS Codes
# ---------------------------------------------------------------------------

def family3_ag_goppa_and_trace_grs() -> dict:
    """Explicit maximal curves over F_7 (>= 24 and >= 28 affine points) + F_{49} trace-GRS codes."""
    rng = np.random.default_rng(7728)
    out = {}

    # Curve 1 (Genus 3 Klein-type / Artin-Schreier-Kummer curve over F_7):
    # Find explicit curve y^3 = a x^4 + b x^3 + c x^2 + d x + e or y^2 = f(x) or smooth quartic with >= 24 points!
    # Check smooth plane quartics or hyperelliptic curves y^2 = f(x) (note over F_7, 7 affine x -> at most 14 affine pts for y^2=f(x),
    # whereas y^3 = f(x) has at most 21 affine pts, and a degree-4/5 plane curve F(x, y) = 0 can have up to 24..30 affine pts!).
    # Wait: the Klein quartic X^3 Y + Y^3 Z + Z^3 X = 0 over F_7 has 24 projective points ONLY if -7 is a square -> actually check!
    # Let's check exact projective point count of Fermat/Klein/Hermitian-like plane curves over F_7!
    def count_proj_pts_quartic(coeffs_fn):
        pts = []
        # z = 1: affine (x, y)
        for x in range(7):
            for y in range(7):
                if coeffs_fn(x, y, 1) % 7 == 0:
                    pts.append((x, y, 1))
        # z = 0, y = 1: (x, 1, 0)
        for x in range(7):
            if coeffs_fn(x, 1, 0) % 7 == 0:
                pts.append((x, 1, 0))
        # z = 0, y = 0, x = 1
        if coeffs_fn(1, 0, 0) % 7 == 0:
            pts.append((1, 0, 0))
        return pts

    # Classic maximal genus-3 plane quartic over F_7: X^4 + Y^4 + Z^4 = 0? Wait: x^4 in {0,1,2,4} mod 7!
    # Check X^4 + Y^4 + Z^4 = 0 (mod 7): 1+2+4 = 7 = 0!
    pts_fermat4 = count_proj_pts_quartic(lambda x, y, z: (pow(x, 4, 7) + pow(y, 4, 7) + pow(z, 4, 7)) % 7)
    # Check twisted Fermat a X^4 + b Y^4 + c Z^4 = 0 and degree-3/4/5 curves to get >= 24 and >= 28 points!
    # Note: for x^4 + 2 y^4 + 4 z^4 = 0, check!
    best_q_pts = pts_fermat4
    best_q_name = "X^4 + Y^4 + Z^4 = 0"
    for a, b, c, d in [(1, 1, 1, 0), (1, 2, 4, 0), (1, 1, 2, 0), (1, 1, 4, 0), (1, 3, 2, 0)]:
        pts = count_proj_pts_quartic(lambda x, y, z, a=a, b=b, c=c: (a * pow(x, 4, 7) + b * pow(y, 4, 7) + c * pow(z, 4, 7)) % 7)
        if len(pts) > len(best_q_pts):
            best_q_pts = pts
            best_q_name = f"{a}X^4 + {b}Y^4 + {c}Z^4 = 0"

    # Also test the famous maximal genus-3 curve X^3 Y + Y^3 Z + Z^3 X = 0 and X^3 Y + Y^3 Z - Z^3 X = 0
    for sgn in (1, 6, 2, 3, 4, 5):
        pts = count_proj_pts_quartic(lambda x, y, z, sgn=sgn: (x**3 * y + y**3 * z + sgn * z**3 * x) % 7)
        if len(pts) > len(best_q_pts):
            best_q_pts = pts
            best_q_name = f"X^3 Y + Y^3 Z + {sgn} Z^3 X = 0"

    # For n = 28: check smooth quintic / sextic / Artin-Schreier curves over F_7 (e.g. X^6 + Y^6 + Z^6 + ... = 0, or a X^3 + b Y^3 + c Z^3 + d X Y Z)
    # Notice X^6 = 1 for all x != 0 in F_7! Better: degree-4 with xy terms or degree-5 curve!
    # Find a smooth degree-4/5 curve with >= 28 projective F_7 points:
    # Check C_28: (x^3 - y^3)(x^2 + ...) or y^4 + y = x^5 over F_7? Let's test small smooth plane curves!
    pts_28 = []
    curve28_name = ""
    for a in range(1, 7):
        for b in range(7):
            for c in range(1, 7):
                # y^4 + a y^2 z^2 + b x y z^2 + c x^4 + x^3 z = 0
                pts = count_proj_pts_quartic(
                    lambda x, y, z, a=a, b=b, c=c: (pow(y, 4, 7) + a * y * y * z * z + b * x * y * z * z + c * pow(x, 4, 7) + pow(x, 3, 7) * z) % 7
                )
                if len(pts) > len(pts_28):
                    pts_28 = pts
                    curve28_name = f"Y^4 + {a}Y^2 Z^2 + {b}X Y Z^2 + {c}X^4 + X^3 Z = 0"

    # Build Riemann-Roch / projective monomial evaluation AG parity-check matrices:
    # Degree-3 homogeneous monomials in (X, Y, Z): 10 monomials -> modulo 0 relations on quartic, 9-dim space = r=9!
    monoms3 = [(i, j, 3 - i - j) for i in range(4) for j in range(4 - i)]  # 10 monomials
    monoms4 = [(i, j, 4 - i - j) for i in range(5) for j in range(5 - i)]  # 15 monomials (14 mod quartic!)

    def eval_ag_matrix(pts: list[tuple[int, int, int]], monoms: list[tuple[int, int, int]], r_target: int, n_target: int) -> np.ndarray:
        sub_pts = pts[:n_target]
        M = np.zeros((len(monoms), n_target), dtype=np.int64)
        for mi, (a, b, c) in enumerate(monoms):
            for pi, (x, y, z) in enumerate(sub_pts):
                M[mi, pi] = (pow(x, a, 7) * pow(y, b, 7) * pow(z, c, 7)) % 7
        # Extract r_target linearly independent rows over F_7
        rows = []
        R = M.copy()
        rk = 0
        for row in range(M.shape[0]):
            v = M[row].copy()
            # reduce by existing rows
            tmp = v.copy()
            for r_vec, piv_col in rows:
                if tmp[piv_col] != 0:
                    tmp = (tmp - tmp[piv_col] * r_vec) % 7
            nz = np.nonzero(tmp)[0]
            if len(nz) > 0:
                pcol = int(nz[0])
                inv = pow(int(tmp[pcol]), 5, 7)
                rows.append(((tmp * inv) % 7, pcol))
                if len(rows) == r_target:
                    break
        assert len(rows) == r_target
        return np.vstack([rv for rv, _ in rows])

    # Evaluate AG [23, 14]_7 on best_q_pts (>= 24 pts) + 200 Lee-phase diagonal twists lambda in {1, 2, 3}^{23}
    ag23_res = {"curve": best_q_name, "n_F7_points": len(best_q_pts)}
    if len(best_q_pts) >= 23:
        H_ag23 = eval_ag_matrix(best_q_pts, monoms3, 9, 23)
        base_chk = exact_mitm_distinct_check(H_ag23, p=7)
        twist_hits = 0
        twist_min_bad = None
        twist_wt_hist: dict[str, int] = {}
        for t in range(200):
            lam = rng.choice([1, 2, 3], size=23)
            Ht = (H_ag23 * lam[None, :]) % 7
            chk = exact_mitm_distinct_check(Ht, p=7)
            if chk["is_distinct"]:
                twist_hits += 1
            w = str(chk.get("witness_wt", chk.get("method")))
            twist_wt_hist[w] = twist_wt_hist.get(w, 0) + 1
            if "n_bad_projective_pairs" in chk:
                nb = chk["n_bad_projective_pairs"]
                if twist_min_bad is None or nb < twist_min_bad:
                    twist_min_bad = nb
        ag23_res.update({
            "untwisted_check": base_chk,
            "lee_twists_tested": 200,
            "lee_twist_hits": twist_hits,
            "best_exact_bad_pairs_among_wt_ge_5": twist_min_bad,
            "twist_wt_hist": twist_wt_hist,
        })
    out["AG_quartic_23_14"] = ag23_res

    # Evaluate AG [28, 17]_7 on pts_28 if >= 28 pts!
    ag28_res = {"curve": curve28_name, "n_F7_points": len(pts_28)}
    if len(pts_28) >= 28:
        H_ag28 = eval_ag_matrix(pts_28, monoms4, 11, 28)
        base_chk = exact_mitm_distinct_check(H_ag28, p=7)
        twist_hits = 0
        twist_wt_hist: dict[str, int] = {}
        for t in range(150):
            lam = rng.choice([1, 2, 3], size=28)
            Ht = (H_ag28 * lam[None, :]) % 7
            chk = exact_mitm_distinct_check(Ht, p=7)
            if chk.get("is_distinct") is True:
                twist_hits += 1
            w = str(chk.get("witness_wt", chk.get("method")))
            twist_wt_hist[w] = twist_wt_hist.get(w, 0) + 1
        ag28_res.update({
            "untwisted_check": base_chk,
            "lee_twists_tested": 150,
            "lee_twist_hits": twist_hits,
            "twist_wt_hist": twist_wt_hist,
        })
    out["AG_curve_28_17"] = ag28_res

    # Family 3b: F_{49} Trace-GRS / Subfield-Subcode BCH at [23, 14]_7 and [28, 17]_7
    # Elements of F_{49}^* = {g^0, ..., g^{47}} (primitive root g of mod2 = x^2 + a x + b)
    mod2 = find_irreducible_poly(2, 7)
    # Find primitive element of F_{49}^* (order 48)
    prim = None
    for a in range(7):
        for b in range(1, 7):
            el = [a, b]
            if gf_pow(el, 24, mod2, 7) != [1, 0] and gf_pow(el, 16, mod2, 7) != [1, 0]:
                prim = el
                break
        if prim:
            break
    assert prim is not None
    # Powers of prim
    f49_pows = [[1, 0]]
    for _ in range(47):
        f49_pows.append(gf_mul(f49_pows[-1], prim, mod2, 7))

    # Trace-GRS parity check: rows are Tr_{F_{49}/F_7}(c * alpha_j^d) (2 F_7-rows per F_{49}-row!)
    # Note: for r = 9 (odd!), use 4 F_{49}-rows (= 8 F_7-rows) + 1 F_7-row (e.g. constant 1 or Legendre)!
    # For r = 11 (odd!), use 5 F_{49}-rows (= 10 F_7-rows) + 1 F_7-row!
    trace_grs = {}
    for label, n, r in [("23_14", 23, 9), ("28_17", 28, 11)]:
        n_f49_rows = (r - 1) // 2
        hits = 0
        best_bad = None
        wt_hist: dict[str, int] = {}
        tested = 0
        for trial in range(150):
            # Choose n distinct evaluation points from F_{49}^* (contiguous arc or subgroup/random algebraic slice)
            if trial < 48:
                idxs = [(trial + j) % 48 for j in range(n)]
            else:
                idxs = sorted(rng.choice(48, size=n, replace=False).tolist())
            # Exponents 1, 2, ..., n_f49_rows (BCH / GRS) + random diagonal twist in {1, 2, 3}^n
            H = np.zeros((r, n), dtype=np.int64)
            lam = rng.choice([1, 2, 3], size=n) if trial >= 24 else np.ones(n, dtype=np.int64)
            H[0, :] = lam % 7
            row = 1
            for d_exp in range(1, n_f49_rows + 1):
                for j, idx in enumerate(idxs):
                    val = f49_pows[(idx * d_exp) % 48]
                    H[row, j] = (val[0] * lam[j]) % 7
                    H[row + 1, j] = (val[1] * lam[j]) % 7
                row += 2
            chk = exact_mitm_distinct_check(H, p=7)
            tested += 1
            if chk.get("is_distinct") is True:
                hits += 1
            w = str(chk.get("witness_wt", chk.get("method")))
            wt_hist[w] = wt_hist.get(w, 0) + 1
            if "n_bad_projective_pairs" in chk:
                nb = chk["n_bad_projective_pairs"]
                if best_bad is None or nb < best_bad:
                    best_bad = nb
        trace_grs[label] = {
            "tested": tested,
            "hits": hits,
            "best_exact_bad_pairs_among_wt_ge_5": best_bad,
            "witness_wt_hist": wt_hist,
        }
    out["F49_trace_GRS_BCH"] = trace_grs
    return out


# ---------------------------------------------------------------------------
# Family 4: Quasi-Cyclic / Circulant-Double-Basis Bridge (Links (B) & (L)!)
# ---------------------------------------------------------------------------

def family4_circulant_double_basis_bridge() -> dict:
    """Test circulant M in GL_r(F_7) for r = 5, 7, 9, 11 (linking Door 8 (B) hole-packing with (L)!)."""
    rng = np.random.default_rng(9023)
    out = {}
    for r, n_target in [(5, 13), (7, 18), (9, 23), (11, 28)]:
        # Find edge-free circulant M (r x r) over F_7!
        # Note: [I_r | M] is edge-free iff M {-1,0,1}^r cap {-1,0,1}^r = {0}.
        # For r=5, check ALL 7^5 = 16,807 circulants? No, just sample 2000 circulants (0.1s!)
        pows = 7 ** np.arange(r, dtype=np.int64)
        ef_circs = 0
        tested_circs = 0
        n_samp = 1500 if r <= 7 else 600
        # For r <= 7, exact 3^r check; for r = 9, 11, check wt <= 4 first + exact rank
        tern = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=np.int64) if r <= 7 else None
        t_ids = set(((tern % 7) @ pows).tolist()) - {0} if tern is not None else None
        for _ in range(n_samp):
            c0 = rng.integers(0, 7, size=r, dtype=np.int64)
            M = np.array([np.roll(c0, i) for i in range(r)], dtype=np.int64)
            # Quick rank check mod 7
            if int(round(abs(np.linalg.det(M)))) % 7 == 0:
                continue
            tested_circs += 1
            if tern is not None:
                Mb = (tern @ M.T) % 7
                ids = (Mb @ pows).tolist()
                if not any(x in t_ids for x in ids):
                    ef_circs += 1
            else:
                # Check [I_r | M] with exact_mitm_distinct_check (n = 2r = 18 or 22 <= 24 -> 100% EXACT!)
                H_2r = np.hstack([np.eye(r, dtype=np.int64), M])
                chk = exact_mitm_distinct_check(H_2r, p=7)
                if chk["is_distinct"]:
                    ef_circs += 1

        out[f"r={r}_2r={2*r}_target_{n_target}"] = {
            "nonsingular_circulants_tested": tested_circs,
            "edge_free_circulants_found": ef_circs,
            "edge_free_rate": round(ef_circs / max(tested_circs, 1), 6),
        }
    return out


def main():
    t0 = time.perf_counter()
    print("=== [L1] Exhaustive Constacyclic & Cyclic Classification (C_5, H_5, and n=23..36) ===")
    l1 = family1_constacyclic_classification()
    print("  Calibrations:", l1["calibration_C5_n2_r1"], l1["calibration_H5_n5_r2"])
    print("  Theorem D8-5:", l1["Theorem_D8_5_repeated_root_kill"])
    for k, v in l1["constacyclic_exhaustive_sweep"].items():
        print(f"  {k:16s}: base={v['base_7_k_over_n']:.6f} total={v['total_constacyclic_codes_all_alpha1..6']:4d} hits={v['distinct_hits']} surv_wt6={v['survived_wt_le_6']} wt_hist={v['witness_wt_hist']}")

    print("\n=== [L2] Frobenius-Orbit & Multiplicative-Progression Codes in F_{7^9} & F_{7^{11}} ===")
    l2 = family2_frobenius_and_gf_orbits()
    print("  F49 H_5 calibration:", l2["calibration_F49_H5_frobenius_2_2_1"])
    print("  F_{7^9} [23,14]_7:", l2["F_7_9_n23_r9"]["frobenius_9_9_3_2"], l2["F_7_9_n23_r9"]["multiplicative_progressions_23"])
    print("  F_{7^{11}} [28,17]_7:", l2["F_7_11_n28_r11"]["multiplicative_progressions_28"])

    print("\n=== [L3] Maximal-Curve AG Goppa Codes over F_7 & F_{49} Trace-GRS Codes ===")
    l3 = family3_ag_goppa_and_trace_grs()
    print("  AG [23,14]_7:", l3["AG_quartic_23_14"])
    print("  AG [28,17]_7:", l3["AG_curve_28_17"])
    print("  F49 Trace-GRS:", l3["F49_trace_GRS_BCH"])

    print("\n=== [L4] Circulant Double-Basis Bridge (r=5,7,9,11) ===")
    l4 = family4_circulant_double_basis_bridge()
    for k, v in l4.items():
        print(f"  {k}: {v}")

    out = {
        "L1_constacyclic_classification": l1,
        "L2_frobenius_and_gf_orbits": l2,
        "L3_ag_goppa_and_trace_grs": l3,
        "L4_circulant_double_basis_bridge": l4,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d8_algebraic_existence.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
