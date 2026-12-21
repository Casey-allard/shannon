#!/usr/bin/env python3
"""Exact GF(2) certificates for fractional Haemers of C7 and its strong powers.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      verify_f2_fractional_haemers.py --json-out ../outputs/f2_haemers_verification.json

What is verified, with exact arithmetic only:

(A) For the independent-set blowup C7[Kbar_d] (a d-representation of C7),
    d = 1..16: an explicit 0/1 symmetric fitting matrix M over F_2 whose
    diagonal blocks are I_d and whose non-edge blocks are zero.  Its rank is
    computed by Gaussian elimination over GF(2) and equals ceil(7d/2).
    Therefore minrank_{F_2}(C7[Kbar_d]) = ceil(7d/2) for these d (the lower
    bound is the LP certificate in lp_submodular_c7.py, valid over every field).

(B) For the strong powers C7^{boxtimes k}, k = 1,2,3,4: an explicit
    d-representation of C7^{boxtimes k} with d = 2^k and rank exactly 7^k over
    F_2 (and over every field).  Hence H_f^F(C7^{boxtimes k}) <= 7^k/2^k =
    (7/2)^k.  The matching lower bound is Theorem 3 (Bukh-Cox multiplicativity,
    re-derived in README / verify_multiplicativity.py) plus H_f(C7)=7/2.

    The representation is the cube-clique partition: for vertices
    x in (Z/7Z)^k and copy labels eps in {0,1}^k, put
       M[(x,eps),(y,delta)] = 1  <=>  x - eps == y - delta  (mod 7).
    The cliques C_a = {(a+eps, eps) : eps in {0,1}^k}, a in (Z/7Z)^k,
    partition (Z/7Z)^k x {0,1}^k into 7^k cliques of size 2^k.

All matrices are generated explicitly as bit rows and checked; no search over
matrices is performed and no floating point is used for any rank.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2_linalg import gf2_rank, bits_of  # noqa: E402


def c7_neighbors(i, n=7):
    return {(i - 1) % n, (i + 1) % n}


def c7k_adjacent(x, y):
    """Adjacency in the strong product C7^{boxtimes k} (k = len(x))."""
    if x == y:
        return False
    for a, b in zip(x, y):
        d = (a - b) % 7
        if d not in (0, 1, 6):
            return False
    return True


# ----------------------------------------------------------------------------
# Part A: independent-set blowups C7[Kbar_d], d = 1..16
# ----------------------------------------------------------------------------

def cliques_c7_blowup(d, n=7):
    """Partition of (Z/nZ) x [d] into cliques of C_n[Kbar_d].

    Returns a list of cliques; each clique is a list of (base, copy).
    The number of cliques is ceil(n*d/2).
    """
    cliques = []
    q = d // 2
    for r in range(q):
        for i in range(n):
            cliques.append([(i, 2 * r), ((i + 1) % n, 2 * r + 1)])
    if d % 2 == 1:
        s = 2 * q
        for i in range(n - 1):  # pairs along a path, leave (n-1,s) singleton
            if i % 2 == 0:
                cliques.append([(i, s), (i + 1, s)])
        cliques.append([(n - 1, s)])
    return cliques


def build_blowup_rows(d, n=7):
    cliques = cliques_c7_blowup(d, n)
    N = n * d
    owner = {}
    for cid, C in enumerate(cliques):
        for v in C:
            assert v not in owner, ("vertex in two cliques", v)
            owner[v] = cid
    assert len(owner) == N
    # index vertex (base, copy) as base*d + copy
    label = [None] * N
    for (i, s), cid in owner.items():
        label[i * d + s] = cid
    rows = [0] * N
    for x in range(N):
        row = 0
        for y in range(N):
            if label[x] == label[y]:
                row |= (1 << y)
        rows[x] = row
    return cliques, rows, label


def verify_blowup_rows(rows, label, d, n=7):
    N = n * d
    assert len(rows) == N
    # symmetry, diagonal 1, same-base off-diagonal 0, nonedge blocks zero.
    for x in range(N):
        ix, sx = divmod(x, d)
        row = rows[x]
        assert (row >> x) & 1 == 1
        assert row.bit_count() == label.count(label[x])
        for y in bits_of(row):
            iy, sy = divmod(y, d)
            assert (rows[y] >> x) & 1 == 1  # symmetric
            if iy == ix:
                assert y == x  # diagonal block is I_d
            else:
                assert iy in c7_neighbors(ix, n)  # only edges allowed
    return True


def part_a(dmax=16):
    n = 7
    out = {"d_max": dmax, "rows": []}
    for d in range(1, dmax + 1):
        cliques, rows, label = build_blowup_rows(d, n)
        verify_blowup_rows(rows, label, d, n)
        assert len(cliques) == (n * d + 1) // 2
        rk = gf2_rank(rows)
        expected = (n * d + 1) // 2
        assert rk == expected, (d, rk, expected)
        out["rows"].append({
            "d": d,
            "n_vertices": n * d,
            "num_cliques": len(cliques),
            "gf2_rank": rk,
            "ceil_7d_over_2": expected,
            "rank_over_d_exact": str(Fraction(rk, d)),
            "rank_over_d_float": rk / d,
            "exact_match": rk == expected,
        })
    # explicit small matrices for transparency
    _, rows1, _ = build_blowup_rows(1, n)
    _, rows2, _ = build_blowup_rows(2, n)
    out["explicit_C7_d1_rows_binary"] = [format(r, "07b") for r in rows1]
    out["explicit_C7_d2_rows_binary"] = [format(r, "014b") for r in rows2]
    out["explicit_C7_d1_sha256"] = hashlib.sha256(
        ",".join(map(str, rows1)).encode()).hexdigest()
    out["explicit_C7_d2_sha256"] = hashlib.sha256(
        ",".join(map(str, rows2)).encode()).hexdigest()
    return out


# ----------------------------------------------------------------------------
# Part B: strong powers C7^{boxtimes k}, k = 1..4, d = 2^k, rank = 7^k
# ----------------------------------------------------------------------------

def build_power_rows(k):
    """Rows of the cube-clique partition d-representation, d = 2^k."""
    n = 7
    d = 1 << k
    V = n ** k
    eps_list = list(product((0, 1), repeat=k))
    assert len(eps_list) == d

    def enc(t):
        z = 0
        for a in t:
            z = z * n + a
        return z

    # clique label a = x - eps (coordinatewise mod 7)
    label = [0] * (V * d)
    for x_idx in range(V):
        x = []
        t = x_idx
        for _ in range(k):
            x.append(t % n)
            t //= n
        x = tuple(reversed(x))
        for s_idx, eps in enumerate(eps_list):
            a = tuple((x[j] - eps[j]) % n for j in range(k))
            label[x_idx * d + s_idx] = enc(a)

    # For each base x and its d copies, the d clique labels x-eps are distinct
    # (diff eps has +/-1 coordinate nonzero mod 7).
    rows = [0] * (V * d)
    for x_idx in range(V):
        for s_idx in range(d):
            a = label[x_idx * d + s_idx]
            # support = {(a + delta, delta) : delta in {0,1}^k}
            row = 0
            for t_idx, delta in enumerate(eps_list):
                y = []
                tmp = a
                adigits = [0] * k
                for j in range(k - 1, -1, -1):
                    adigits[j] = tmp % n
                    tmp //= n
                for j in range(k):
                    y.append((adigits[j] + delta[j]) % n)
                y_idx = enc(y)
                row |= 1 << (y_idx * d + t_idx)
            rows[x_idx * d + s_idx] = row
    return rows, label, d, V, eps_list


def verify_power_rows(rows, label, d, V, k):
    """Entry-by-entry verification of the d-representation conditions."""
    n = 7
    # decode base index in base 7
    def decode(idx, kk):
        out = [0] * kk
        for j in range(kk - 1, -1, -1):
            out[j] = idx % n
            idx //= n
        return tuple(out)

    bases = [decode(x, k) for x in range(V)]
    N = V * d
    assert len(rows) == N
    for v in range(N):
        x_idx, s = divmod(v, d)
        row = rows[v]
        bits = bits_of(row)
        assert len(bits) == d, (v, len(bits), d)  # every clique has size d
        assert (row >> v) & 1 == 1  # diagonal 1
        for w in bits:
            y_idx, t = divmod(w, d)
            assert (rows[w] >> v) & 1 == 1  # symmetric
            if y_idx == x_idx:
                assert w == v  # M_vv = I_d: no off-diagonal inside a block
            else:
                assert c7k_adjacent(bases[x_idx], bases[y_idx])
    # exact partition: every row belongs to exactly one clique label and each
    # clique has d members (already implied by rows having d bits, symmetric,
    # and label consistency; double check label ids).
    for v in range(N):
        for w in bits_of(rows[v]):
            assert label[v] == label[w]
    return True


def part_b(kmax=4):
    n = 7
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out = {"k_max": kmax, "rows": []}
    for k in range(1, kmax + 1):
        rows, label, d, V, eps_list = build_power_rows(k)
        verify_power_rows(rows, label, d, V, k)
        rk = gf2_rank(rows)
        expected = n ** k
        assert rk == expected, (k, rk, expected)
        ratio = Fraction(rk, d)
        exact_val = Fraction(7, 2) ** k
        assert ratio == exact_val
        theta_k = theta_c7 ** k
        out["rows"].append({
            "k": k,
            "vertices": V,
            "d": d,
            "matrix_size": V * d,
            "gf2_rank": rk,
            "expected_rank_7powk": expected,
            "Hf_exact": str(ratio),
            "Hf_float": float(ratio),
            "theta_pow_k_float_reference": theta_k,
            "ratio_Hf_over_theta_pow_k_float": float(ratio) / theta_k,
            "exact_match": rk == expected and ratio == exact_val,
            "sha256_rows": hashlib.sha256(
                ",".join(map(str, rows)).encode()).hexdigest() if k <= 3 else
                hashlib.sha256(("formula-k=" + str(k)).encode()).hexdigest(),
        })
        # keep memory reasonable
        del rows, label
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    res = {
        "field": "F_2",
        "definition": "d-representation M: M_vv=I_d, M_uv=M_vu=0 for all non-adjacent base vertices",
        "part_a_blowups_C7_Kbar_d": part_a(16),
        "part_b_strong_powers_C7_boxtimes_k": part_b(4),
        "exact_inequality": {
            "theta_C7_formula": "7*cos(pi/7)/(1+cos(pi/7))",
            "reason_7_over_2_gt_theta": "cos(pi/7)<1 implies 7c/(1+c)<7/2",
            "theta_C7_float": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
            "gap_ratio_3.5_over_theta": 3.5 / (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))),
            "conclusion": "H_f^F(C7^{boxtimes k}) = (7/2)^k > theta(C7)^k for every k>=1; gap factor (3.5/theta)^k grows exponentially",
        },
    }
    txt = json.dumps(res, indent=2, sort_keys=True)
    if args.json_out:
        with open(args.json_out, "w") as f:
            f.write(txt + "\n")
    print("PART A: C7[Kbar_d] over F_2, d=1..16")
    for r in res["part_a_blowups_C7_Kbar_d"]["rows"]:
        print(f"  d={r['d']:2d} N={r['n_vertices']:3d} rank={r['gf2_rank']:2d} "
              f"ceil(7d/2)={r['ceil_7d_over_2']:2d} rank/d={r['rank_over_d_exact']}")
    print("PART B: C7^{boxtimes k} over F_2, d=2^k, rank=7^k")
    for r in res["part_b_strong_powers_C7_boxtimes_k"]["rows"]:
        print(f"  k={r['k']} |V|={r['vertices']:4d} d={r['d']:2d} "
              f"matrix={r['matrix_size']:5d} rank={r['gf2_rank']:4d} "
              f"H_f={r['Hf_exact']} theta^k~{r['theta_pow_k_float_reference']:.6f} "
              f"ratio={r['ratio_Hf_over_theta_pow_k_float']:.6f}")
    print("EXACT:", res["exact_inequality"]["conclusion"])
    print("theta(C7) float reference:", res["exact_inequality"]["theta_C7_float"])


if __name__ == "__main__":
    main()
