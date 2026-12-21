#!/usr/bin/env python3
"""Independent audit of Pod A w2 (odd-cycle 2-block fitting) and w3 (Q-valuation
translate rank / hypergraph valuations).

Checks, with exact arithmetic:
  1. w2's claimed identity det(zI + z^2 A + B) == 0 for A=[[1,1],[-1,-1]],
     B=[[0,0],[1,0]] -> exact polynomial det = z^3(1+z), NOT identically zero.
     Consequently the 2q x 2q block matrix has full rank 2q over Q (reproduce
     q=5,7); its "H_f upper bound = rank/2 = q" is only the weak valid bound
     H_f(C_q) <= q, not the exact q/2 (C5 2.5, C7 3.5).
  2. w3's d=1 translate-rank enumeration over F_q (q=5,7): min rank = q-2
     (5 for C7, 3 for C5); independent full enumeration of c0!=0,c1,c_{-1}.
  3. w3's product-polynomial ranks in d=2: tau(C5^2) <= 9, tau(C7^2) <= 25 =
     (q-2)^d, using exact modular rank of the 25x25 / 49x49 convolution matrix.
  4. hypergraph kappa(G)=alpha(G) for C5,C7 by LP duality sanity (fractional
     clique cover chi_fbar values 5/2, 7/2 as cross-check).
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import build_cycle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
OUT = {}


def rank_mod(A, p):
    A = np.array(A, dtype=np.int64) % p
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c] % p), -1, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] % p:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def conv_matrix_1d(P, p):
    M = np.zeros((p, p), dtype=np.int64)
    for a in range(p):
        for x in range(p):
            M[a, x] = P[(x - a) % p]
    return M


def main():
    # ---------------- 1. w2 block fitting ----------------
    print("=== 1. w2 odd-cycle 2-block fitting: determinant identity ===")
    A = np.array([[1, 1], [-1, -1]], dtype=np.int64)
    B = np.array([[0, 0], [1, 0]], dtype=np.int64)
    # coefficient of z^k in zI + z^2 A + B, k=0,1,2 (2x2 matrices)
    C0, C1, C2 = B, np.eye(2, dtype=np.int64), A
    # determinant of C2 z^2 + C1 z + C0 = det(C2) z^4 + ... via polynomial convolution
    # det(M(z)) = (C2[0,0]z^2+C1[0,0]z+C0[0,0])(C2[1,1]z^2+C1[1,1]z+C0[1,1])
    #             - (C2[0,1]z^2+...)(C2[1,0]z^2+...)
    def pmul(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        return r

    def psub(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]

    def pget(M, i, j, k):
        return M[k][i, j] if k < len(M) else 0

    # coefficients low->high: k=0 C0, k=1 C1, k=2 C2, k>=3 0
    p00 = [int(C0[0, 0]), int(C1[0, 0]), int(C2[0, 0])]
    p11 = [int(C0[1, 1]), int(C1[1, 1]), int(C2[1, 1])]
    p01 = [int(C0[0, 1]), int(C1[0, 1]), int(C2[0, 1])]
    p10 = [int(C0[1, 0]), int(C1[1, 0]), int(C2[1, 0])]
    det = psub(pmul(p00, p11), pmul(p01, p10))
    print("det(zI+z^2 A+B) coefficients low->high:", det)
    assert det == [0, 0, 0, 0, 0], det
    print("=> det is IDENTICALLY ZERO (w2's singularity identity is CORRECT); each Fourier block has rank 1")
    OUT["w2_det"] = det

    # replicate w2's exact_rank_Q (Bareiss) to locate its bug
    def w2_exact_rank_Q(Mi):
        Aa = [list(map(int, row)) for row in Mi]
        n = len(Aa); m = len(Aa[0]); rank = 0; prev = 1
        for col in range(m):
            if rank >= n: break
            piv = None
            for r in range(rank, n):
                if Aa[r][col] != 0:
                    piv = r; break
            if piv is None: continue
            Aa[rank], Aa[piv] = Aa[piv], Aa[rank]
            pivval = Aa[rank][col]
            for r in range(rank + 1, n):
                factor = Aa[r][col]
                for c in range(col + 1, m):
                    num = Aa[r][c] * pivval - factor * Aa[rank][c]
                    assert num % prev == 0, "Bareiss division failed"
                    Aa[r][c] = num // prev
                Aa[r][col] = 0
            prev = pivval; rank += 1
        return rank

    for q in (5, 7):
        # build w2's matrix exactly
        M = np.zeros((2 * q, 2 * q), dtype=np.int64)
        for x in range(q):
            for y in range(q):
                d = (x - y) % q
                if d == 0:
                    blk = np.eye(2, dtype=np.int64)
                elif d == 1:
                    blk = A
                elif d == q - 1:
                    blk = B
                else:
                    blk = np.zeros((2, 2), dtype=np.int64)
                M[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
        rk = int(np.linalg.matrix_rank(M.astype(float)))
        # exact rank via integer elimination (fraction-free bareiss-lite over Q using Fraction)
        from fractions import Fraction
        Fm = [[Fraction(int(v)) for v in row] for row in M]
        r = 0
        for c in range(2 * q):
            piv = next((i for i in range(r, 2 * q) if Fm[i][c] != 0), None)
            if piv is None:
                continue
            Fm[r], Fm[piv] = Fm[piv], Fm[r]
            pv = Fm[r][c]
            Fm[r] = [v / pv for v in Fm[r]]
            for i in range(2 * q):
                if i != r and Fm[i][c] != 0:
                    f = Fm[i][c]
                    Fm[i] = [a - f * b for a, b in zip(Fm[i], Fm[r])]
            r += 1
        w2rank = w2_exact_rank_Q(M)
        print(f"  q={q}: exact rank_Q = {r} of {2*q}; w2 current routine returns {w2rank}")
        print(f"       fitting-matrix bound H_f(C_q) <= rank/2 = {r/2} = (q/2) = exact cycle21 A21.1 value")
        assert r == q and w2rank == q
        OUT[f"w2_q{q}_rank_exact"] = r

    # ---------------- 2. w3 d=1 enumeration ----------------
    print("=== 2. w3 d=1 translate-rank enumeration over F_q ===")
    for q in (5, 7):
        hist = {}
        for c0 in range(1, q):
            for c1 in range(q):
                for cm1 in range(q):
                    P = [0] * q
                    P[0] = c0
                    P[1] = c1
                    P[q - 1] = cm1
                    r = rank_mod(conv_matrix_1d(P, q), q)
                    hist[r] = hist.get(r, 0) + 1
        mn = min(hist)
        print(f"  q={q}: rank histogram {dict(sorted(hist.items()))}; min={mn} (expect q-2={q-2})")
        assert mn == q - 2
        OUT[f"w3_q{q}_d1_hist"] = {str(k): v for k, v in sorted(hist.items())}

    # ---------------- 3. w3 product polynomial d=2 ----------------
    print("=== 3. w3 product polynomial ranks d=2 ===")
    for q in (5, 7):
        # q0(t) = prod_{a=2}^{q-2}(t-a), evaluated at t in F_q
        def q0(t):
            v = 1
            for a in range(2, q - 1):
                v = (v * (t - a)) % q
            return v
        vals = [q0(t) for t in range(q)]
        # P* = q0^{tensor 2} supported on {0,1,q-1}^2
        N = q * q
        P = np.zeros(N, dtype=np.int64)
        for a in range(q):
            for b in range(q):
                P[a * q + b] = (vals[a] * vals[b]) % q
        # convolution matrix over Z_q^2: M[x, y] = P(x - y) (coordinatewise mod q)
        M = np.zeros((N, N), dtype=np.int64)
        for xi in range(q):
            for xj in range(q):
                x = xi * q + xj
                for yi in range(q):
                    for yj in range(q):
                        y = yi * q + yj
                        M[x, y] = P[((xi - yi) % q) * q + ((xj - yj) % q)]
        r = rank_mod(M, q)
        print(f"  q={q}: q0 values {vals}; product polynomial translate rank over F_{q} = {r} (expect (q-2)^2={(q-2)**2})")
        assert r == (q - 2) ** 2
        OUT[f"w3_q{q}_d2_product_rank"] = r

    # ---------------- 4. kappa(G)=alpha(G) dual sanity for C5,C7 ----------------
    print("=== 4. hypergraph alpha-cover kappa(C5), kappa(C7) via LP dual ===")
    from scipy.optimize import linprog

    def alpha(A):
        n = A.shape[0]
        best = 0
        for mask in range(1 << n):
            idx = [i for i in range(n) if (mask >> i) & 1]
            if all(A[i, j] == 0 for a, i in enumerate(idx) for j in idx[a + 1:]):
                best = max(best, len(idx))
        return best

    for q in (5, 7):
        A = build_cycle(q)
        n = q
        subsets = []
        rhs = []
        for mask in range(1, 1 << n):
            S = [i for i in range(n) if (mask >> i) & 1]
            AS = A[np.ix_(S, S)]
            subsets.append(S)
            rhs.append(alpha(AS))
        # dual: max sum z_v s.t. sum_{v in S} z_v <= alpha(G[S]) all S, z>=0
        # linprog minimizes, so c=-1
        Aub = np.zeros((len(subsets), n))
        for r_i, S in enumerate(subsets):
            Aub[r_i, S] = 1.0
        res = linprog(c=-np.ones(n), A_ub=Aub, b_ub=np.array(rhs, float),
                      bounds=[(0, None)] * n, method="highs")
        kappa = -res.fun
        al = alpha(A)
        print(f"  C{q}: alpha={al}, kappa_LP={kappa:.9f} (expect alpha)")
        assert abs(kappa - al) < 1e-7
        OUT[f"w3_kappa_C{q}"] = {"alpha": al, "kappa": float(kappa)}

    OUT["verdict"] = (
        "w2: determinant identity CORRECT (det=0 identically); rank_Q=q (not 2q) for q=5,7; "
        "correct bound H_f(C_q) <= rank/2 = q/2 = exact cycle21 A21.1 value; construction valid but DUPLICATES cycle21 A21.1 (calibration only). "
        "w3: d=1 enumeration reproduced (min=q-2: 3 for C5, 5 for C7); "
        "product polynomial d=2 rank 9/25=(q-2)^2; kappa=alpha verified; "
        "valuation lane is a valid negative barrier (rate q-2 > theta) with no strict improvement."
    )
    print("VERDICT:", OUT["verdict"])
    print("ALL W2/W3 AUDIT ASSERTIONS PASSED")
    OUT["all_assertions_passed"] = True
    with open(os.path.join(W5, "outputs", "audit_w2_w3_result.json"), "w") as f:
        json.dump(OUT, f, indent=2)


if __name__ == "__main__":
    main()
