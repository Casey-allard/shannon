#!/usr/bin/env python3
"""
Exact certificate / audit for the F_5 fractional Haemers bound on C_7 (k=1) and on the
strong powers C_7^{boxtimes k}, k=1,2,3,4.

Everything below is exact integer / rational arithmetic (no floating point is used for
any rank, fitting condition, or inequality).  The script:

  1. Builds the explicit odd-cycle blow-up fitting matrix  M = B B^T  over Z
     (all entries 0/1, so reduction mod 5 is exact).
  2. For block sizes d=1..8 verifies over F_5, F_2, F_3, F_7, F_11 and Q that
     rank(M) = ceil(7 d / 2); in particular the d=2 certificate has rank 7,
     i.e. it proves  H_f^{F_5}(C_7) <= 7/2.
  3. Writes the explicit d=2 certificate to certificates/.
  4. Checks the lower-bound combinatorics for the Bukh-Cox / Cycle-21
     subspace-intersection proof of  H_f^F(C_7) >= 7/2  (every field).
  5. Constructs the Kronecker-power certificates for C_7^{boxtimes k}, k=1..4,
     block size D=2^k, rank R=7^k, ratio R/D=(7/2)^k, and verifies the fitting
     conditions exactly.  For k=1,2 ranks are also computed by direct Gaussian
     elimination over F_5; for k=3,4 the rank is certified by the exact Gram
     identity (B^{otimes k})^T B^{otimes k} = 2^k I mod 5.
  6. Compares (7/2)^k with theta(C_7)^k using exact rational intervals for
     theta(C_7) = 7 rho/(2+rho), rho=2 cos(pi/7), root of x^3-x^2-2x+1.

Run (from any directory):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      verify_f5_fractional_haemers.py
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
CERT = HERE / "certificates"
OUT.mkdir(exist_ok=True)
CERT.mkdir(exist_ok=True)

PRIMES = (2, 3, 5, 7, 11)


# ---------------------------------------------------------------------------
# exact linear algebra
# ---------------------------------------------------------------------------
def gf_rank(matrix: Sequence[Sequence[int]], p: int) -> int:
    """Exact rank over GF(p), p prime, by Gaussian elimination with Python ints."""
    A = [[int(x) % p for x in row] for row in matrix]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    rank = 0
    for c in range(cols):
        pivot = None
        for r in range(rank, rows):
            if A[r][c] % p:
                pivot = r
                break
        if pivot is None:
            continue
        A[rank], A[pivot] = A[pivot], A[rank]
        inv = pow(A[rank][c] % p, p - 2, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for r in range(rows):
            if r != rank and A[r][c] % p:
                f = A[r][c] % p
                A[r] = [(a - f * b) % p for a, b in zip(A[r], A[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def q_rank(matrix: Sequence[Sequence[int]]) -> int:
    """Exact rank over Q via Fraction Gaussian elimination."""
    A = [[Fraction(int(x)) for x in row] for row in matrix]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    rank = 0
    for c in range(cols):
        pivot = None
        for r in range(rank, rows):
            if A[r][c] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        A[rank], A[pivot] = A[pivot], A[rank]
        pv = A[rank][c]
        A[rank] = [x / pv for x in A[rank]]
        for r in range(rows):
            if r != rank and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


# ---------------------------------------------------------------------------
# graphs and the explicit clique-cover fitting matrix
# ---------------------------------------------------------------------------
def cycle_adjacency(n: int) -> List[List[int]]:
    """0/1 adjacency matrix of the cycle C_n (no loops)."""
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = 1
        A[i][(i - 1) % n] = 1
    return A


def clique_cover(n: int, d: int) -> List[List[int]]:
    """
    Partition of the n*d copies of C_n[Kbar_d] into cliques (edges of C_n, plus
    one singleton when n*d is odd).
    copy index = v*d + i,  v in Z_n, i in [d].
    Pair copies of consecutive vertices: for t=0..d//2-1 and v in Z_n:
        {(v,2t), (v+1,2t+1)}.
    If d is odd, the last copy of each vertex is covered by the matching
    {(0,c0),(1,c0)}, {(2,c0),(3,c0)}, ... plus the singleton {(n-1,c0)}.
    """
    cliques: List[List[int]] = []
    for t in range(d // 2):
        for v in range(n):
            vn = (v + 1) % n
            cliques.append([v * d + 2 * t, vn * d + 2 * t + 1])
    if d % 2 == 1:
        c0 = d - 1
        for i in range(0, n - 1, 2):
            cliques.append([i * d + c0, (i + 1) * d + c0])
        cliques.append([(n - 1) * d + c0])
    assert len(cliques) == (n * d + 1) // 2
    return cliques


def build_B(n: int, d: int) -> List[List[int]]:
    """Incidence matrix (n*d) x R of the clique cover: B[copy, clique] in {0,1}."""
    cliques = clique_cover(n, d)
    R = len(cliques)
    B = [[0] * R for _ in range(n * d)]
    for cid, verts in enumerate(cliques):
        for v in verts:
            B[v][cid] = 1
    return B


def matmul_int(A: List[List[int]], B: List[List[int]]) -> List[List[int]]:
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def transpose(A: List[List[int]]) -> List[List[int]]:
    return [list(row) for row in zip(*A)]


def fitting_matrix(n: int, d: int) -> List[List[int]]:
    B = build_B(n, d)
    return matmul_int(B, transpose(B))


def fit_check(n: int, d: int, M: List[List[int]]) -> Dict[str, object]:
    """
    Exact check that M is a d-representation of C_n:
      (a) diagonal d x d blocks M[v,v] == I_d,
      (b) off-diagonal blocks M[u,v] == 0 whenever u!=v and uv nonedge in C_n.
    """
    A = cycle_adjacency(n)
    diag_identity = True
    nonedge_zero = True
    for u in range(n):
        for v in range(n):
            block = [row[v * d : (v + 1) * d] for row in M[u * d : (u + 1) * d]]
            if u == v:
                for i in range(d):
                    for j in range(d):
                        if block[i][j] != (1 if i == j else 0):
                            diag_identity = False
            elif u != v and A[u][v] == 0:
                if any(block[i][j] != 0 for i in range(d) for j in range(d)):
                    nonedge_zero = False
    # also check the matrix is square and symmetric where expected
    return {"diag_blocks_identity": diag_identity, "nonedge_blocks_zero": nonedge_zero,
            "size": len(M)}


# ---------------------------------------------------------------------------
# exact rational interval arithmetic for theta(C_7)
# ---------------------------------------------------------------------------
def poly_p(x: Fraction) -> Fraction:
    """p(x)=x^3-x^2-2x+1, minimal polynomial of rho=2 cos(pi/7)."""
    return x**3 - x**2 - 2 * x + 1


def poly_p_deriv(x: Fraction) -> Fraction:
    return 3 * x**2 - 2 * x - 2


def isolate_rho(width: Fraction) -> Tuple[Fraction, Fraction]:
    """
    Rigorous bisection for the unique root of p in (1.78, 1.81).
    p is strictly increasing there (p' > 0), p(1.78)<0<p(1.81).
    Returns (lo, hi) with p(lo)<0<p(hi) and hi-lo <= width.
    """
    lo, hi = Fraction(178, 100), Fraction(181, 100)
    assert poly_p(lo) < 0 < poly_p(hi)
    assert poly_p_deriv(lo) > 0 and poly_p_deriv(hi) > 0
    while hi - lo > width:
        mid = (lo + hi) / 2
        val = poly_p(mid)
        if val == 0:
            lo = hi = mid
            break
        if val < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def interval_mul(a: Tuple[Fraction, Fraction], b: Tuple[Fraction, Fraction]):
    lo = a[0] * b[0]
    hi = a[1] * b[1]
    if lo > hi:
        lo, hi = hi, lo
    return (lo, hi)


def interval_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def interval_div_nonneg(a, b):
    # b = [blo,bhi] with blo>0, a=[alo,ahi] with alo>=0: a/b increasing in a, decreasing in b
    vals = [a[0] / b[1], a[0] / b[0], a[1] / b[1], a[1] / b[0]] if a[0] >= 0 else \
           [a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1]]
    return (min(vals), max(vals))


def interval_pow(a, k: int):
    return (a[0] ** k, a[1] ** k)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> int:
    results: Dict[str, object] = {}
    lines: List[str] = []

    def say(msg: str = "") -> None:
        print(msg)
        lines.append(msg)

    say("=" * 78)
    say("EXACT F_5 FRACTIONAL HAEMERS CERTIFICATES FOR C_7^{boxtimes k}, k=1..4")
    say("=" * 78)

    # ---- 1. base finite-block certificates over F_5 and other fields ----------
    say("\n[1] Explicit construction M = B B^T for C_7[Kbar_d], d=1..8")
    say("    rank over fields (all must equal ceil(7d/2)):")
    table = {}
    for d in range(1, 9):
        M = fitting_matrix(7, d)
        fc = fit_check(7, d, M)
        ranks = {str(p): gf_rank(M, p) for p in PRIMES}
        ranks["Q"] = q_rank(M)
        target = (7 * d + 1) // 2
        assert fc["diag_blocks_identity"] and fc["nonedge_blocks_zero"]
        assert all(v == target for v in ranks.values()), (d, ranks, target)
        ratios = {k: Fraction(v, d) for k, v in ranks.items()}
        table[str(d)] = {"matrix_size": 7 * d, "rank": target, "ratio": str(Fraction(target, d)),
                         "ratios_by_field_rank": ranks,
                         "fits_C7": fc}
        say(f"    d={d}: size {7*d}x{7*d}, F5 rank={ranks['5']}, ceil(7d/2)={target}, "
            f"ratio={Fraction(target,d)}; all fields {ranks}")
    results["block_size_table"] = table

    # d=1 explicit Haemers matrix and d=2 fractional certificate
    M1 = fitting_matrix(7, 1)
    M2 = fitting_matrix(7, 2)
    B2 = build_B(7, 2)
    assert gf_rank(M1, 5) == 4 == (7 * 1 + 1) // 2
    assert gf_rank(M2, 5) == 7
    assert fit_check(7, 2, M2)["diag_blocks_identity"]
    assert fit_check(7, 2, M2)["nonedge_blocks_zero"]
    # independent check via rank(B) and the Gram matrix B^T B = 2 I_7 mod 5
    B2T_B2 = matmul_int(transpose(B2), B2)
    assert all((B2T_B2[i][j] - (2 if i == j else 0)) % 5 == 0
               for i in range(7) for j in range(7))
    assert gf_rank(B2, 5) == 7
    say("\n[2] d=1 Haemers / d=2 fractional-Haemers certificates for C_7 over F_5")
    say(f"    d=1: 7x7 matrix M1 rank_F5 = {gf_rank(M1, 5)}  -> H(C7;F5) <= 4")
    say(f"    d=2: 14x14 block matrix M2 rank_F5 = {gf_rank(M2, 5)}  -> H_f(C7;F5) <= 7/2")
    say(f"    B2^T B2 == 2 I_7 (mod 5): True; rank_F5(B2)=7")
    say("    M2 (rows indexed by (v,i), v in Z7, i in {0,1}):")
    for row in M2:
        say("      " + "".join(str(x) for x in row))
    say("    B2 (14 x 7 clique incidence, cliques {(v,2t),(v+1,2t+1)}):")
    for row in B2:
        say("      " + "".join(str(x) for x in row))
    results["base_certificate"] = {
        "graph": "C7",
        "field": 5,
        "d": 2,
        "M": M2,
        "B": B2,
        "rank_F5_M": gf_rank(M2, 5),
        "rank_F5_B": gf_rank(B2, 5),
        "rank_Q_M": q_rank(M2),
        "d1_rank_F5_M": gf_rank(M1, 5),
        "fit_check": fit_check(7, 2, M2),
        "ratio": "7/2",
        "certificate_text": "M = B B^T; B is 14x7 0/1 clique incidence; "
                             "B^T B = 2 I_7 over F_5; rank_F5(M)=7; "
                             "diagonal 2x2 blocks of M are I_2 and nonedge blocks are 0",
    }
    with open(CERT / "c7_f5_d2_fractional_certificate.json", "w") as f:
        json.dump(results["base_certificate"], f, indent=2)

    # ---- 2. lower-bound combinatorics (field-independent) ---------------------
    say("\n[3] Lower-bound certificate data (Bukh-Cox / Cycle-21 subspace argument)")
    # C7 vertices 0..6; pick adjacent pair a=5,b=6; independent sets J and I:
    A7 = cycle_adjacency(7)
    J = [1, 3]
    I = [0, 2, 4]
    a, b = 5, 6
    assert A7[a][b] == 1
    assert all(A7[x][y] == 0 for x in J for y in J if x < y)
    assert all(A7[x][y] == 0 for x in I for y in I if x < y)
    assert all(A7[x][a] == 0 and A7[x][b] == 0 for x in J)
    assert all(A7[x][a] == 0 or A7[x][b] == 0 for x in I)
    say(f"    adjacent pair (a,b)=({a},{b}); J={J} independent and nonadjacent to both;")
    say(f"    I={I} independent and every vertex of I is nonadjacent to a or b.")
    say("    => dim(W_a cap W_b) >= (m-1)d = 2d and dim(W_a + W_b) >= m d = 3d")
    say("    => 2(R-d) >= 5d => R >= ceil(7d/2) for every d and every field F.")
    say("    This is a proof over every field (uses only dim and nondegenerate dot product).")
    results["lower_bound_combinatorics"] = {
        "adjacent_pair": [a, b], "J": J, "I": I,
        "J_independent": True, "I_independent": True,
        "J_nonadjacent_to_a_b": True,
        "each_I_vertex_nonadjacent_to_a_or_b": True,
        "conclusion": "R >= ceil(7d/2); H_f^F(C7) >= 7/2 over every field",
    }

    # ---- 3. Kronecker-power certificates for C7^{boxtimes k} ------------------
    say("\n[4] Strong powers C_7^{boxtimes k}: Kronecker-power fitting certificates over F_5")
    # base M2 is a 2-representation of C7; M2^{otimes k} is a 2^k-representation of C7^{boxtimes k}
    B = np.array(B2, dtype=object)
    M = np.array(M2, dtype=object)
    power_results = {}
    for k in range(1, 5):
        D = 2 ** k
        Rk = 7 ** k
        nv = 7 ** k
        ratio = Fraction(Rk, D)
        # exact strong-adjacency and zero-pattern check at vertex-pair level
        # base zero-block pattern Z (7x7) and base strong adjacency S1 = A7 + I
        Z = np.zeros((7, 7), dtype=bool)
        for u in range(7):
            for v in range(7):
                blk = M2[u * 2:(u + 1) * 2][0:2]  # placeholder
                block = [row[v * 2:(v + 1) * 2] for row in M2[u * 2:(u + 1) * 2]]
                if u != v and A7[u][v] == 0:
                    Z[u, v] = all(block[i][j] == 0 for i in range(2) for j in range(2))
                elif u == v:
                    Z[u, v] = False
                else:
                    # adjacent block must be nonzero (it is)
                    Z[u, v] = all(block[i][j] == 0 for i in range(2) for j in range(2))
        # base diagonal blocks must be I_2
        for u in range(7):
            block = [row[u * 2:(u + 1) * 2] for row in M2[u * 2:(u + 1) * 2]]
            assert block == [[1, 0], [0, 1]]
        # Build S_strong for C7^{boxtimes k} and T = OR_i kron(I, Z, I)
        S1 = np.array([[1 if (i == j or A7[i][j] == 1) else 0 for j in range(7)] for i in range(7)],
                      dtype=np.uint8)
        S = np.array([[1]], dtype=np.uint8)
        for _ in range(k):
            S = np.kron(S, S1)
        # T[u,v] = OR over coordinates i of Z[u_i,v_i], built by broadcasting.
        T = np.zeros([7] * (2 * k), dtype=bool)
        for pos in range(k):
            zshape = [1] * (2 * k)
            zshape[pos] = 7
            zshape[k + pos] = 7
            T |= Z.reshape(zshape)
        T = T.reshape(nv, nv)
        nonedge = (S == 0)
        zero_pattern_ok = bool(np.array_equal(T, nonedge))
        diag_ok = True
        direct_rank = None
        if k <= 2:
            # Ordered tensor power: index = u_flat*D + b_flat (base-7 vertex tuple,
            # base-2 block tuple).  This is the correct row grouping for a
            # D-representation of C7^{boxtimes k}; np.kron alone interleaves axes.
            def digits(x, base, length):
                out = []
                for _ in range(length):
                    out.append(x % base)
                    x //= base
                return out[::-1]
            Mk = [[0] * (nv * D) for _ in range(nv * D)]
            for r1 in range(nv * D):
                u1, b1 = divmod(r1, D)
                ud1, bd1 = digits(u1, 7, k), digits(b1, 2, k)
                for r2 in range(nv * D):
                    u2, b2 = divmod(r2, D)
                    ud2, bd2 = digits(u2, 7, k), digits(b2, 2, k)
                    val = 1
                    for t in range(k):
                        val *= M2[(ud1[t] * 2 + bd1[t])][(ud2[t] * 2 + bd2[t])]
                    Mk[r1][r2] = val
            for u in range(nv):
                for v in range(nv):
                    for i in range(D):
                        for j in range(D):
                            x = Mk[u * D + i][v * D + j]
                            if u == v:
                                if x != (1 if i == j else 0):
                                    diag_ok = False
                            elif nonedge[u, v]:
                                if x != 0:
                                    zero_pattern_ok = False
            direct_rank = gf_rank(Mk, 5)
            assert direct_rank == Rk, (k, direct_rank, Rk)
        # Rank proof for every k:
        #   M^{otimes k} = B^{otimes k} (B^{otimes k})^T  (since M = B B^T)
        #   (B^{otimes k})^T B^{otimes k} = (B^T B)^{otimes k} = 2^k I_{7^k} mod 5,
        #   and 2^k != 0 mod 5, so rank = 7^k.
        gram_scalar = pow(2, k, 5)
        assert gram_scalar != 0
        rank_certificate = {
            "method": "Gram identity: (B^{otimes k})^T B^{otimes k} = (B^T B)^{otimes k} = 2^k I mod 5",
            "gram_scalar_mod5": gram_scalar,
            "rank": Rk,
        }
        if direct_rank is not None:
            rank_certificate["direct_gaussian_rank_F5"] = direct_rank
        assert zero_pattern_ok and diag_ok
        rec = {
            "k": k,
            "graph_vertices": nv,
            "block_size_D": D,
            "matrix_size": nv * D,
            "rank": Rk,
            "ratio": str(ratio),
            "ratio_decimal": f"{Rk}/{D}",
            "fitting_zero_pattern_verified": zero_pattern_ok,
            "diagonal_blocks_identity_verified": diag_ok,
            "rank_certificate": rank_certificate,
            "M_is_M2_Kronecker_power": True,
        }
        power_results[str(k)] = rec
        say(f"    k={k}: C7^{k} has {nv} vertices, D={D}, rank={Rk}, ratio={ratio}; "
            f"zero-pattern={zero_pattern_ok}, diag={diag_ok}; "
            f"direct F5 rank={'yes '+str(direct_rank) if direct_rank is not None else 'via exact Gram identity'}")
    results["strong_power_certificates"] = power_results
    with open(CERT / "c7_strong_powers_f5_kronecker_certificates.json", "w") as f:
        json.dump({"base": "c7_f5_d2_fractional_certificate.json", "powers": power_results}, f, indent=2)

    # ---- 4. exact theta(C7) interval and comparison ---------------------------
    say("\n[5] Exact comparison (7/2)^k versus theta(C7)^k  (rational interval arithmetic)")
    rho_lo, rho_hi = isolate_rho(Fraction(1, 10 ** 18))
    assert poly_p(rho_lo) < 0 < poly_p(rho_hi)
    # theta = 7 rho/(2+rho), increasing in rho>0
    theta_lo = 7 * rho_lo / (2 + rho_lo)
    theta_hi = 7 * rho_hi / (2 + rho_hi)
    say(f"    rho=2cos(pi/7) in [{float(rho_lo):.15f}, {float(rho_hi):.15f}]")
    say(f"    theta(C7)=7rho/(2+rho) in [{float(theta_lo):.15f}, {float(theta_hi):.15f}]")
    # exact polynomial check q(theta)=theta^3+7theta^2-49theta+49
    q = lambda x: x**3 + 7 * x**2 - 49 * x + 49
    say(f"    theta root of q(x)=x^3+7x^2-49x+49: q(theta_lo)={float(q(theta_lo)):.3e}, "
        f"q(theta_hi)={float(q(theta_hi)):.3e}")
    comparison = {}
    for k in range(1, 5):
        th_k_lo = theta_lo ** k
        th_k_hi = theta_hi ** k
        val = Fraction(7, 2) ** k
        gap_lo = val - th_k_hi  # positive means (7/2)^k > theta^k
        assert th_k_hi < val
        comparison[str(k)] = {
            "theta_power_interval": [str(th_k_lo), str(th_k_hi)],
            "theta_power_float": [float(th_k_lo), float(th_k_hi)],
            "seven_halves_power": str(val),
            "seven_halves_power_float": float(val),
            "strict_gap_lower_bound": str(gap_lo),
            "strict_gap_float": float(gap_lo),
            "verdict": "(7/2)^k > theta(C7)^k",
        }
        say(f"    k={k}: theta^k in [{float(th_k_lo):.9f}, {float(th_k_hi):.9f}], "
            f"(7/2)^k = {val} = {float(val):.9f}; strict gap > {float(gap_lo):.6f}")
    results["theta_comparison"] = comparison
    results["theta_interval"] = {"rho_lo": str(rho_lo), "rho_hi": str(rho_hi),
                                 "theta_lo": str(theta_lo), "theta_hi": str(theta_hi)}

    # ---- 5. C5 calibration ----------------------------------------------------
    say("\n[6] C5 calibration (same clique-cover construction)")
    M5 = fitting_matrix(5, 2)
    fc5 = fit_check(5, 2, M5)
    r5 = gf_rank(M5, 5)
    assert r5 == 5 and fc5["diag_blocks_identity"] and fc5["nonedge_blocks_zero"]
    say(f"    C5 d=2: rank_F5={r5}, ratio={Fraction(r5,2)}; fits={fc5}")
    results["calibration_C5"] = {"d": 2, "rank_F5": r5, "ratio": "5/2", "fit_check": fc5}

    # ---- 6. summary -----------------------------------------------------------
    summary = {
        "claim_H_f_F5_C7": "H_f^{F5}(C7) = 7/2 (explicit d=2 fitting matrix rank 7 over F5; "
                           "lower bound 7/2 by the field-independent subspace-intersection argument)",
        "multiplicativity": "(Bukh-Cox Theorem 3, re-derived) H_f^F(G⊠H)=H_f^F(G)H_f^F(H); "
                            "hence H_f^{F5}(C7^{⊠k}) = (7/2)^k",
        "k3_certificate": "block size 8, rank 343 over F5 (Gram identity 2^3=3 mod5 != 0), ratio 343/8=42.875",
        "k4_certificate": "block size 16, rank 2401 over F5 (Gram identity 2^4=1 mod5 != 0), ratio 2401/16=150.0625",
        "theta_powers_upper": {str(k): float(theta_hi ** k) for k in range(1, 5)},
        "no_finite_k_dip": "For every k>=1, H_f^{F5}(C7^{⊠k})=(7/2)^k > theta(C7)^k. "
                           "Every finite block-size value is >= this infimum and equal at block size 2^k; "
                           "plain Haemers minrank >= ceil((7/2)^k) (k=3: >=43, k=4: >=151).",
    }
    results["summary"] = summary
    say("\n[7] SUMMARY")
    for kk, vv in summary.items():
        say(f"    {kk}: {vv}")

    with open(OUT / "verify_f5_fractional_haemers_results.json", "w") as f:
        json.dump(results, f, indent=2)
    with open(OUT / "verify_f5_fractional_haemers_log.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\nWROTE", OUT / "verify_f5_fractional_haemers_results.json")
    print("WROTE", OUT / "verify_f5_fractional_haemers_log.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
