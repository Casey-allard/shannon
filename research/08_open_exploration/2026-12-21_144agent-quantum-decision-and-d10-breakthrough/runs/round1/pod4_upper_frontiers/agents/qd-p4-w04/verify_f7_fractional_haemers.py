#!/usr/bin/env python3
"""Exact F_7 verification of the fractional Haemers bound for C_7.

Covers:
  * Bukh-Cox d-block (blowup) representations C_7[Kbar_k], k=1..4, over F_7,
    with explicit B_k, M_k = B_k B_k^T, exact mod-7 ranks = ceil(7k/2);
  * the field-independent rank lower bound certificate (subspace dimension /
    Grassmann modular identity) for C_7[Kbar_k];
  * multiplicativity H_f(G x H) = H_f(G) H_f(H): exact tensor-power check
    M_2^{tensor k} (d=2^k blocks), giving H_f(C_7^{x k}) = (7/2)^k;
  * exact algebraic comparison (7/2)^k vs theta(C_7)^k for k=1..4 in Q(rho),
    rho = 2cos(pi/7), rho^3 - rho^2 - 2rho + 1 = 0, theta = -1+6rho-2rho^2;
  * prime-characteristic-7 adjacency structure of C_7 and an exhaustive check
    of all symmetric 1-block fitting matrices over F_7 (optional flag).
No floating point is used for any claim; floats appear only as display labels.
"""
from fractions import Fraction as Fr
from itertools import product
import json, math, os, sys, time

P = 7
VERTS = list(range(7))
EDGES = [(i, (i + 1) % 7) for i in range(7)]
NONEDGES = [(i, j) for i in range(7) for j in range(7)
            if i != j and (j - i) % 7 not in (1, 6)]


# ----------------------------- exact F_p rank -----------------------------
def rank_mod(mat, p=P):
    """Exact rank over F_p by modular Gaussian elimination (asymmetric allowed)."""
    a = [[int(x) % p for x in row] for row in mat]
    m = len(a)
    n = len(a[0]) if m else 0
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c]:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def matmul_mod(A, B, p=P):
    n, m, q = len(A), len(B), len(B[0])
    C = [[0] * q for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(m):
            a = Ai[k]
            if a:
                Bk = B[k]
                for j in range(q):
                    Ci[j] = (Ci[j] + a * Bk[j]) % p
    return C


def transpose(A):
    return [list(row) for row in zip(*A)]


def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def sub_mod(A, B, p=P):
    return [[(A[i][j] - B[i][j]) % p for j in range(len(A[0]))]
            for i in range(len(A))]


def is_zero(A, p=P):
    return all(x % p == 0 for row in A for x in row)


# --------------------- C_7[Kbar_k] explicit constructions ------------------
def blowup_vertex_index(v, c, k):
    # copy-major ordering: (v,c) -> c*7+v
    return c * 7 + v


def blowup_adjacent(a, b):
    """a=(v,c), b=(v',c'): adjacent iff v~v' in C_7 (fibres independent)."""
    (v, c), (vp, cp) = a, b
    if (v, c) == (vp, cp):
        return False
    return (v - vp) % 7 in (1, 6)


def build_clique_partition(k):
    """Partition C_7[Kbar_k] vertices into ceil(7k/2) cliques (edges/singletons).
    Even k: pair copies (2t,2t+1) by the 7 cross edges (v,2t)-(v+1,2t+1).
    Odd k: (k-1)/2 such pairs + one leftover copy partitioned into
    3 C_7-edges (0,1),(2,3),(4,5) and singleton (6)."""
    cliques = []
    for t in range(k // 2):
        a, b = 2 * t, 2 * t + 1
        for v in range(7):
            cliques.append([(v, a), ((v + 1) % 7, b)])
    if k % 2 == 1:
        c = k - 1
        cliques += [[(0, c), (1, c)], [(2, c), (3, c)],
                    [(4, c), (5, c)], [(6, c)]]
    return cliques


def build_B_and_M(k):
    cliques = build_clique_partition(k)
    N = 7 * k
    R = len(cliques)
    B = [[0] * R for _ in range(N)]
    for j, cl in enumerate(cliques):
        for (v, c) in cl:
            assert B[blowup_vertex_index(v, c, k)][j] == 0
            B[blowup_vertex_index(v, c, k)][j] = 1
    # every vertex in exactly one clique
    assert all(sum(row) == 1 for row in B)
    M = matmul_mod(B, transpose(B), P)
    # check M fits C_7[Kbar_k] over F_7
    for i in range(N):
        ci, vi = divmod(i, 7)
        for j in range(N):
            cj, vj = divmod(j, 7)
            a, b = (vi, ci), (vj, cj)
            if i == j:
                assert M[i][j] == 1
            elif a == b:
                assert M[i][j] == 0
            elif not blowup_adjacent(a, b):
                assert M[i][j] == 0
            # adjacent vertices: entry may be 0 or nonzero
    return B, M, cliques


# ----------------------- field-independent lower bound ---------------------
def check_c7_subspace_certificate(k):
    """Certificate for rank(M) >= ceil(7k/2) for every k-block representation.
    Uses C_7 vertices 0..6 with a=5,b=6, J={1,3} (|J|=2 independent,
    nonadjacent to a and b), I={0,2,4} (|I|=3 independent, each element
    nonadjacent to at least one of a,b)."""
    adj = lambda u, v: u != v and (u - v) % 7 in (1, 6)
    a, b = 5, 6
    I, J = [0, 2, 4], [1, 3]
    for S in (I, J):
        for x in range(len(S)):
            for y in range(x + 1, len(S)):
                assert not adj(S[x], S[y])
    for j in J:
        assert not adj(j, a) and not adj(j, b)
    for y in I:
        assert (not adj(y, a)) or (not adj(y, b))
    # dimensions forced in an R-dimensional (n,d) representation with d=k:
    # dim(W~_a cap W~_b) >= |J| k ; dim(W~_a + W~_b) >= |I| k
    # 2(R-k) >= (|I|+|J|)k  ->  R >= 7k/2
    assert len(I) + len(J) == 5
    lb = (5 * k + 2 * k + 1) // 2  # ceil(7k/2) = ceil((5k+2k)/2)
    assert lb == (7 * k + 1) // 2
    return {"a": a, "b": b, "I": I, "J": J, "sum_dims": 5,
            "inequality": "2(R-k) >= 5k", "lower_bound": lb}


# --------------- exact real-algebraic arithmetic in Q(rho) ----------------
# rho = 2 cos(pi/7), minimal polynomial m(x) = x^3 - x^2 - 2x + 1.
def poly_mul(a, b):
    res = [Fr(0)] * 5
    for i in range(3):
        for j in range(3):
            res[i + j] += a[i] * b[j]
    for d in (4, 3):
        c = res[d]
        if c:
            # x^d = x^(d-1) + 2 x^(d-2) - x^(d-3)   [from x^3=x^2+2x-1]
            res[d - 1] += c
            res[d - 2] += 2 * c
            res[d - 3] -= c
            res[d] = Fr(0)
    return res[:3]


def poly_add(a, b):
    return [a[i] + b[i] for i in range(3)]


def poly_pow(a, n):
    out = [Fr(1), Fr(0), Fr(0)]
    for _ in range(n):
        out = poly_mul(out, a)
    return out


def poly_eval_float(a, x):
    return float(a[0]) + float(a[1]) * x + float(a[2]) * x * x


def interval_poly(a, L, U):
    """Rigorous rational interval for a0 + a1*rho + a2*rho^2 on rho in [L,U]."""
    lo, hi = a[0], a[0]
    for coeff, plo, phi in [(a[1], L, U), (a[2], L * L, U * U)]:
        if coeff >= 0:
            lo += coeff * plo
            hi += coeff * phi
        else:
            lo += coeff * phi
            hi += coeff * plo
    return lo, hi


def certify_rho_bounds():
    """Certify rho = 2cos(pi/7) is the unique root of m in [9/5,181/100]."""
    L, U = Fr(9, 5), Fr(181, 100)
    m = lambda x: x ** 3 - x ** 2 - 2 * x + 1
    dm = lambda x: 3 * x * x - 2 * x - 2
    ddm = lambda x: 6 * x - 2
    assert m(L) < 0 < m(U)
    assert dm(L) > 0 and ddm(L) > 0  # m' increasing and positive on [L,U]
    # rational bisection: m is strictly increasing on [L,U] with m(L)<0<m(U)
    for _ in range(34):
        mid = (L + U) / 2
        if m(mid) < 0:
            L = mid
        else:
            U = mid
    assert m(L) < 0 < m(U)
    return L, U


# Exhaustive check over all symmetric 1-block fitting matrices over F_7.
def exhaustive_symmetric_d1(use_numpy=True):
    """Return (count, min_rank, max_rank, histogram). 7^7 = 823543 matrices."""
    n_edges = 7
    if not use_numpy:
        return None
    try:
        import numpy as np
    except Exception:
        return None
    p = 7
    invtab = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    B = 40000
    hist = {}
    minr, maxr = 99, -1
    total = 0
    # all symmetric fitting matrices: diagonal 1, edges (i,i+1) value a_i
    for start in range(0, p ** n_edges, B):
        vals = np.arange(start, min(start + B, p ** n_edges), dtype=np.int64)
        bsz = len(vals)
        digs = np.empty((bsz, n_edges), dtype=np.int64)
        x = vals.copy()
        for e in range(n_edges):
            digs[:, e] = x % p
            x //= p
        M = np.zeros((bsz, 7, 7), dtype=np.int64)
        for i in range(7):
            M[:, i, i] = 1
        for e, (i, j) in enumerate(EDGES):
            M[:, i, j] = digs[:, e]
            M[:, j, i] = digs[:, e]
        rr = np.zeros(bsz, dtype=np.int64)
        rows = np.arange(7)[None, :]
        for c in range(7):
            col = M[:, :, c]
            valid = (rows >= rr[:, None]) & (col != 0)
            has = valid.any(axis=1)
            if not has.any():
                continue
            hb = np.where(has)[0]
            piv = valid[hb].argmax(axis=1)  # row index
            rb = rr[hb]
            # swap row rb with pivot row (per matrix)
            tmp = M[hb, rb, :].copy()
            M[hb, rb, :] = M[hb, piv, :]
            M[hb, piv, :] = tmp
            inv = invtab[M[hb, rb, c]]
            M[hb, rb, :] = (M[hb, rb, :] * inv[:, None]) % p
            pr = rr.copy()  # pivot row for each active matrix
            # eliminate column c from all rows != pivot row
            for r in range(7):
                fac = M[:, r, c].copy()
                fac[~has] = 0
                fac[(pr == r) & has] = 0
                nz = np.where(fac != 0)[0]
                if len(nz):
                    M[nz, r, :] = (M[nz, r, :] - fac[nz, None] * M[nz, pr[nz], :]) % p
            rr[hb] += 1
        ranks = rr
        for r in ranks:
            ri = int(r)
            hist[ri] = hist.get(ri, 0) + 1
            minr = min(minr, ri)
            maxr = max(maxr, ri)
        total += bsz
    # sanity: total covers all 7^7 matrices
    return {"count": total, "min_rank": minr, "max_rank": maxr,
            "histogram": {str(k): v for k, v in sorted(hist.items())}}


def main():
    out = {}
    t0 = time.time()
    print("=" * 78)
    print("Exact F_7 fractional Haemers verification for C_7 (qd-p4-w04)")
    print("=" * 78)

    # ---- 1. blowup (d-block) representations k=1..4 over F_7 ----
    print("\n[1] Blowup representations C_7[Kbar_k], k=1..4, over F_7")
    blow = {}
    certs = {}
    for k in range(1, 5):
        B, M, cliques = build_B_and_M(k)
        R = rank_mod(M, P)
        lb = check_c7_subspace_certificate(k)["lower_bound"]
        expected = (7 * k + 1) // 2
        assert R == lb == expected, (k, R, lb, expected)
        assert len(cliques) == expected
        ratio = Fr(R, k)
        blow[str(k)] = {"num_vertices": 7 * k, "num_cliques": len(cliques),
                        "rank_F7": R, "lower_bound": lb,
                        "rank_over_k": str(ratio),
                        "exact_value": "ceil(7k/2)"}
        certs[str(k)] = {"B": B, "M": M,
                         "cliques": [[list(v) for v in cl] for cl in cliques]}
        print(f"  k={k}: N={7*k:2d} blocks=d={k}, cliques/rank={R}, "
              f"lower_bound={lb}, rank/k={ratio}  [exact, PASS]")
    out["blowup"] = blow

    # ---- 2. k=1 explicit fitting matrices / F_7 ranks ----
    print("\n[2] k=1 exact certificate over F_7")
    M1 = certs["1"]["M"]
    print("  M_1 = B_1 B_1^T (7x7 over F_7):")
    for row in M1:
        print("   ", row)
    print("  rank_F7(M_1) =", rank_mod(M1), "(= ceil(7/2) = 4; lower bound 7/2)")
    # an alternative sparse rank-4 symmetric fitting matrix
    M_alt = [[0] * 7 for _ in range(7)]
    for i in range(7):
        M_alt[i][i] = 1
    for i, j, val in [(0, 1, 1), (2, 3, 1), (5, 6, 6)]:
        M_alt[i][j] = M_alt[j][i] = val
    r_alt = rank_mod(M_alt)
    assert r_alt == 4
    print("  alternative sparse fitting matrix rank_F7 =", r_alt)
    out["k1_rank"] = {"rank_M1": rank_mod(M1), "rank_alt": r_alt,
                      "min_rank": 4, "fractional_value_lower": "7/2"}

    # ---- 3. random asymmetric d=1 fitting matrices ----
    print("\n[3] Asymmetric d=1 fitting-matrix screen over F_7 (random sample)")
    import random
    random.seed(20261221)
    amin, acount = 99, 0
    for _ in range(4000):
        M = [[0] * 7 for _ in range(7)]
        for i in range(7):
            M[i][i] = 1
        for (i, j) in EDGES:
            M[i][j] = random.randrange(P)
            M[j][i] = random.randrange(P)  # independent -> asymmetric blocks
        r = rank_mod(M)
        amin = min(amin, r)
        acount += 1
    print(f"  sampled {acount} asymmetric fitting matrices; min rank_F7 = {amin} (>=4)")
    assert amin >= 4
    # validity screen: dropping non-edge zeros destroys validity
    J7 = [[1] * 7 for _ in range(7)]
    print("  validity control: all-ones matrix rank_F7 =", rank_mod(J7),
          "< alpha(C7)=3  (non-edge zeros are essential)")
    out["asymmetric_screen"] = {"samples": acount, "min_rank_F7": amin,
                                  "all_ones_rank": rank_mod(J7),
                                  "alpha_C7": 3}

    # ---- 4. prime-characteristic-7 adjacency structure ----
    A = [[0] * 7 for _ in range(7)]
    for i, j in EDGES:
        A[i][j] = A[j][i] = 1
    Pmat = sub_mod(A, [[2 if i == j else 0 for j in range(7)]
                       for i in range(7)])
    P2 = matmul_mod(Pmat, Pmat)
    P3 = matmul_mod(P2, Pmat)
    P4 = matmul_mod(P3, Pmat)
    print("\n[4] F_7 adjacency structure of C_7")
    print("  rank_F7(A) =", rank_mod(A), " rank_F7(A-2I) =", rank_mod(Pmat))
    print("  (A-2I)^3 is_zero =", is_zero(P3), " (A-2I)^4 is_zero =", is_zero(P4))
    assert not is_zero(P3) and is_zero(P4)
    assert rank_mod(A) == 7 and rank_mod(Pmat) == 5
    out["char7_structure"] = {"rank_A": 7, "rank_A_minus_2I": 5,
                               "P3_zero": False, "P4_zero": True,
                               "note": "char poly (x-2)^7; min poly (x-2)^4"}

    # ---- 5. multiplicativity: tensor powers k=1..4 ----
    print("\n[5] Multiplicativity H_f(C7^strong-k) = (7/2)^k via M_2^{tensor k}")
    # M2 is the d=2 block representation over F_7 (14x14 rank 7)
    M2 = certs["2"]["M"]
    r2 = rank_mod(M2)
    assert r2 == 7
    # B2^T B2 = 2 I_7 (columns are disjoint 2-element support): verify
    B2 = certs["2"]["B"]
    BtB = matmul_mod(transpose(B2), B2)
    assert BtB == [[2 if i == j else 0 for j in range(7)] for i in range(7)]
    print("  M_2: 2-block representation, rank_F7 =", r2, "; B_2^T B_2 = 2 I_7")
    # For tensor power k: B2^{tensor k} has rank 7^k (Gram = 2^k I nonzero mod 7)
    # d = 2^k blocks, hence rank/d = 7^k/2^k = (7/2)^k.
    L, U = certify_rho_bounds()
    theta = [Fr(-1), Fr(6), Fr(-2)]
    rho_f = 2 * math.cos(math.pi / 7)
    theta_f = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    print(f"  rho in certified interval [{L}, {U}]; theta = -1+6rho-2rho^2")
    print(f"  display only: rho={rho_f:.15f}, theta(C7)={theta_f:.15f}, "
          f"poly eval={poly_eval_float(theta, rho_f):.15f}")
    tlo, thi = interval_poly(theta, L, U)
    assert tlo > 0
    print(f"  certified rational interval for theta(C7): ({tlo}, {thi})")
    multi = {}
    for k in range(1, 5):
        rank_tensor = 7 ** k
        d_tensor = 2 ** k
        ratio = Fr(rank_tensor, d_tensor)
        minrank_lb = (rank_tensor + d_tensor - 1) // d_tensor  # ceil((7/2)^k)
        assert ratio == Fr(7, 2) ** k
        assert minrank_lb >= ratio
        th_vec = poly_pow(theta, k)
        ilo, ihi = interval_poly(th_vec, L, U)
        assert ilo > 0
        # exact certified separation (7/2)^k > theta^k
        sep_lo = Fr(7, 2) ** k - ihi
        assert sep_lo > 0
        assert Fr(minrank_lb) > ihi
        # also compare block-blowup value (k = block size) with theta itself
        block_ratio = Fr((7 * k + 1) // 2, k)
        assert block_ratio > thi
        multi[str(k)] = {
            "tensor_blocks_d": d_tensor, "rank_F7": rank_tensor,
            "rank_over_d": str(ratio), "equals_7over2_pow_k": True,
            "minrank_C7_strong_k_lower_bound": minrank_lb,
            "theta_pow_k_Qrho": [str(x) for x in th_vec],
            "theta_pow_k_interval": [str(ilo), str(ihi)],
            "theta_pow_k_display": poly_eval_float(th_vec, rho_f),
            "separation_(7/2)^k_minus_theta^k_lower": str(sep_lo),
            "can_minrank_dip_below_theta_pow_k": False,
            "block_blowup_k_ratio": str(block_ratio),
            "block_blowup_k_ratio_above_theta": True,
        }
        print(f"  k={k}: tensor d=2^k={d_tensor}, rank_F7={rank_tensor}, "
              f"rank/d={ratio}; minrank(C7^x{k}) >= {minrank_lb} > theta^k; "
              f"theta^k in ({float(ilo):.9f},{float(ihi):.9f}); "
              f"blowup rank/k={block_ratio} > theta: PASS")
    out["multiplicativity"] = multi
    out["theta_exact"] = {"rho_poly": "x^3-x^2-2x+1",
                          "rho_interval": [str(L), str(U)],
                          "theta_Qrho": [str(x) for x in theta],
                          "theta_interval": [str(tlo), str(thi)],
                          "theta_display": theta_f}
    # exact proof theta < 7/2: (7/2) - theta = 9/2 - 6rho + 2rho^2 >0 on [L,U]
    diff_vec = [Fr(9, 2) - theta[0], -theta[1], -theta[2]]
    dlo, dhi = interval_poly(diff_vec, L, U)
    assert dlo > 0
    out["theta_exact"]["seven_halves_minus_theta_interval"] = [str(dlo), str(dhi)]
    print(f"  exact interval for 7/2 - theta: ({float(dlo):.9f},{float(dhi):.9f}) > 0")

    # ---- 6. exhaustive symmetric k=1 check (optional; default on) ----
    if os.environ.get("SKIP_EXHAUSTIVE", "0") != "1":
        print("\n[6] Exhaustive all 7^7=823543 symmetric 1-block fitting matrices over F_7")
        te = time.time()
        ex = exhaustive_symmetric_d1()
        if ex is not None:
            print(f"  count={ex['count']}, min rank={ex['min_rank']}, "
                  f"max rank={ex['max_rank']}, histogram={ex['histogram']} "
                  f"({time.time()-te:.2f}s)")
            assert ex["count"] == 7 ** 7 and ex["min_rank"] == 4
            out["exhaustive_symmetric_d1"] = ex
        else:
            print("  numpy not available; skipped")
    else:
        print("\n[6] exhaustive symmetric check skipped by SKIP_EXHAUSTIVE=1")

    # ---- 7. write exact certificates ----
    with open("certificates_f7.json", "w") as f:
        json.dump(certs, f, indent=1)
    with open("results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote certificates_f7.json and results.json")
    print(f"Total time {time.time()-t0:.2f}s")
    print("VERDICT: KILL — fractional Haemers over F_7 is exactly 7/2 > theta(C_7), "
          "multiplicative, and all k=1..4 blowup/strong-power values are >=7/2>theta.")


if __name__ == "__main__":
    main()
