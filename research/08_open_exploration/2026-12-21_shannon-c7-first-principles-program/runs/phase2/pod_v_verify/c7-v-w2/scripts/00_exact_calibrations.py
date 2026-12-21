#!/usr/bin/env python3
"""c7-v-w2 independent exact calibrations for the Pod S spectral-point audit.

Stdlib only. Rigorous rational intervals (fractions.Fraction); no floating point
is used for any inequality that is asserted. Exact combinatorial optima are
established either by exhaustive enumeration (C5, C7, weighted C5, G27
independent set) or by an exact integer MILP certificate (HiGHS via scipy.optimize.milp
is used only in the companion script 01; here small graphs are exact by brute force).

Outputs a JSON report on stdout (and to outputs/00_exact_calibrations.json).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from itertools import combinations

OUT = {}


# ----------------------------------------------------------------------------
# Rational interval helpers (rigorous, Fraction based)
# ----------------------------------------------------------------------------
def int_sqrt_interval(N: int, digits: int = 30) -> tuple[Fraction, Fraction]:
    """Rigorous [lo,hi] with lo <= sqrt(N) <= hi, width < 10^-digits."""
    D = 10 ** digits
    r = math.isqrt(N * D * D)
    lo = Fraction(r, D)
    hi = Fraction(r + 1, D)
    assert lo * lo <= N <= hi * hi, "sqrt bracket failed"
    return lo, hi


def poly_p(x: Fraction) -> Fraction:
    # p(x) = 8x^3 - 4x^2 - 4x + 1 ; root cos(pi/7) in (0.9,0.91)
    return 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1


def cos_pi_over_7_interval(digits: int = 30) -> tuple[Fraction, Fraction]:
    """Rigorous bracket of cos(pi/7), root of p(x) on (0.9, 0.91).

    p is strictly increasing on [0.9, 0.91] since p'(x)=24x^2-8x-4 > 0 there
    (p'(0.9)=8.24>0 and p''>0 on [0.9,0.91]). p(0.9) = -0.008 < 0 < p(0.91).
    """
    a, b = Fraction(9, 10), Fraction(91, 100)
    assert poly_p(a) < 0 < poly_p(b)
    # p' > 0 on [0.9, 0.91]
    def dp(x: Fraction) -> Fraction:
        return 24 * x * x - 8 * x - 4
    assert dp(a) > 0 and dp(b) > 0
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        v = poly_p(m)
        if v == 0:
            a = b = m
            break
        if v < 0:
            a = m
        else:
            b = m
    assert poly_p(a) <= 0 <= poly_p(b)
    return a, b


def iv_mul(x, y):
    return (min(x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]),
            max(x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]))


def iv_div_pos(x, y):
    assert y[0] > 0
    return (x[0] / y[1], x[1] / y[0])


def iv_from_frac(x):
    return (Fraction(x), Fraction(x))


def theta_c7_interval(digits: int = 28):
    """theta(C7)=7c/(1+c), c=cos(pi/7), increasing in c>0; rigorous bracket."""
    a, b = cos_pi_over_7_interval(digits)
    lo = 7 * a / (1 + a)
    hi = 7 * b / (1 + b)
    # also 7/theta(C7) = (1+c)/c = 1+1/c decreasing in c
    lo_bar = 1 + 1 / b
    hi_bar = 1 + 1 / a
    return (lo, hi), (lo_bar, hi_bar)


def iv_str(x: Fraction | tuple, digits: int = 18) -> str:
    if isinstance(x, tuple):
        return f"[{float(x[0]):.{digits}f}, {float(x[1]):.{digits}f}]"
    return f"{float(x):.{digits}f}"


# ----------------------------------------------------------------------------
# Graph helpers: independent sets by exhaustive search / simple branch&bound
# ----------------------------------------------------------------------------
def cycle(n: int):
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def strong_product_adj(adjA, adjB):
    nA, nB = len(adjA), len(adjB)
    # closed neighborhood in strong product
    closedA = [adjA[i] | {i} for i in range(nA)]
    closedB = [adjB[j] | {j} for j in range(nB)]
    N = nA * nB
    adj = [set() for _ in range(N)]

    def idx(i, j):
        return i * nB + j

    for i in range(nA):
        for j in range(nB):
            u = idx(i, j)
            for i2 in closedA[i]:
                for j2 in closedB[j]:
                    v = idx(i2, j2)
                    if v != u:
                        adj[u].add(v)
    return adj


def strong_power_adj(adj, k: int):
    out = adj
    for _ in range(k - 1):
        out = strong_product_adj(out, adj)
    return out


def max_independent_set_exact(adj):
    """Exact maximum independent set for small/medium graphs.

    Branch and bound with a greedy-coloring upper bound on the remaining
    candidate set (max-clique style on the complement). Returns (size, witness).
    """
    n = len(adj)
    # work on complement graph H where cliques = independent sets of G
    H = [((1 << n) - 1) ^ (1 << v) ^ sum(1 << u for u in adj[v]) for v in range(n)]
    best = [0, []]
    order = sorted(range(n), key=lambda v: H[v].bit_count(), reverse=True)

    def color_bound(P):
        # greedy coloring of H[P]: gives upper bound on clique size in H[P]
        verts = []
        q = P
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            verts.append(v)
            q ^= lsb
        colors = []
        for v in verts:
            nb = H[v] & P
            c = 0
            while True:
                if c == len(colors):
                    colors.append(0)
                if not (colors[c] & nb):
                    colors[c] |= 1 << v
                    break
                c += 1
        return len(colors)

    def expand(P, clique):
        if not P:
            if len(clique) > best[0]:
                best[0] = len(clique)
                best[1] = list(clique)
            return
        if len(clique) + P.bit_count() <= best[0]:
            return
        if len(clique) + color_bound(P) <= best[0]:
            return
        # branch on a vertex of P (highest degree in H[P])
        cands = []
        q = P
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            cands.append((int((H[v] & P).bit_count()), v))
            q ^= lsb
        cands.sort(reverse=True)
        _, v = cands[0]
        # include v
        expand(P & H[v], clique + [v])
        # exclude v
        expand(P & ~(1 << v), clique)

    expand((1 << n) - 1, [])
    return best[0], best[1]


def check_independent(adj, vs):
    vs = list(vs)
    for a, b in combinations(vs, 2):
        if b in adj[a]:
            return False
    return True


# ----------------------------------------------------------------------------
# G27 = intersection graph of the 27 lines on a cubic surface (SRG(27,10,1,5))
# ----------------------------------------------------------------------------
def build_g27_independent():
    """Independent construction from the double-six:
    vertices a_i (i=0..5), b_i (i=0..5), c_{ij} (0<=i<j<=5):
      a_i -- b_j   iff i != j
      a_i -- c_{jk} iff i in {j,k}
      b_i -- c_{jk} iff i in {j,k}
      c_{ij} -- c_{kl} iff {i,j} cap {k,l} = empty
      a_i -- a_j : no edges; b_i -- b_j : no edges
    """
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + \
            [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    assert len(verts) == 27
    n = 27
    adj = [set() for _ in range(n)]

    def meet(u, v):
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    for i in range(n):
        for j in range(n):
            if i != j and meet(verts[i], verts[j]):
                adj[i].add(j)
                adj[j].add(i)
    return verts, adj


def verify_srg(adj, n, k, lam, mu):
    A = [[1 if j in adj[i] else 0 for j in range(n)] for i in range(n)]
    assert all(sum(A[i]) == k for i in range(n))
    # A^2 = k I + lam A + mu (J - I - A)
    for i in range(n):
        for j in range(n):
            s = sum(A[i][t] * A[t][j] for t in range(n))
            expected = (k if i == j else 0) + lam * A[i][j] + mu * (1 - (1 if i == j else 0) - A[i][j])
            assert s == expected, f"SRG mismatch at {i},{j}: {s} != {expected}"
    return True


# ----------------------------------------------------------------------------
def main():
    print("=" * 78)
    print("c7-v-w2 exact calibrations (stdlib only, rigorous rational intervals)")
    print("=" * 78)

    # 1. C5
    A5 = cycle(5)
    a5, w5 = max_independent_set_exact(A5)
    assert a5 == 2 and check_independent(A5, w5)
    A5sq = strong_power_adj(A5, 2)
    a5sq, w5sq = max_independent_set_exact(A5sq)
    assert a5sq == 5, a5sq
    # diagonal witness {(i,2i)}
    diag5 = [i * 5 + (2 * i) % 5 for i in range(5)]
    assert check_independent(A5sq, diag5)
    s5 = int_sqrt_interval(5, 30)
    print(f"[C5] alpha(C5)={a5} witness={w5}; alpha(C5^2)={a5sq} witness={w5sq}")
    print(f"[C5] sqrt5 in {iv_str(s5, 20)} (rigorous: lo^2<=5<=hi^2)")
    print(f"[C5] theta(C5)=sqrt5 exactly (Lovasz, C5 vertex-transitive); Theta(C5)=sqrt5")
    OUT["C5"] = {"alpha": a5, "alpha_sq": a5sq, "sqrt5_lo": str(s5[0]), "sqrt5_hi": str(s5[1]),
                 "theta_exact": "sqrt(5)"}

    # 2. C7
    A7 = cycle(7)
    a7, w7 = max_independent_set_exact(A7)
    assert a7 == 3 and check_independent(A7, w7)
    A7sq = strong_power_adj(A7, 2)
    a7sq, w7sq = max_independent_set_exact(A7sq)
    assert a7sq == 10, a7sq
    assert check_independent(A7sq, w7sq)
    print(f"[C7] alpha(C7)={a7} witness={w7}; alpha(C7^2)={a7sq}")
    print(f"[C7] alpha(C7^2) witness={w7sq}")
    # theta(C7) rigorous bracket
    th7, th7bar = theta_c7_interval(30)
    # cross-check: theta(C7) * (7/theta(C7)) = 7 exactly at interval level
    lo_prod = th7[0] * th7bar[0]
    hi_prod = th7[1] * th7bar[1]
    assert lo_prod <= 7 <= hi_prod
    print(f"[C7] theta(C7) in {iv_str(th7, 20)}")
    print(f"[C7] 7/theta(C7)=theta(C7bar) in {iv_str(th7bar, 20)}")
    print(f"[C7] theorem: theta(C7)theta(C7bar) >= 7 (C7 boxtimes C7bar >= K7); product bracket contains 7")
    OUT["C7"] = {"alpha": a7, "alpha_sq": a7sq,
                 "theta_lo": str(th7[0]), "theta_hi": str(th7[1]),
                 "theta_bar_lo": str(th7bar[0]), "theta_bar_hi": str(th7bar[1])}

    # 3. G27
    verts, A27 = build_g27_independent()
    n27 = 27
    assert verify_srg(A27, n27, 10, 1, 5)
    a27, w27 = max_independent_set_exact(A27)
    assert check_independent(A27, w27)
    # spectrum exact integers: lambda_min=-5, multiplicities (1,20,6) via trace relations
    # SRG(27,10,1,5): A^2=5I+5J-4A => on 1^perp eigenvalues 1 and -5.
    # trace: 10 + f - 5g = 0 ; f+g=26 => g=6, f=20. Exact integer arithmetic.
    f = 26
    # solve 10 + f - 5g = 0, f+g=26
    g = Fraction(10 + 26, 6)
    f = 26 - g
    assert g == 6 and f == 20
    theta27_upper = Fraction(27 * 5, 10 - (-5))  # Hoffman/Lovasz upper theta <= n(-lmin)/(k-lmin)
    # complement SRG(27,16,10,8): lambda_min=-2; theta(Gbar) <= 27*2/(16+2)=3
    A27bar = [set(j for j in range(27) if j != i and j not in A27[i]) for i in range(27)]
    assert verify_srg(A27bar, 27, 16, 10, 8)
    theta27bar_upper = Fraction(27 * 2, 16 - (-2))
    assert theta27bar_upper == 3
    # theta(G) >= n / theta(Gbar) >= 27/3 = 9
    theta27_lower = Fraction(27) / theta27bar_upper
    assert theta27_upper == 9 and theta27_lower == 9
    # Haemers rank-7 witness: I - A has eigenvalues 1-10=-9, 1-1=0, 1-(-5)=6
    # so rank = 1 (for -9) + 6 (for 6) = 7; exact rank by integer row reduction:
    M = [[(1 if i == j else (-1 if j in A27[i] else 0)) for j in range(27)] for i in range(27)]
    # exact Gaussian elimination over Fraction to get rank
    R = [[Fraction(x) for x in row] for row in M]
    rank = 0
    for col in range(27):
        piv = None
        for r in range(rank, 27):
            if R[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        pv = R[rank][col]
        R[rank] = [x / pv for x in R[rank]]
        for r in range(27):
            if r != rank and R[r][col] != 0:
                fac = R[r][col]
                R[r] = [R[r][c] - fac * R[rank][c] for c in range(27)]
        rank += 1
    assert rank == 7, rank
    print(f"[G27] SRG(27,10,1,5) verified exactly (A^2=5I+5J-4A); spectrum 10^1,1^20,(-5)^6")
    print(f"[G27] alpha(G27)={a27} witness={w27}; theta(G27)={theta27_upper} exactly "
          f"(Hoffman UB 9 both sides + theta(G)theta(Gbar)>=27, theta(Gbar)<=3)")
    print(f"[G27] Haemers fitting matrix I-A has exact rational rank {rank} => Theta(G27)<=7<9=theta(G27)")
    print(f"[G27] hard law: any valid spectral point must satisfy F(G27)>=alpha=6; quality gate F(G27)<=7")
    OUT["G27"] = {"alpha": a27, "theta_exact": 9, "haemers_rank": rank,
                  "spectrum": "{10^1, 1^20, (-5)^6}"}

    # 4. weighted C5 facts, q=(359,19,8,8,348)
    q = [359, 19, 8, 8, 348]
    indep_sets = [()]
    for i in range(5):
        indep_sets.append((i,))
    seen = set()
    for i in range(5):
        j = (i + 2) % 5
        pair = tuple(sorted((i, j)))
        if pair not in seen:
            seen.add(pair)
            indep_sets.append(pair)
    assert len(indep_sets) == 11  # 1 + 5 + 5 independent sets of C5
    best_w = 0
    best_sets = []
    for S in indep_sets:
        w = sum(q[i] for i in S)
        if w > best_w:
            best_w, best_sets = w, [S]
        elif w == best_w:
            best_sets.append(S)
    assert best_w == 367, best_w
    diag_w = sum(q[i] * q[(2 * i) % 5] for i in range(5))
    assert diag_w == 134753, diag_w
    assert sum(q) == 742
    hf_pstar = max(best_w, Fraction(sum(q), 2))
    assert hf_pstar == 371
    print(f"[C5[q]] q={q} |q|={sum(q)}")
    print(f"[C5[q]] alpha_w(q)={best_w} maximizers={best_sets} (exact over all independent sets of C5)")
    print(f"[C5[q]] diagonal code sum_i q_i q_(2i) = {diag_w} (exact lower bound alpha_w^2) = recorded 134753")
    print(f"[C5[q]] max(alpha_w,|q|/2) = {hf_pstar} = recorded H_f^F(P*) = 371 (Step-19 D1)")
    OUT["weighted_C5"] = {"q": q, "alpha_w": best_w, "maximizers": [list(s) for s in best_sets],
                          "diag_alpha_w_sq": diag_w, "H_f_Pstar": int(hf_pstar)}

    # 5. W32.3 window endpoints (exact-ish via theta(C7) bracket)
    # window for y: (7/x, sqrt5]; at x=theta(C7), lower end tends to 7/theta(C7)=theta(C7bar).
    lo_w = 7 / th7[1]
    hi_w = th7[0]
    assert lo_w < hi_w
    print(f"[W32.3] theta(C7bar)=7/theta(C7) in {iv_str(th7bar, 16)}; window width at x=theta: sqrt5-theta_bar>0")
    OUT["W32_3"] = {"window_open": [str(th7bar[0]), str(s5[1])],
                    "g_phi_7_3": "theta(C7bar)=7/theta(C7) (reference point)"}

    # 6. summary of hard laws / quality gates
    print("\nHARD LAW CHECKS (any candidate failing these is refuted):")
    print("  L1 normalization: F(G)>=alpha(G); testbench C5 (2), C7 (3), C5^2 (5), C7^2 (10), G27 (6)")
    print("  L2 hom-monotonicity: G->H => F(G)<=F(H); in particular F(G)<=F(K_n)=n for n=chi(G)")
    print("  L3 strong-product submultiplicativity: F(G boxtimes H)<=F(G)F(H); hence F(G^n)<=F(G)^n")
    print("  L4 rigour: F(C7)<theta(C7) must be a proved evaluation for the DEFINED all-n functional,")
    print("     not a finite-level SDP/numerical value; L5 all-n closure: alpha(G^n)<=F_n, F_{n+m}<=F_nF_m all n")
    print("  L6 spectral point admissibility (if f in Delta): f(C5) in [sqrt5,5/2], f(C7)f(C7bar)>=7,")
    print("     f(C7bar)<=min(f(C5),7/3); if f(C7)<theta then f(C7bar)>7/f(C7)>theta(C7bar) (W32.3)")

    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(OUT, fh, indent=2, default=str)


if __name__ == "__main__":
    main()
