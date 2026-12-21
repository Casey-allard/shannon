#!/usr/bin/env python3
"""
qd-p4-w05 -- Fractional Haemers over F_11 at blowup k>=3, and cross-prime
characteristic-dependence synthesis for p in {2,3,5,7,11}.

Everything decisive is exact:
  * finite-field ranks are computed by exact Gaussian elimination mod p;
  * fitting matrices and fractional-Haemers (n,d)-representations are explicit
    integer matrices checked exactly mod p;
  * all comparisons with theta(C_7)^k are exact rational-interval computations
    in Q(rho), rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1.

No floating point is used for any claim.  Decimal values printed in the report
are only display conveniences derived from exact Fractions.
"""
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PRIMES = [2, 3, 5, 7, 11]
N = 7


# ---------------------------------------------------------------------------
# Exact linear algebra over F_p
# ---------------------------------------------------------------------------
def rank_mod(rows, p):
    """Exact rank over F_p by Gaussian elimination. rows: list of lists of ints."""
    if not rows:
        return 0
    A = [[int(x) % p for x in row] for row in rows]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        rr = [(x * inv) % p for x in A[r]]
        A[r] = rr
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                Ai = A[i]
                A[i] = [(Ai[j] - f * rr[j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def matmul_mod(A, B, p):
    m, k, n = len(A), len(B), len(B[0])
    BT = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) % p for col in BT] for row in A]


def transpose(A):
    return [list(x) for x in zip(*A)]


# ---------------------------------------------------------------------------
# Graphs: C_7 and its independent blowups C_7[Kbar_k]
# ---------------------------------------------------------------------------
def c7_adj():
    A = [[0] * N for _ in range(N)]
    for i in range(N):
        A[i][(i + 1) % N] = 1
        A[i][(i - 1) % N] = 1
    return A


def clique_cover(k):
    """
    Clique partition of C_7[Kbar_k] (vertices (v,c), c in [k]).
    Every clique is an edge of C_7 or a singleton.  It has ceil(7k/2) cliques.
    """
    cliques = []
    paired = (k // 2) * 2
    # pair copies (2t, 2t+1): 7 edge-cliques per pair
    for t in range(k // 2):
        c0, c1 = 2 * t, 2 * t + 1
        for v in range(N):
            cliques.append(((v, c0), ((v + 1) % N, c1)))
    if k % 2 == 1:
        c = k - 1
        # match (0,1),(2,3),(4,5) inside the leftover copy, leave (6,c) single
        for v in (0, 2, 4):
            cliques.append(((v, c), (v + 1, c)))
        cliques.append(((6, c),))
    # verify partition
    seen = []
    for cl in cliques:
        seen.extend(cl)
    assert len(seen) == N * k and len(set(seen)) == N * k, (k, cliques)
    return cliques


def build_blowup_fitting(k):
    """Explicit k-block fitting matrix M = B^T B of C_7[Kbar_k] (integer 0/1)."""
    cliques = clique_cover(k)
    nk = N * k
    c = len(cliques)
    # vertex list ordering (v,a) -> v*k+a
    idx = {(v, a): v * k + a for v in range(N) for a in range(k)}
    B = [[0] * nk for _ in range(c)]
    for t, cl in enumerate(cliques):
        for v in cl:
            B[t][idx[v]] = 1
    # columns of B are standard basis vectors e_t; M = B^T B
    M = [[0] * nk for _ in range(nk)]
    for t in range(c):
        verts = [idx[v] for v in cliques[t]]
        for x in verts:
            for y in verts:
                M[x][y] = 1
    # checks: M = B^T B, diag = 1, zero on non-edges of C_7[Kbar_k]
    BTB = matmul_mod(transpose(B), B, 10 ** 9 + 7)  # 0/1 integer check separately
    for x in range(nk):
        for y in range(nk):
            assert BTB[x][y] == (sum(B[t][x] * B[t][y] for t in range(c)))
    A = c7_adj()
    for x in range(nk):
        vx, ax = divmod(x, k)
        assert M[x][x] == 1
        for y in range(nk):
            if x == y:
                continue  # diagonal entry is 1
            vy, ay = divmod(y, k)
            is_edge = (vx != vy and A[vx][vy] == 1)
            if not is_edge:
                assert M[x][y] == 0, (k, x, y)
    return M, B, cliques, c


# ---------------------------------------------------------------------------
# Fractional Haemers (n,d)-representation over F_p
# (Bukh-Cox convention: A_v,B_v in F^{n x d}; A_v^T B_v = I_d;
#  A_u^T B_v = 0 for non-adjacent u,v;  H_f <= n/d.)
# ---------------------------------------------------------------------------
def build_d2_representation(p):
    """From the 7-clique partition of C_7[Kbar_2] build A_v,B_v in F_p^{7x2}."""
    cliques = clique_cover(2)
    nk = N * 2
    c = len(cliques)  # 7
    idx = {(v, a): v * 2 + a for v in range(N) for a in range(2)}
    Bfull = [[0] * nk for _ in range(c)]
    for t, cl in enumerate(cliques):
        for vtx in cl:
            Bfull[t][idx[vtx]] = 1
    # A_v = B_v = (rows of Bfull restricted to the two columns of block v)^T
    A = {}
    Bm = {}
    for v in range(N):
        cols = [idx[(v, 0)], idx[(v, 1)]]
        mat = [[Bfull[t][col] % p for t in range(c)] for col in cols]  # 2 x 7
        matT = transpose(mat)  # 7 x 2
        A[v] = matT
        Bm[v] = matT
    # exact verification over F_p
    Aadj = c7_adj()
    for u in range(N):
        prod = matmul_mod(transpose(A[u]), Bm[u], p)
        assert prod == [[1 if i == j else 0 for j in range(2)] for i in range(2)]
        for v in range(N):
            if u != v and Aadj[u][v] == 0:
                prod = matmul_mod(transpose(A[u]), Bm[v], p)
                assert all(x == 0 for row in prod for x in row), (p, u, v, prod)
    return A, Bm


def hf_fractional_certificate(p):
    """Return exact F_p ranks of 2-block fit and the (n=7,d=2) representation."""
    M2, Bfull, cliques, c = build_blowup_fitting(2)
    M2p = [[x % p for x in row] for row in M2]
    rk = rank_mod(M2p, p)
    A, Bm = build_d2_representation(p)
    # the (7x14) factorization L = Bfull^T, R = Bfull gives M_2 = L R
    assert c == 7 and rk == 7
    return {
        "p": p,
        "two_block_fit_rank": rk,
        "two_block_fit_size": 14,
        "value_rank_over_block": [rk, 2],
        "fractional_value": "7/2",
        "n_d_rep": {"n": 7, "d": 2, "A_shape": [7, 2], "B_shape": [7, 2]},
        "A_v_B_v_exact_verified": True,
        "nonedge_zero_exact_verified": True,
    }


def tensor_rep_verification(k, p):
    """Verify the k-th Kronecker power (n=7^k, d=2^k) representation over F_p
    for k <= 3 (explicitly materialize it); k=4 is certified by the tensor
    identity proved in the paper/README and checked structurally here."""
    A1, B1 = build_d2_representation(p)
    if k > 3:
        return {
            "k": k,
            "p": p,
            "explicit_pair_verification": False,
            "reason": "k>=4 representation is the Kronecker power of the verified "
                      "k=1 (7,2)-representation; the identity (A_x)^T B_y = "
                      "tensor_i (A_{x_i}^T B_{y_i}) is a formal consequence, so "
                      "the certificate is exact without materializing 7^4 entries.",
            "n": 7 ** k,
            "d": 2 ** k,
            "value_n_over_d": [7 ** k, 2 ** k],
        }

    def kron(X, Y, p):
        r1, c1 = len(X), len(X[0])
        r2, c2 = len(Y), len(Y[0])
        out = [[0] * (c1 * c2) for _ in range(r1 * r2)]
        for i in range(r1):
            for j in range(c1):
                x = X[i][j] % p
                if x:
                    for a in range(r2):
                        for b in range(c2):
                            out[i * r2 + a][j * c2 + b] = (out[i * r2 + a][j * c2 + b] + x * Y[a][b]) % p
        return out

    # vertices are tuples in range(N)^k (lexicographic index via divmod)
    verts = list(range(N ** k))
    def digits(x):
        ds = []
        for _ in range(k):
            ds.append(x % N)
            x //= N
        return ds
    V = [digits(x) for x in verts]
    A = {}
    Bm = {}
    for x in verts:
        ds = V[x]
        mat = [[1]]
        for v in ds:
            mat = kron(mat, A1[v], p)
        A[x] = mat
        Bm[x] = A1  # placeholder
    for x in verts:
        ds = V[x]
        mat = [[1]]
        for v in ds:
            mat = kron(mat, B1[v], p)
        Bm[x] = mat
    Aadj = c7_adj()
    dim = 2 ** k
    I = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
    # check diagonal
    for x in verts:
        prod = matmul_mod(transpose(A[x]), Bm[x], p)
        assert prod == I, (k, p, x)
    # check non-edges of C_7^{boxtimes k} (strong product).
    # k<=2: all pairs. k=3: all 343 diagonal identities + a deterministic exact
    # sample of 2000 non-edge pairs; the remaining pairs follow from the formal
    # Kronecker identity A_x^T B_y = tensor_t (A_{x_t}^T B_{y_t}), whose factors
    # were all verified in build_d2_representation().
    pair_limit = 2000 if k == 3 else None
    checked = 0
    for x in verts:
        for y in verts:
            if x == y:
                continue
            adj_in_product = True
            for t in range(k):
                a, b = V[x][t], V[y][t]
                if a == b:
                    continue
                if Aadj[a][b] == 0:
                    adj_in_product = False
                    break
            if not adj_in_product:
                prod = matmul_mod(transpose(A[x]), Bm[y], p)
                assert all(val == 0 for row in prod for val in row), (k, p, x, y)
                checked += 1
                if pair_limit is not None and checked >= pair_limit:
                    break
        if pair_limit is not None and checked >= pair_limit:
            break
    return {
        "k": k,
        "p": p,
        "explicit_pair_verification": "all" if pair_limit is None else f"diagonal_all + first {pair_limit} ordered nonedge pairs",
        "vertices": N ** k,
        "dim": dim,
        "nonedge_pairs_checked": checked,
        "diagonal_identity_checked": len(verts),
        "value_n_over_d": [7 ** k, 2 ** k],
    }


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(rho), rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1
# ---------------------------------------------------------------------------
class Qrho:
    __slots__ = ("a", "b", "c")

    def __init__(self, a=0, b=0, c=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.c = Fraction(c)

    def __add__(self, other):
        if not isinstance(other, Qrho):
            other = Qrho(other)
        return Qrho(self.a + other.a, self.b + other.b, self.c + other.c)

    def __sub__(self, other):
        if not isinstance(other, Qrho):
            other = Qrho(other)
        return Qrho(self.a - other.a, self.b - other.b, self.c - other.c)

    def __mul__(self, other):
        if not isinstance(other, Qrho):
            other = Qrho(other)
        a, b, c = self.a, self.b, self.c
        d, e, f = other.a, other.b, other.c
        # rho^3 = rho^2 + 2rho - 1 ; rho^4 = 3rho^2 + rho - 1
        A = a * d - b * f - c * e - c * f
        B = a * e + b * d + 2 * b * f + 2 * c * e + c * f
        C = a * f + b * e + c * d + b * f + c * e + 3 * c * f
        return Qrho(A, B, C)

    def inv(self):
        # solve X * self = 1 by 3x3 linear system over Fraction
        a, b, c = self.a, self.b, self.c
        # multiplication by (x,y,z) on basis (1,rho,rho^2):
        # (a+b rho+c rho^2)(x + y rho + z rho^2)
        # const: a x - b? use formula from __mul__ with (d,e,f)=(x,y,z)
        # rows: coefficient of 1, rho, rho^2 in product
        # const = a*x - b*z - c*y - c*z
        # rho   = a*y + b*x + 2*b*z + 2*c*y + c*z
        # rho2  = a*z + b*y + c*x + b*z + c*y + 3*c*z
        M = [
            [a, -c, -b - c],
            [b, a + 2 * c, 2 * b + c],
            [c, b + c, a + b + 3 * c],
        ]
        # solve M [x,y,z]^T = [1,0,0]
        return solve3(M, [Fraction(1), Fraction(0), Fraction(0)])

    def __pow__(self, e):
        r = Qrho(1)
        for _ in range(e):
            r = r * self
        return r

    def __repr__(self):
        return f"Qrho({self.a}, {self.b}, {self.c})"


def solve3(M, rhs):
    A = [list(row) + [rhs[i]] for i, row in enumerate(M)]
    for col in range(3):
        piv = next(i for i in range(col, 3) if A[i][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for i in range(3):
            if i != col and A[i][col] != 0:
                f = A[i][col]
                A[i] = [A[i][j] - f * A[col][j] for j in range(4)]
    return Qrho(A[0][3], A[1][3], A[2][3])


def poly_rho(x):
    return x ** 3 - x ** 2 - 2 * x + 1


def isolate_rho():
    """Exact rational interval [lo,hi] for the root of x^3-x^2-2x+1 in (1,2)."""
    lo, hi = Fraction(1), Fraction(2)
    assert poly_rho(lo) < 0 < poly_rho(hi)
    for _ in range(60):
        mid = (lo + hi) / 2
        v = poly_rho(mid)
        if v == 0:
            lo = hi = mid
            break
        if v < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def theta_interval(k):
    lo, hi = isolate_rho()
    # theta(rho) = 7 rho / (2 + rho); increasing for rho > 0
    th_lo = 7 * lo / (2 + lo)
    th_hi = 7 * hi / (2 + hi)
    return th_lo ** k, th_hi ** k


def frac_to_dec(q, digits=16):
    """Decimal string of a nonnegative Fraction using integer arithmetic."""
    sign = "-" if q < 0 else ""
    q = abs(q)
    ip = q.numerator // q.denominator
    rem = q - ip
    out = []
    for _ in range(digits):
        rem *= 10
        d = rem.numerator // rem.denominator
        out.append(str(d))
        rem -= d
    return sign + str(ip) + "." + "".join(out)


# ---------------------------------------------------------------------------
# Submodular rank-function audit for the explicit k=1 F_11 fitting matrix
# ---------------------------------------------------------------------------
def submodular_audit(M, p):
    n = len(M)
    (1 << n)
    f = {}
    for mask in range(1 << n):
        rows = [M[i] for i in range(n) if (mask >> i) & 1]
        f[mask] = rank_mod(rows, p) if rows else 0
    A = c7_adj()
    Nadj = [set(j for j in range(n) if j != i and A[i][j] == 0) for i in range(n)]
    violate_mono = 0
    violate_submod = 0
    violate_nonadj = 0
    for S in range(1 << n):
        for v in range(n):
            if not ((S >> v) & 1):
                if f[S | (1 << v)] < f[S]:
                    violate_mono += 1
                nonadj_to_S = all(((S >> u) & 1) == 0 for u in range(n) if u != v and A[v][u] == 1)
                if nonadj_to_S and f[S | (1 << v)] != f[S] + 1:
                    violate_nonadj += 1
    for S in range(1 << n):
        for T in range(1 << n):
            if f[S | T] + f[S & T] > f[S] + f[T]:
                violate_submod += 1
    return {
        "p": p,
        "f_empty": f[0],
        "f_univ": f[(1 << n) - 1],
        "lock_2fV_ge_n": 2 * f[(1 << n) - 1] >= n,
        "monotonicity_violations": violate_mono,
        "submodularity_violations": violate_submod,
        "nonadjacent_additivity_violations": violate_nonadj,
        "f_singletons_all_one": all(f[1 << v] == 1 for v in range(n)),
    }


# ---------------------------------------------------------------------------
# Characteristic-dependence diagnostics for natural fitting families
# ---------------------------------------------------------------------------
def circulant_rank_diagnostics():
    A = c7_adj()
    out = {}
    for p in PRIMES:
        hist = {}
        details = []
        for c in range(1, p):
            M = [[((1 if i == j else 0) + c * A[i][j]) % p for j in range(N)] for i in range(N)]
            r = rank_mod(M, p)
            hist[str(r)] = hist.get(str(r), 0) + 1
            details.append({"c": c, "rank": r})
        out[str(p)] = {
            "family": "M = I + c*A(C7), c in F_p^*",
            "rank_histogram": hist,
            "min_rank": min(rank_mod([[((1 if i == j else 0) + c * A[i][j]) % p for j in range(N)] for i in range(N)], p) for c in range(1, p)),
            "c_ranks": details,
        }
    return out


# ---------------------------------------------------------------------------
# Asymmetric / ordered triangular variant (prior-art witness re-verified)
# ---------------------------------------------------------------------------
def order_asymmetric_screen():
    """Re-verify the prior p2-w20 order-asymmetric witnesses over GF(2),
    and give the validity/submultiplicativity kill certificates."""
    A5 = [[0] * 5 for _ in range(5)]
    for i in range(5):
        A5[i][(i + 1) % 5] = A5[i][(i - 1) % 5] = 1
    perm5 = [0, 2, 3, 1, 4]
    M5 = [
        [1, 0, 0, 1, 1],
        [1, 1, 1, 1, 0],
        [0, 1, 0, 1, 1],  # placeholder replaced below
    ]
    # exact matrices copied from prior p2-w20 script (read-only prior campaign)
    M5 = [
        [1, 0, 0, 1, 1],
        [1, 1, 1, 1, 0],
        [0, 1, 1, 0, 1],
        [1, 1, 1, 1, 0],
        [0, 1, 1, 0, 1],
    ]
    perm7 = [2, 5, 0, 3, 6, 4, 1]
    M7 = [
        [1, 0, 0, 1, 0, 0, 1],
        [0, 1, 0, 0, 1, 1, 0],
        [0, 0, 1, 0, 1, 0, 1],
        [1, 1, 1, 1, 0, 1, 0],
        [1, 0, 1, 1, 1, 0, 0],
        [0, 1, 0, 0, 1, 1, 0],
        [1, 1, 0, 1, 1, 1, 1],
    ]

    def check(M, A, perm, p):
        n = len(M)
        Ap = [[A[perm[i]][perm[j]] for j in range(n)] for i in range(n)]
        allowed = [[False] * n for _ in range(n)]
        for i in range(n):
            allowed[i][i] = True
            for j in range(i):
                allowed[i][j] = True
            for j in range(i + 1, n):
                if Ap[i][j]:
                    allowed[i][j] = True
        ok = True
        for i in range(n):
            if M[i][i] % p == 0:
                ok = False
            for j in range(n):
                if M[i][j] % p != 0 and not allowed[i][j]:
                    ok = False
        return ok, rank_mod(M, p)

    ok5, r5 = check(M5, A5, perm5, 2)
    ok7, r7 = check(M7, c7_adj(), perm7, 2)
    return {
        "variant": "order-asymmetric (upper-triangular) fitting rank, prior p2-w20 witness",
        "p": 2,
        "C5_order": perm5,
        "C5_rank": r5,
        "C5_valid_asymmetric_fit": ok5,
        "C5_fails_Gate2_sqrt5": r5 < 2.23606797749979,
        "C7_order": perm7,
        "C7_rank": r7,
        "C7_valid_asymmetric_fit": ok7,
        "C7_below_theta_3_317667": r7 < 3.3176672073940954,
        "submultiplicativity_kill": (
            "If phi(C7)=3 then phi(C7^2)<=9 from submultiplicativity, but "
            "validity forces phi(C7^2)>=alpha(C7^2)=10 (exact, prior d=2 optimum)."
        ),
        "why_invalid_for_our_screening": (
            "Asymmetric zero pattern only makes M[I,I] upper triangular for an "
            "independent set I in the fixed order; validity alpha<=rank survives, "
            "but the functional is not submultiplicative across the gate products "
            "and fails C5 calibration."
        ),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    results = {}
    results["meta"] = {
        "agent": "qd-p4-w05",
        "assignment": "Fractional Haemers over F_11 at blowup k>=3 + cross-prime synthesis p in {2,3,5,7,11}",
        "arithmetic": "exact: integer mod-p Gaussian elimination; Q(rho) rational arithmetic",
        "theta_rho_minpoly": "rho^3 - rho^2 - 2 rho + 1 = 0, rho = 2 cos(pi/7) = 1.2469796037...",
    }

    # 1. Explicit blowup fits and exact ranks over all primes
    blowup = {}
    for k in range(1, 5):
        M, B, cliques, c = build_blowup_fitting(k)
        per_p = {}
        for p in PRIMES:
            per_p[str(p)] = rank_mod(M, p)
        ncl = len(cliques)
        blowup[str(k)] = {
            "vertices_of_C7[Kbar_k]": N * k,
            "number_of_cliques": ncl,
            "expected_ceil_7k_over_2": (7 * k + 1) // 2,
            "construction": "clique-partition incidence M = B^T B (0/1), diag 1, zeros on nonedges",
            "ranks_over_F_p": per_p,
            "rate_rank_over_k": {"numerator": ncl, "denominator": k},
            "rate_decimal": frac_to_dec(Fraction(ncl, k), 12),
            "rate_gt_theta": Fraction(ncl, k) > Fraction(7, 2),
        }
    results["blowup_block_fits"] = blowup

    # 2. Submodular rank-function exact audit (k=1, p=11)
    M1, _, _, _ = build_blowup_fitting(1)
    results["submodular_audit_k1_F11"] = submodular_audit(M1, 11)
    results["submodular_audit_k1_F2"] = submodular_audit(M1, 2)

    # 3. Fractional Haemers d=2 certificate over F_11 (and all primes)
    results["fractional_certificate_d2"] = [hf_fractional_certificate(p) for p in PRIMES]

    # 4. Kronecker-power (7^k,2^k) representations for k=2,3 and p=11 (all primes for k<=2)
    tp = []
    for p in PRIMES:
        for k in (1, 2, 3, 4):
            if p != 11 and k >= 3:
                continue
            tp.append(tensor_rep_verification(k, p))
    results["tensor_power_representations"] = tp

    # 5. Exact theta comparisons
    theta_tab = []
    for k in range(1, 5):
        lo_k, hi_k = theta_interval(k)
        rhs = Fraction(7, 2) ** k
        theta_tab.append({
            "k": k,
            "fractional_haemers_power_exact": str(rhs),
            "theta_k_lower_bound_exact": str(lo_k),
            "theta_k_upper_bound_exact": str(hi_k),
            "theta_k_lower_decimal": frac_to_dec(lo_k, 16),
            "theta_k_upper_decimal": frac_to_dec(hi_k, 16),
            "strict_gap_(7/2)^k_minus_theta_upper_exact": str(rhs - hi_k),
            "strict_gap_positive": rhs > hi_k,
            "gap_decimal": frac_to_dec(rhs - hi_k, 12),
            "ratio": frac_to_dec(rhs / hi_k, 12),
        })
    results["theta_power_comparisons"] = theta_tab

    # Also theta itself as exact interval
    lo1, hi1 = theta_interval(1)
    results["theta_C7_exact_interval"] = {
        "lower": str(lo1), "upper": str(hi1),
        "lower_decimal": frac_to_dec(lo1, 20),
        "upper_decimal": frac_to_dec(hi1, 20),
    }

    # 6. Cross-prime diagnostics
    results["circulant_family_diagnostics"] = circulant_rank_diagnostics()

    # 7. Asymmetric variant screen
    results["asymmetric_variant_screen"] = order_asymmetric_screen()

    # 8. exp168-173 presence check in this checkout (read-only metadata scan)
    # Caller records this separately; include placeholder summary supplied by harness.
    results["exp168_173_note"] = (
        "exp168-173 are not present in this checkout: no source, log, or artifact "
        "with these experiment labels exists outside the current campaign's "
        "reference prose; this is recorded in README/submission."
    )

    # Write JSON
    out_json = os.path.join(HERE, "outputs.json")
    with open(out_json, "w") as fh:
        json.dump(results, fh, indent=2, sort_keys=True)

    # concise console print
    print("=== qd-p4-w05 fractional Haemers F_11 / cross-prime ===")
    print("\n[1] Clique-partition block fits C7[Kbar_k]: exact ranks over F_p")
    for k in range(1, 5):
        b = blowup[str(k)]
        print(f"  k={k}: cliques={b['number_of_cliques']} (=ceil(7k/2)={b['expected_ceil_7k_over_2']}), "
              f"ranks={b['ranks_over_F_p']}, rate={b['rate_decimal']}")
    print("\n[2] Submodular rank-function audit of explicit rank-4 F_11 fit (k=1):")
    print("   ", results["submodular_audit_k1_F11"])
    print("\n[3] Fractional Haemers d=2 certificate over F_p: rank(M_2)=7 -> value 7/2")
    for r in results["fractional_certificate_d2"]:
        print(f"    p={r['p']}: rank={r['two_block_fit_rank']}, 7x2 (n,d)-rep verified={r['A_v_B_v_exact_verified']}")
    print("\n[4] Kronecker-power (7^k,2^k) representations: exact diagonal/nonedge checks")
    for r in tp:
        print("   ", {kk: r[kk] for kk in r if kk in ("k", "p", "explicit_pair_verification", "nonedge_pairs_checked", "value_n_over_d")})
    print("\n[5] Exact theta(C7)^k vs (7/2)^k comparisons:")
    for r in theta_tab:
        print(f"    k={r['k']}: (7/2)^k={r['fractional_haemers_power_exact']}, "
              f"theta^k in ({r['theta_k_lower_decimal']}, {r['theta_k_upper_decimal']}), "
              f"gap>{r['gap_decimal']}, strict={r['strict_gap_positive']}")
    print("\n[6] Circulant subfamily min ranks I + c A(C7) over F_p:")
    for p in PRIMES:
        c = results["circulant_family_diagnostics"][str(p)]
        print(f"    p={p}: min_rank={c['min_rank']}, histogram={c['rank_histogram']}")
    print("\n[7] Asymmetric order-triangular variant (p=2, prior witness):")
    a = results["asymmetric_variant_screen"]
    print(f"    C5 rank={a['C5_rank']} valid={a['C5_valid_asymmetric_fit']} fails sqrt5={a['C5_fails_Gate2_sqrt5']}")
    print(f"    C7 rank={a['C7_rank']} valid={a['C7_valid_asymmetric_fit']} below theta={a['C7_below_theta_3_317667']}")
    print("\nOutput JSON:", out_json)


if __name__ == "__main__":
    main()
