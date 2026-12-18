r"""Seat Omega (Step 20, door D1): circulant fitting ladder for C7bar^{*n}, n = 1, 2.

A Z_7^n-circulant M[g,h] = c(h-g) fits C7bar^{*n} (Haemers convention: nonzero diagonal,
zeros on the edges of C7^{boxtimes n}) iff c(x) = 0 for x in S\{0}, S = {0,+-1}^n, c(0) != 0.
rank(M) = rank of multiplication by c in F[Z_7^n].

 - Fields with a primitive 7th root (char 0 proxy F_29, F_43, and char 2 via F_8): rank = |supp c_hat|,
   so the minimum is the least |A| (A subset Z_7^n, WLOG 0 in A by translation) such that some
   coefficient vector on A has symbol vanishing on S\{0} and nonzero at 0.
 - Char 7 (F_7, no 7th roots): F_7[Z_7^n] = F_7[y]/(y_i^7), y_i = x_i - 1 (local ring). Exhaustive
   over an exact necessary support region (see seat_omega.md, Lemma L7).
Exact integer arithmetic only.
"""
import itertools, sys

def S_points(n):
    return [x for x in itertools.product((0, 1, 6), repeat=n)]

# ---------- prime fields F_p with 7 | p-1 ----------
def rank_mod_p(rows, p):
    rows = [list(r) for r in rows]
    rk, ncol = 0, len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][col] % p), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], p - 2, p)
        rows[rk] = [v * inv % p for v in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][col] % p:
                f = rows[i][col]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk

def min_support_prime(n, p, kmax):
    z = next(g for g in range(2, p) if pow(g, (p - 1) // 7, p) != 1 and pow(pow(g, (p - 1) // 7, p), 7, p) == 1)
    zeta = pow(z, (p - 1) // 7, p)
    assert zeta != 1 and pow(zeta, 7, p) == 1
    S = S_points(n); Snz = [x for x in S if any(x)]
    grid = list(itertools.product(range(7), repeat=n))
    col = {a: [pow(zeta, sum(ai * xi for ai, xi in zip(a, x)) % 7, p) for x in Snz] for a in grid}
    nonzero = [a for a in grid if any(a)]
    for k in range(1, kmax + 1):
        for rest in itertools.combinations(nonzero, k - 1):
            A = ((0,) * n,) + rest
            # need c with B'c = 0 and sum c != 0  <=>  rank([B';1]) > rank(B')
            Bt = [[col[a][i] for a in A] for i in range(len(Snz))]
            r1 = rank_mod_p(Bt, p)
            r2 = rank_mod_p(Bt + [[1] * k], p)
            if r2 > r1:
                return k, A
    return None, None

# ---------- GF(8) = F_2[t]/(t^3+t+1) ----------
EXP = [1] * 14
for i in range(1, 14):
    v = EXP[i - 1] << 1
    if v & 8: v ^= 0b1011
    EXP[i] = v
LOG = {EXP[i]: i for i in range(7)}
def gmul(a, b):
    return 0 if a == 0 or b == 0 else EXP[(LOG[a] + LOG[b]) % 7]
def ginv(a):
    return EXP[(7 - LOG[a]) % 7]
def rank_gf8(rows):
    rows = [list(r) for r in rows]
    rk, ncol = 0, len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        iv = ginv(rows[rk][c]); rows[rk] = [gmul(v, iv) for v in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c]; rows[i] = [a ^ gmul(f, b) for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk
def min_support_gf8(n, kmax):
    zeta = 2  # t has order 7 in GF(8)^*
    S = S_points(n); Snz = [x for x in S if any(x)]
    grid = list(itertools.product(range(7), repeat=n))
    col = {a: [EXP[(LOG[zeta] * (sum(ai * xi for ai, xi in zip(a, x)) % 7)) % 7] for x in Snz] for a in grid}
    nonzero = [a for a in grid if any(a)]
    for k in range(1, kmax + 1):
        for rest in itertools.combinations(nonzero, k - 1):
            A = ((0,) * n,) + rest
            Bt = [[col[a][i] for a in A] for i in range(len(Snz))]
            if rank_gf8(Bt + [[1] * k]) > rank_gf8(Bt):
                return k, A
    return None, None

# ---------- char 7: local ring F_7[y]/(y^7) ----------
from math import comb
def ypow_group_coeffs(e):
    # (x-1)^e = sum_g binom(e,g) (-1)^{e-g} x^g, g = 0..e (e <= 6 so no wrap)
    return [comb(e, g) * (-1) ** (e - g) % 7 if g <= e else 0 for g in range(7)]
def char7_min_rank(n, rbound):
    p = 7
    grid = list(itertools.product(range(7), repeat=n))
    idx = {g: i for i, g in enumerate(grid)}
    # necessary support region: Newton region of exponents beta with prod(7-beta_i) <= rbound
    B = [e for e in grid if eval('*'.join(str(7 - ei) for ei in e)) <= rbound]
    # E = lattice points in conv(B) + R_+^n : test via LP-free criterion for n<=2 (lower hull)
    def in_region(e):
        if n == 1:
            return any(e[0] >= b[0] for b in B)
        # n == 2: e dominated by a convex combination of two points of B
        for b in B:
            if e[0] >= b[0] and e[1] >= b[1]: return True
        for b, c in itertools.combinations(B, 2):
            # exists t in [0,1]: e >= t b + (1-t) c componentwise (rational check on t grid of 1/840)
            for num in range(0, 841):
                t = num / 840
                if e[0] >= t * b[0] + (1 - t) * c[0] - 1e-12 and e[1] >= t * b[1] + (1 - t) * c[1] - 1e-12:
                    return True
        return False
    E = [e for e in grid if in_region(e)]
    # basis vectors y^e in group coordinates
    vecs = []
    for e in E:
        per = [ypow_group_coeffs(ei) for ei in e]
        v = [0] * len(grid)
        for g in grid:
            val = 1
            for i, gi in enumerate(g): val = val * per[i][gi] % p
            v[idx[g]] = val
        vecs.append(v)
    S = S_points(n)
    # constraints: c[x] = 0 for x in S\{0}, c[0] = 1 ; unknowns: coefficients a_e
    ncoef = len(E)
    eqs = []
    for x in S:
        eqs.append([vecs[j][idx[x]] for j in range(ncoef)] + [1 if not any(x) else 0])
    # solve affine system mod 7
    rows = [r[:] for r in eqs]; rk = 0; pivcols = []
    for colj in range(ncoef):
        piv = next((i for i in range(rk, len(rows)) if rows[i][colj] % p), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        iv = pow(rows[rk][colj], p - 2, p); rows[rk] = [v * iv % p for v in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][colj] % p:
                f = rows[i][colj]; rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rk])]
        pivcols.append(colj); rk += 1
    if any(all(v % p == 0 for v in r[:-1]) and r[-1] % p for r in rows):
        return len(E), 0, None  # infeasible
    free = [j for j in range(ncoef) if j not in pivcols]
    best = None
    for fv in itertools.product(range(7), repeat=len(free)):
        a = [0] * ncoef
        for j, v in zip(free, fv): a[j] = v
        for i, pc in enumerate(pivcols):
            a[pc] = (rows[i][-1] - sum(rows[i][j] * a[j] for j in free)) % p
        c = [sum(a[j] * vecs[j][k] for j in range(ncoef)) % p for k in range(len(grid))]
        # multiplication matrix M[g,h] = c[h-g]
        M = [[c[idx[tuple((hi - gi) % 7 for gi, hi in zip(g, h))]] for h in grid] for g in grid]
        r = rank_mod_p(M, p)
        if best is None or r < best: best = r
    return len(E), len(free), best

if __name__ == '__main__':
    for n, kmax in ((1, 5), (2, 9)):
        for p in (29, 43):
            k, A = min_support_prime(n, p, kmax)
            print(f"n={n} F_{p} (generic, has zeta_7): min circulant rank = {k}  support={A}", flush=True)
        k, A = min_support_gf8(n, kmax)
        print(f"n={n} F_8 (char 2): min circulant rank = {k}  support={A}", flush=True)
    for n, rb in ((1, 3), (1, 2), (2, 5), (2, 6), (2, 7)):
        nE, nfree, best = char7_min_rank(n, rb)
        print(f"n={n} F_7 (char 7, local ring): region(prod(7-b)<= {rb}) |E|={nE} free dims={nfree} "
              f"min rank in region = {best}  (rank <= {rb} possible iff min <= {rb})", flush=True)
